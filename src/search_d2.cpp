// Search for collisionless spatial brake orbits of the D2 invariant equal-mass 4-body problem
// (G = 1, m = 1, zero initial velocity).
//
// Bodies (x,y,z), (x,-y,-z), (-x,y,-z), (-x,-y,z). Reduced 6D system
//   x'' = -(x/4) [(x^2+y^2)^(-3/2) + (x^2+z^2)^(-3/2)], cyclic,
//   d12 = 2 sqrt(y^2+z^2), d13 = 2 sqrt(x^2+z^2), d14 = 2 sqrt(x^2+y^2).
//
// Scale: a shape s on the unit sphere has U(s) = sum of 1/sqrt(s_i^2+s_j^2) over the 3 coordinate
// pairs. Starting at rest from r = U(s) s gives E = -1 exactly, so that everywhere in this file
//   raw time = T*,  R_char = 6/|E| = 6,  v_char = sqrt(|E|/M) = 1/2.
//
// Seeds: centroids of the N^2 congruent subtriangles of the flat triangle (100), (110)/sqrt2,
// (111)/sqrt3, projected to the sphere: x > y > z > 0 holds for seeds ONLY. Coordinates may change
// sign or order during the integration and in the corrector.
//
// Integrator: Taylor series of order 21 in double precision. The three coordinates share one AVX2
// register (lane 3 is a dummy).
//
// Nothing here is authoritative: every hit must pass polish_dd.exe and verifier/verify_hp.py.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>

#include <immintrin.h>

namespace {

using V4 = __m256d;
using Vec3 = std::array<double, 3>;

constexpr int N = 20;             // X has the coefficients 0 .. N + 1
constexpr double EPS = 1e-16;     // truncation error per step, relative
constexpr double R_CHAR = 6.0, V_CHAR = 0.5;
constexpr int MAX_STEPS = 20000;

struct Config {
    int grid = 128;
    double tstar_max = 60.0;      // full period; the scan runs to T*/2 = tstar_max / 2
    double trigger = 1.0;         // |v| / v_char at a local minimum
    double d_cut = 1e-4;          // d_min / R_char, the limit of verify_hp.py
    int threads = 12;
    std::string out;
};

// ------------------------------------------------------------------ vectors

inline V4 set1(double a) { return _mm256_set1_pd(a); }
inline V4 load(const Vec3& a, double w = 0.0) { return _mm256_setr_pd(a[0], a[1], a[2], w); }
inline Vec3 store(V4 a) {
    alignas(32) double t[4];
    _mm256_store_pd(t, a);
    return {t[0], t[1], t[2]};
}
inline double sum3(V4 a) {
    const __m128d lo = _mm256_castpd256_pd128(a), hi = _mm256_extractf128_pd(a, 1);
    return _mm_cvtsd_f64(_mm_add_sd(_mm_add_sd(lo, _mm_unpackhi_pd(lo, lo)), hi));
}
inline double dot(V4 a, V4 b) { return sum3(_mm256_mul_pd(a, b)); }
// (b + c, a + c, a + b, w) from (a, b, c, *): no subtraction, hence no cancellation.
inline V4 others(V4 a, double w) {
    const V4 p = _mm256_permute4x64_pd(a, _MM_SHUFFLE(3, 0, 0, 1));
    const V4 q = _mm256_permute4x64_pd(a, _MM_SHUFFLE(3, 1, 2, 2));
    return _mm256_blend_pd(_mm256_add_pd(p, q), set1(w), 8);
}
inline double max3(V4 a) {
    const Vec3 t = store(a);
    return std::max({std::fabs(t[0]), std::fabs(t[1]), std::fabs(t[2])});
}
inline double min3(V4 a) {
    const Vec3 t = store(a);
    return std::min({t[0], t[1], t[2]});
}

double potential(const Vec3& r) {  // U = sum over the 6 pairs of 1/d
    const double x = r[0] * r[0], y = r[1] * r[1], z = r[2] * r[2];
    return 1.0 / std::sqrt(y + z) + 1.0 / std::sqrt(x + z) + 1.0 / std::sqrt(x + y);
}
double energy(const Vec3& r, const Vec3& v) {  // K = 4 * |v|^2 / 2
    return 2.0 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) - potential(r);
}
Vec3 normalized(const Vec3& a) {
    const double n = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    return {a[0] / n, a[1] / n, a[2] / n};
}
// Point at rest with E = -1.
Vec3 scaled(const Vec3& s) {
    const Vec3 u = normalized(s);
    const double U = potential(u);
    return {U * u[0], U * u[1], U * u[2]};
}

// --------------------------------------------------------------- integrator

struct Tables {
    V4 pow_c[N][N];   // P = S^(-3/2): n S0 P_n = sum_k (-3k/2 - (n-k)) S_k P_(n-k)
    V4 acc[N];        // -1/4 / ((n+1)(n+2))
    Tables() {
        for (int n = 1; n < N; ++n)
            for (int k = 1; k <= n; ++k) pow_c[n][k] = set1((-1.5 * k - (n - k)) / n);
        for (int n = 0; n < N; ++n) acc[n] = set1(-0.25 / ((n + 1.0) * (n + 2.0)));
    }
};
const Tables TAB;

struct Step {
    double t0 = 0.0, h = 0.0;
    V4 X[N + 2];

    V4 pos(double s) const {
        const V4 t = set1(s);
        V4 r = X[N + 1];
        for (int n = N; n >= 0; --n) r = _mm256_fmadd_pd(r, t, X[n]);
        return r;
    }
    V4 vel(double s) const {
        const V4 t = set1(s);
        V4 r = _mm256_mul_pd(X[N + 1], set1(N + 1.0));
        for (int n = N; n >= 1; --n) r = _mm256_fmadd_pd(r, t, _mm256_mul_pd(X[n], set1(n)));
        return r;
    }
    V4 acc(double s) const {
        const V4 t = set1(s);
        V4 r = _mm256_mul_pd(X[N + 1], set1((N + 1.0) * N));
        for (int n = N; n >= 2; --n) r = _mm256_fmadd_pd(r, t, _mm256_mul_pd(X[n], set1(n * (n - 1.0))));
        return r;
    }

    void expand(V4 x, V4 v) {
        V4 S[N], P[N], W[N];
        X[0] = x;
        X[1] = v;
        V4 inv_s0 = _mm256_setzero_pd();
        for (int n = 0; n < N; ++n) {
            V4 q = _mm256_setzero_pd();
            for (int k = 0; 2 * k < n; ++k) q = _mm256_fmadd_pd(X[k], X[n - k], q);
            q = _mm256_add_pd(q, q);
            if (n % 2 == 0) q = _mm256_fmadd_pd(X[n / 2], X[n / 2], q);
            S[n] = others(q, n == 0 ? 1.0 : 0.0);  // (d12, d13, d14)^2 / 4
            if (n == 0) {
                inv_s0 = _mm256_div_pd(set1(1.0), S[0]);
                P[0] = _mm256_mul_pd(inv_s0, _mm256_sqrt_pd(inv_s0));
            } else {
                V4 p = _mm256_setzero_pd();
                for (int k = 1; k <= n; ++k)
                    p = _mm256_fmadd_pd(_mm256_mul_pd(TAB.pow_c[n][k], S[k]), P[n - k], p);
                P[n] = _mm256_mul_pd(p, inv_s0);
            }
            W[n] = others(P[n], 0.0);
            V4 a = _mm256_setzero_pd();
            for (int k = 0; k <= n; ++k) a = _mm256_fmadd_pd(X[k], W[n - k], a);
            X[n + 2 <= N + 1 ? n + 2 : N + 1] = _mm256_mul_pd(a, TAB.acc[n]);
        }
    }

    // Largest step whose last two terms stay below EPS in position and velocity.
    double step_size() const {
        const double x = max3(X[0]), v = std::max(max3(X[1]), V_CHAR);
        double h = 1e300;
        for (int n = N; n <= N + 1; ++n) {
            const double c = max3(X[n]);
            if (!(c > 0.0)) continue;
            h = std::min(h, std::exp(std::log(EPS * x / c) / n));
            h = std::min(h, std::exp(std::log(EPS * v / (n * c)) / (n - 1)));
        }
        return h;
    }
};

enum class Status { OK, COLLISION, STEPS, NAN_ };

// Integrates to time T; observe(step) sees every step, valid on [0, step.h].
template <class Observer>
Status integrate(V4& x, V4& v, double T, double d_cut, Observer&& observe) {
    Step st;
    const double s_cut = 0.25 * d_cut * d_cut;
    double t = 0.0;
    for (int n = 0; t < T; ++n) {
        if (n >= MAX_STEPS) return Status::STEPS;
        st.expand(x, v);
        double h = st.step_size();
        if (!(h > 0.0) || !std::isfinite(h)) return Status::NAN_;
        const bool last = t + h >= T;
        if (last) h = T - t;
        st.t0 = t;
        st.h = h;
        x = st.pos(h);
        v = st.vel(h);
        t = last ? T : t + h;
        observe(st);
        if (!(min3(others(_mm256_mul_pd(x, x), 1.0)) > s_cut)) return Status::COLLISION;
    }
    return Status::OK;
}

// Root of f in [lo, hi], f(lo) < 0 <= f(hi).
template <class Func>
double bisect(Func&& f, double lo, double hi) {
    for (int i = 0; i < 40; ++i) {
        const double mid = 0.5 * (lo + hi);
        (f(mid) < 0.0 ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

// Every interior local minimum of |v|: v.a changes from - to +. found(t, |v| / v_char).
class SpeedMinima {
public:
    template <class Found>
    void add(const Step& st, Found&& found) {
        auto g = [&](double s) { return dot(st.vel(s), st.acc(s)); };
        for (int k = 1; k <= 2; ++k) {
            const double s = 0.5 * k * st.h, value = g(s);
            if (last_ < 0.0 && value >= 0.0) {
                const double r = bisect(g, s - 0.5 * st.h, s);
                const V4 v = st.vel(r);
                found(st.t0 + r, std::sqrt(dot(v, v)) / V_CHAR);
            }
            last_ = value;
        }
    }

private:
    double last_ = 0.0;
};

// --------------------------------------------------------------------- seeds

// Centroid of subtriangle (row, k) of the flat fundamental triangle, 0 <= k <= 2 row.
Vec3 seed_shape(long long index, int grid) {
    long long row = static_cast<long long>(std::sqrt(static_cast<double>(index)));
    while (row * row > index) --row;
    while ((row + 1) * (row + 1) <= index) ++row;
    const long long k = index - row * row;
    const double i = static_cast<double>(k / 2), n = grid, third = k % 2 ? 2.0 / 3.0 : 1.0 / 3.0;
    // Corner weights: c for (111), b for (110), a for (100), with a + b + c = 1.
    const double a = 1.0 - (row + (k % 2 ? 1.0 / 3.0 : 2.0 / 3.0)) / n;
    const double b = (i + third) / n, c = 1.0 - a - b;
    const double r2 = std::sqrt(0.5), r3 = std::sqrt(1.0 / 3.0);
    return normalized({a + b * r2 + c * r3, b * r2 + c * r3, c * r3});
}

struct Candidate {
    long long seed;
    double t, speed;
};

struct ScanStats {
    long long rays = 0, collision = 0, steps = 0, nan = 0, taylor = 0, minima = 0;
    void operator+=(const ScanStats& o) {
        rays += o.rays; collision += o.collision; steps += o.steps; nan += o.nan;
        taylor += o.taylor; minima += o.minima;
    }
};

void scan(long long seed, const Config& cfg, std::vector<Candidate>& out, ScanStats& st) {
    V4 x = load(scaled(seed_shape(seed, cfg.grid))), v = _mm256_setzero_pd();
    SpeedMinima minima;
    const Status s = integrate(x, v, 0.5 * cfg.tstar_max, cfg.d_cut * R_CHAR, [&](const Step& step) {
        ++st.taylor;
        minima.add(step, [&](double t, double speed) {
            ++st.minima;
            if (speed < cfg.trigger) out.push_back({seed, t, speed});
        });
    });
    ++st.rays;
    st.collision += s == Status::COLLISION;
    st.steps += s == Status::STEPS;
    st.nan += s == Status::NAN_;
}

// ---------------------------------------------------------------- corrector

struct Eval {
    Vec3 F{}, a{};  // velocity and acceleration at T_half in units of v_char
    double err = 1e300;
};

bool residual(const Vec3& shape, double th, const Config& cfg, Eval& out) {
    if (!(th > 0.05) || !(th < 0.75 * cfg.tstar_max)) return false;
    V4 x = load(scaled(shape)), v = _mm256_setzero_pd();
    if (integrate(x, v, th, cfg.d_cut * R_CHAR, [](const Step&) {}) != Status::OK) return false;
    Step end;
    end.expand(x, v);
    out.F = store(_mm256_div_pd(v, set1(V_CHAR)));
    out.a = store(_mm256_div_pd(end.acc(0.0), set1(V_CHAR)));
    out.err = std::sqrt(out.F[0] * out.F[0] + out.F[1] * out.F[1] + out.F[2] * out.F[2]);
    return std::isfinite(out.err);
}

bool solve3(double A[3][3], double b[3], double x[3]) {
    for (int c = 0; c < 3; ++c) {
        int piv = c;
        for (int r = c + 1; r < 3; ++r)
            if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
        if (!(std::fabs(A[piv][c]) > 0.0)) return false;
        if (piv != c) {
            std::swap(A[c], A[piv]);
            std::swap(b[c], b[piv]);
        }
        for (int r = c + 1; r < 3; ++r) {
            const double f = A[r][c] / A[c][c];
            for (int k = c; k < 3; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int r = 2; r >= 0; --r) {
        double s = b[r];
        for (int k = r + 1; k < 3; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
        if (!std::isfinite(x[r])) return false;
    }
    return true;
}

Vec3 moved(const Vec3& s, const Vec3& e1, const Vec3& e2, double u, double w) {
    return normalized({s[0] + u * e1[0] + w * e2[0], s[1] + u * e1[1] + w * e2[1], s[2] + u * e1[2] + w * e2[2]});
}

constexpr double ACCEPT = 1e-7, TARGET = 1e-13;  // polish_dd.exe decides about everything below ACCEPT

// Levenberg-Marquardt for v(T_half) = 0 in (2 tangent coordinates of the shape, T_half).
bool refine(Vec3& s, double& th, const Config& cfg, double& err, int& iterations) {
    Eval cur;
    iterations = 0;
    if (!residual(s, th, cfg, cur)) return false;
    double lambda = 1e-3, J[3][3];
    Vec3 e1{}, e2{};
    bool need_jacobian = true;
    for (; iterations < 40 && cur.err > TARGET; ++iterations) {
        if (need_jacobian) {
            const int k = std::fabs(s[0]) < 0.7 ? 0 : 1;
            e1 = {-s[k] * s[0], -s[k] * s[1], -s[k] * s[2]};
            e1[k] += 1.0;
            e1 = normalized(e1);
            e2 = {s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]};
            // The difference step shrinks with the residual, so that it stays inside the linear range.
            const double d = std::min(1e-7, std::max(1e-9, 1e-6 * cur.err));
            for (int c = 0; c < 2; ++c) {
                Eval p, m;
                const double u = c == 0 ? d : 0.0, w = c == 1 ? d : 0.0;
                if (!residual(moved(s, e1, e2, u, w), th, cfg, p) || !residual(moved(s, e1, e2, -u, -w), th, cfg, m))
                    return cur.err < ACCEPT ? (err = cur.err, true) : false;
                for (int r = 0; r < 3; ++r) J[r][c] = (p.F[r] - m.F[r]) / (2.0 * d);
            }
            for (int r = 0; r < 3; ++r) J[r][2] = cur.a[r];
            need_jacobian = false;
        }
        double A[3][3], g[3], dp[3];
        for (int i = 0; i < 3; ++i) {
            g[i] = 0.0;
            for (int r = 0; r < 3; ++r) g[i] -= J[r][i] * cur.F[r];
            for (int k = 0; k < 3; ++k) {
                A[i][k] = 0.0;
                for (int r = 0; r < 3; ++r) A[i][k] += J[r][i] * J[r][k];
            }
        }
        for (int i = 0; i < 3; ++i) A[i][i] *= 1.0 + lambda;
        Eval next;
        Vec3 trial{};
        double th_trial = 0.0;
        bool ok = false;
        if (solve3(A, g, dp)) {
            trial = moved(s, e1, e2, dp[0], dp[1]);
            th_trial = th + dp[2];
            ok = residual(trial, th_trial, cfg, next) && next.err < cur.err;
        }
        if (ok) {
            s = trial;
            th = th_trial;
            cur = next;
            lambda = std::max(lambda * 0.1, 1e-15);
            need_jacobian = true;
        } else {
            if (cur.err < 1e-10) break;  // round-off floor
            lambda *= 10.0;
            if (lambda > 1e9) break;
        }
    }
    err = cur.err;
    return cur.err < ACCEPT;
}

// ------------------------------------------------------------ final filters

enum Verdict { ACCEPTED, PLANAR, CLOSE, NOT_PRIMITIVE, TOO_LONG, N_VERDICTS };
const char* const VERDICT_NAME[N_VERDICTS] = {"accepted", "planar", "collision", "multiple_period", "T*>max"};

struct Orbit {
    Vec3 s{}, s_half{};  // canonical brake shapes: absolute values, descending
    double th = 0.0, err = 0.0, d_min = 0.0, planar = 0.0, volume = 0.0, slowest = 0.0;
    long long seed = 0;
    double seed_dist = 0.0;
    int hits = 1;
};

Vec3 canonical(const Vec3& a) {
    Vec3 b = normalized({std::fabs(a[0]), std::fabs(a[1]), std::fabs(a[2])});
    std::sort(b.begin(), b.end(), [](double p, double q) { return p > q; });
    return b;
}

double shape_gap(const Vec3& a, const Vec3& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

Verdict classify(Orbit& o, const Config& cfg) {
    const Vec3 start = scaled(o.s);
    V4 x = load(start), v = _mm256_setzero_pd();
    SpeedMinima minima;
    o.slowest = 1e300;
    double s_min = 1e300, last_t = 0.0, volume = 0.0;
    V4 last_ds = _mm256_setzero_pd(), square = _mm256_setzero_pd();
    const Status st = integrate(x, v, o.th, 0.0, [&](const Step& step) {
        // Interior stops: the period would be a multiple of the true one.
        minima.add(step, [&](double t, double speed) {
            if (t < 0.99 * o.th) o.slowest = std::min(o.slowest, speed);
        });
        auto ds = [&](double s) { return others(_mm256_mul_pd(step.pos(s), step.vel(s)), 1.0); };
        for (int k = 1; k <= 4; ++k) {
            const double s = 0.25 * k * step.h;
            const V4 now = ds(s), p = step.pos(s), p2 = _mm256_mul_pd(p, p);
            s_min = std::min(s_min, min3(others(p2, 1.0)));
            const Vec3 a = store(last_ds), b = store(now), q = store(p);
            for (int c = 0; c < 3; ++c)
                if (a[c] < 0.0 && b[c] >= 0.0) {
                    const double r = bisect([&](double u) { return store(ds(u))[c]; }, s - 0.25 * step.h, s);
                    const V4 pr = step.pos(r);
                    s_min = std::min(s_min, store(others(_mm256_mul_pd(pr, pr), 1.0))[c]);
                }
            last_ds = now;
            const double t = step.t0 + s;
            square = _mm256_fmadd_pd(p2, set1(t - last_t), square);
            last_t = t;
            volume = std::max(volume, std::fabs(q[0] * q[1] * q[2]) * 8.0 / 3.0);
        }
    });
    const Vec3 i0 = store(others(_mm256_mul_pd(load(start), load(start)), 1.0)), sq = store(square);
    s_min = std::min({s_min, i0[0], i0[1], i0[2]});
    volume = std::max(volume, std::fabs(start[0] * start[1] * start[2]) * 8.0 / 3.0);
    o.d_min = 2.0 * std::sqrt(s_min) / R_CHAR;
    // The D2 symmetry makes the moment matrix diagonal: singular values are the rms coordinates.
    o.planar = std::sqrt(std::min({sq[0], sq[1], sq[2]}) / std::max({sq[0], sq[1], sq[2]}));
    o.volume = volume / (R_CHAR * R_CHAR * R_CHAR);
    o.s_half = canonical(store(x));
    if (st != Status::OK || !(o.d_min > cfg.d_cut)) return CLOSE;
    if (!(o.planar > 1e-3) || !(o.volume > 1e-4)) return PLANAR;
    if (o.slowest < 1e-3) return NOT_PRIMITIVE;
    if (2.0 * o.th > cfg.tstar_max) return TOO_LONG;
    o.s = canonical(o.s);
    return ACCEPTED;
}

bool same_orbit(const Orbit& a, const Orbit& b) {
    if (std::fabs(a.th - b.th) > 1e-6 * a.th) return false;
    return std::min(std::max(shape_gap(a.s, b.s), shape_gap(a.s_half, b.s_half)),
                    std::max(shape_gap(a.s, b.s_half), shape_gap(a.s_half, b.s))) < 1e-5;
}

// ------------------------------------------------------------------- driver

template <class Work>  // work(thread, index)
double parallel(int threads, long long count, long long block, Work&& work) {
    const auto t0 = std::chrono::steady_clock::now();
    std::atomic<long long> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t)
        pool.emplace_back([&, t] {
            for (long long a; (a = next.fetch_add(block)) < count;)
                for (long long i = a; i < std::min(a + block, count); ++i) work(t, i);
        });
    for (auto& t : pool) t.join();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

bool write_json(const Orbit& o, const Config& cfg, std::string& path) {
    char name[128];
    std::snprintf(name, sizeof name, "d2_m1_T%.8f_d%.5f", 2.0 * o.th, o.d_min);
    path = (std::filesystem::path(cfg.out) / (std::string(name) + ".json")).string();
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) return false;
    const Vec3 r = scaled(o.s);
    std::fprintf(f, "{\n  \"name\": \"%s\",\n  \"G\": 1.0,\n  \"masses\": [1, 1, 1, 1],\n  \"T\": %.17g,\n", name,
                 2.0 * o.th);
    std::fprintf(f, "  \"positions\": [[%.17g, %.17g, %.17g], [%.17g, %.17g, %.17g], [%.17g, %.17g, %.17g], "
                 "[%.17g, %.17g, %.17g]],\n", r[0], r[1], r[2], r[0], -r[1], -r[2], -r[0], r[1], -r[2], -r[0], -r[1],
                 r[2]);
    std::fprintf(f, "  \"velocities\": [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]],\n");
    const double E = -potential(r);
    std::fprintf(f, "  \"T_star\": %.17g,\n  \"energy\": %.17g,\n", 2.0 * o.th * std::pow(-E, 1.5), E);
    std::fprintf(f, "  \"metadata\": {\"source\": \"search_d2\", \"grid\": %d, \"trigger\": %.17g, \"seed\": %lld, "
                 "\"seed_distance\": %.17g, \"hits\": %d, \"brake_err\": %.17g, \"d_min_norm\": %.17g, "
                 "\"planar_ratio\": %.17g, \"min_interior_speed\": %.17g, \"shape\": [%.17g, %.17g, %.17g], "
                 "\"shape_half\": [%.17g, %.17g, %.17g]}\n}\n",
                 cfg.grid, cfg.trigger, o.seed, o.seed_dist, o.hits, o.err, o.d_min, o.planar,
                 std::min(o.slowest, 1e6), o.s[0], o.s[1], o.s[2], o.s_half[0], o.s_half[1], o.s_half[2]);
    return std::fclose(f) == 0;
}

int search(const Config& cfg) {
    std::filesystem::create_directories(cfg.out);
    const long long total = static_cast<long long>(cfg.grid) * cfg.grid, chunk = 1 << 16;
    ScanStats stats;
    std::vector<Orbit> found;
    long long n_cand = 0, n_conv = 0, verdicts[N_VERDICTS] = {};
    double t_scan = 0.0, t_refine = 0.0, edge = 1e300;
    for (long long i = 0; i < total; ++i) {
        const Vec3 s = seed_shape(i, cfg.grid);
        edge = std::min({edge, s[2], (s[0] - s[1]) * std::sqrt(0.5), (s[1] - s[2]) * std::sqrt(0.5)});
    }

    struct Local {
        std::vector<Candidate> cand;
        ScanStats stats;
        std::vector<Orbit> orbits;
        long long conv = 0, verdicts[N_VERDICTS] = {};
    };
    for (long long begin = 0; begin < total; begin += chunk) {
        std::vector<Local> loc(cfg.threads);
        t_scan += parallel(cfg.threads, std::min(chunk, total - begin), 16, [&](int t, long long i) {
            scan(begin + i, cfg, loc[t].cand, loc[t].stats);
        });
        std::vector<Candidate> cand;
        for (Local& l : loc) {
            cand.insert(cand.end(), l.cand.begin(), l.cand.end());
            stats += l.stats;
        }
        n_cand += static_cast<long long>(cand.size());
        t_refine += parallel(cfg.threads, static_cast<long long>(cand.size()), 4, [&](int t, long long i) {
            const Candidate& c = cand[i];
            const Vec3 seed = seed_shape(c.seed, cfg.grid);
            Orbit o;
            o.s = seed;
            o.th = c.t;
            o.seed = c.seed;
            int iterations;
            if (!refine(o.s, o.th, cfg, o.err, iterations)) return;
            ++loc[t].conv;
            o.seed_dist = shape_gap(o.s, seed);
            const Verdict v = classify(o, cfg);
            ++loc[t].verdicts[v];
            if (v == ACCEPTED) loc[t].orbits.push_back(o);
        });
        for (Local& l : loc) {
            found.insert(found.end(), l.orbits.begin(), l.orbits.end());
            n_conv += l.conv;
            for (int k = 0; k < N_VERDICTS; ++k) verdicts[k] += l.verdicts[k];
        }
    }

    // The order does not depend on the thread timing.
    std::sort(found.begin(), found.end(), [](const Orbit& a, const Orbit& b) {
        return a.err != b.err ? a.err < b.err : a.seed != b.seed ? a.seed < b.seed : a.th < b.th;
    });
    std::vector<Orbit> unique;
    for (const Orbit& o : found) {
        const auto twin = std::find_if(unique.begin(), unique.end(), [&](const Orbit& u) { return same_orbit(u, o); });
        if (twin == unique.end()) {
            unique.push_back(o);
        } else {
            ++twin->hits;
            twin->seed_dist = std::min(twin->seed_dist, o.seed_dist);
        }
    }
    std::sort(unique.begin(), unique.end(), [](const Orbit& a, const Orbit& b) { return a.th < b.th; });

    std::printf("GRID %d seeds=%lld edge_margin=%.3e tstar_max=%g trigger=%g d_cut=%g threads=%d\n", cfg.grid, total,
                edge, cfg.tstar_max, cfg.trigger, cfg.d_cut, cfg.threads);
    std::printf("SCAN wall=%.3f rays_per_s=%.1f taylor_steps=%lld collision=%lld step_limit=%lld nan=%lld minima=%lld\n",
                t_scan, total / t_scan, stats.taylor, stats.collision, stats.steps, stats.nan, stats.minima);
    std::printf("REFINE wall=%.3f candidates=%lld candidates_per_s=%.1f converged=%lld", t_refine, n_cand,
                n_cand / t_refine, n_conv);
    for (int k = 0; k < N_VERDICTS; ++k) std::printf(" %s=%lld", VERDICT_NAME[k], verdicts[k]);
    std::printf("\nUNIQUE %zu\n", unique.size());
    for (const Orbit& o : unique) {
        std::string path;
        if (!write_json(o, cfg, path)) {
            std::fprintf(stderr, "cannot write %s\n", path.c_str());
            return 1;
        }
        std::printf("ORBIT T*=%.10f d_min=%.5f planar=%.4f shape=(%.8f,%.8f,%.8f) half=(%.8f,%.8f,%.8f) err=%.1e "
                    "hits=%d nearest_seed=%.1e\n", 2.0 * o.th, o.d_min, o.planar, o.s[0], o.s[1], o.s[2], o.s_half[0],
                    o.s_half[1], o.s_half[2], o.err, o.hits, o.seed_dist);
    }
    return 0;
}

// --trace x y z t1 t2 ...: states of the E = -1 orbit from the shape (x, y, z), for the 24D cross-check.
int trace(const std::vector<double>& a) {
    const Vec3 r0 = scaled({a[0], a[1], a[2]});
    std::printf("STATE 0 %.17g %.17g %.17g 0 0 0 %.17g\n", r0[0], r0[1], r0[2], energy(r0, {}));
    for (size_t i = 3; i < a.size(); ++i) {
        V4 x = load(r0), v = _mm256_setzero_pd();
        if (integrate(x, v, a[i], 0.0, [](const Step&) {}) != Status::OK) return 1;
        const Vec3 r = store(x), w = store(v);
        std::printf("STATE %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", a[i], r[0], r[1], r[2], w[0], w[1],
                    w[2], energy(r, w));
    }
    return 0;
}

// --probe x y z T_half: DIAGNOSTIC ONLY, never part of a search. How close must a seed be to a known
// orbit for the scan and the corrector to find it? 192 seeds on circles around its shape.
int probe(const std::vector<double>& a, const Config& cfg) {
    const Vec3 s = normalized({a[0], a[1], a[2]});
    Vec3 e1 = normalized({1.0 - s[0] * s[0], -s[0] * s[1], -s[0] * s[2]});
    const Vec3 e2 = {s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]};
    constexpr int M = 192;
    for (double radius : {2e-2, 1e-2, 5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4, 5e-5, 2e-5, 1e-5, 1e-6}) {
        std::atomic<int> alive{0}, below{0}, hit{0};
        parallel(cfg.threads, M, 1, [&](int, long long i) {
            const double phi = 6.283185307179586 * (i + 0.5) / M;
            const Vec3 seed = moved(s, e1, e2, radius * std::cos(phi), radius * std::sin(phi));
            V4 x = load(scaled(seed)), v = _mm256_setzero_pd();
            SpeedMinima minima;
            double best = 1e300, best_t = 0.0, reached = 0.0;
            integrate(x, v, a[3] * 1.05, cfg.d_cut * R_CHAR, [&](const Step& step) {
                reached = step.t0 + step.h;
                minima.add(step, [&](double t, double speed) {
                    if (std::fabs(t - a[3]) < 0.05 * a[3] && speed < best) best = speed, best_t = t;
                });
            });
            alive += reached > a[3];
            below += best < cfg.trigger;
            if (!(best < cfg.trigger)) return;
            Orbit o;
            o.s = seed;
            o.th = best_t;
            int iterations;
            hit += refine(o.s, o.th, cfg, o.err, iterations) && std::fabs(o.th / a[3] - 1.0) < 1e-6 &&
                   shape_gap(canonical(o.s), canonical(s)) < 1e-5;
        });
        std::printf("PROBE radius=%.0e reaches_T_half=%d/%d below_trigger=%d/%d converges=%d/%d\n", radius,
                    alive.load(), M, below.load(), M, hit.load(), M);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    std::vector<double> numbers;
    bool tracing = false, probing = false, bad = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (tracing || (probing && numbers.size() < 4)) numbers.push_back(std::atof(argv[i]));
        else if (a == "--trace") tracing = true;
        else if (a == "--probe") probing = true;
        else if (i + 1 >= argc) bad = true;
        else if (a == "--grid") cfg.grid = std::atoi(argv[++i]);
        else if (a == "--tstar-max") cfg.tstar_max = std::atof(argv[++i]);
        else if (a == "--trigger") cfg.trigger = std::atof(argv[++i]);
        else if (a == "--d-cut") cfg.d_cut = std::atof(argv[++i]);
        else if (a == "--threads") cfg.threads = std::atoi(argv[++i]);
        else if (a == "--out") cfg.out = argv[++i];
        else bad = true;
    }
    if (tracing && numbers.size() >= 4) return trace(numbers);
    if (probing && !bad && numbers.size() == 4) return probe(numbers, cfg);
    if (bad || tracing || probing || cfg.out.empty() || cfg.grid < 1 || cfg.threads < 1 || !(cfg.tstar_max > 0.0)) {
        std::fprintf(stderr, "usage: search_d2 --out DIR [--grid 128] [--tstar-max 60] [--trigger 1.0] "
                             "[--d-cut 1e-4] [--threads 12]\n       search_d2 --trace x y z t1 [t2 ...]\n"
                             "       search_d2 --probe x y z T_half [--trigger ...] (diagnostic)\n");
        return 2;
    }
    return search(cfg);
}
