// Search for collisionless spatial brake orbits of the C2 "twisted tetrahedron"
// 4-body problem (G = 1, m1 = m2 = 1, m3 = m4 = m, zero initial velocity).
//
// Reduced 10D state: {x1, y1, z1, x3, y3, v1x, v1y, v1z, v3x, v3y} with
//   r2 = (-x1,-y1, z1), r3 = (x3, y3,-z1/m), r4 = (-x3,-y3,-z1/m).
//
// Nothing here is authoritative: every hit must pass verifier/verify.py.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#include <omp.h>

namespace {

constexpr int N = 10;
using State = std::array<double, N>;
constexpr double PI = 3.14159265358979323846;

struct Config {
    double m = 1.0;
    long long start = 0;
    long long count = 5000;
    double tstar_max = 20.0;  // cap on T_half * |E|^1.5
    double trigger = 0.25;
    int threads = 12;
    std::string out = "solutions";
    bool selftest = false;
    double rtol = 1e-13, atol = 1e-14;  // --selftest only
    double r_cutoff = 1e-3;
    long long max_steps = 200000;
};

constexpr double SCAN_RTOL = 1e-9, SCAN_ATOL = 1e-10;
constexpr double FINE_RTOL = 1e-13, FINE_ATOL = 1e-14;

// Integrator tolerance and brake_err target of one Levenberg-Marquardt stage.
struct Stage {
    double rtol, atol, tol;
};
constexpr Stage CONVERGE{FINE_RTOL, FINE_ATOL, 1e-12};
// Removes the integrator error left in the initial condition; long unstable
// orbits amplify it past the verifier's closure threshold.
constexpr Stage POLISH{1e-15, 1e-17, 2e-14};

// ------------------------------------------------------------------ physics

struct Dist {
    double d12, d34, d13, d14;
    double min() const { return std::min({d12, d34, d13, d14}); }
};

inline Dist distances(const State& y, double m) {
    const double dz = y[2] * (1.0 + 1.0 / m);
    const double ax = y[0] - y[3], ay = y[1] - y[4];
    const double bx = y[0] + y[3], by = y[1] + y[4];
    return {2.0 * std::sqrt(y[0] * y[0] + y[1] * y[1]),
            2.0 * std::sqrt(y[3] * y[3] + y[4] * y[4]),
            std::sqrt(ax * ax + ay * ay + dz * dz),
            std::sqrt(bx * bx + by * by + dz * dz)};
}

inline void rhs(const State& y, double m, State& f) {
    const Dist d = distances(y, m);
    const double i12 = 1.0 / (d.d12 * d.d12 * d.d12);
    const double i34 = 1.0 / (d.d34 * d.d34 * d.d34);
    const double i13 = 1.0 / (d.d13 * d.d13 * d.d13);
    const double i14 = 1.0 / (d.d14 * d.d14 * d.d14);
    const double x1 = y[0], y1 = y[1], x3 = y[3], y3 = y[4];
    const double dz = y[2] * (1.0 + 1.0 / m);

    f[0] = y[5];
    f[1] = y[6];
    f[2] = y[7];
    f[3] = y[8];
    f[4] = y[9];
    f[5] = -2.0 * x1 * i12 + m * ((x3 - x1) * i13 - (x3 + x1) * i14);
    f[6] = -2.0 * y1 * i12 + m * ((y3 - y1) * i13 - (y3 + y1) * i14);
    f[7] = -m * dz * (i13 + i14);
    f[8] = -2.0 * m * x3 * i34 + (x1 - x3) * i13 - (x1 + x3) * i14;
    f[9] = -2.0 * m * y3 * i34 + (y1 - y3) * i13 - (y1 + y3) * i14;
}

inline double energy(const State& y, double m) {
    const Dist d = distances(y, m);
    const double K = y[5] * y[5] + y[6] * y[6] + (1.0 + 1.0 / m) * y[7] * y[7] +
                     m * (y[8] * y[8] + y[9] * y[9]);
    return K - (1.0 / d.d12 + m * m / d.d34 + 2.0 * m / d.d13 + 2.0 * m / d.d14);
}

inline double r_char(double E, double m) { return (1.0 + 4.0 * m + m * m) / std::fabs(E); }
inline double v_char(double E, double m) { return std::sqrt(std::fabs(E) / (2.0 * (1.0 + m))); }

inline double max_speed(const State& y, double m) {
    const double s1 = y[5] * y[5] + y[6] * y[6] + y[7] * y[7];
    const double v3z = y[7] / m;
    const double s3 = y[8] * y[8] + y[9] * y[9] + v3z * v3z;
    return std::sqrt(std::max(s1, s3));
}

// --------------------------------------------------------------- integrator

enum class Status { OK, ABORT_COLLISION, ABORT_STEPS, ABORT_NAN, STOPPED };

struct Step {
    double t0 = 0.0, h = 0.0;
    State y0{}, f0{}, y1{}, f1{};

    // Cubic Hermite interpolation of the whole state at time t.
    State at(double t) const {
        const double s = (t - t0) / h, s2 = s * s, s3 = s2 * s;
        const double h00 = 2 * s3 - 3 * s2 + 1, h10 = s3 - 2 * s2 + s;
        const double h01 = -2 * s3 + 3 * s2, h11 = s3 - s2;
        State y;
        for (int i = 0; i < N; ++i)
            y[i] = h00 * y0[i] + h10 * h * f0[i] + h01 * y1[i] + h11 * h * f1[i];
        return y;
    }
};

// Adaptive Dormand-Prince 5(4) with FSAL and compensated state update.
// `observe(step)` is called after each accepted step; returning false stops.
template <class Observer>
Status integrate(State& y, double m, double T, double rtol, double atol, double d_abort,
                 long long max_steps, Observer&& observe) {
    static constexpr double
        a21 = 1.0 / 5,
        a31 = 3.0 / 40, a32 = 9.0 / 40,
        a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9,
        a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561, a54 = -212.0 / 729,
        a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247, a64 = 49.0 / 176,
        a65 = -5103.0 / 18656,
        b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784,
        b6 = 11.0 / 84,
        e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200,
        e6 = 22.0 / 525, e7 = -1.0 / 40;

    State k1, k2, k3, k4, k5, k6, k7, tmp, ynew, carry{}, carry_new;
    rhs(y, m, k1);
    double t = 0.0;
    double h = std::min(T, 1e-4);
    Step step;

    for (long long n = 0; t < T; ++n) {
        if (n >= max_steps) return Status::ABORT_STEPS;
        const bool last = t + h >= T;
        if (last) h = T - t;

        for (int i = 0; i < N; ++i) tmp[i] = y[i] + h * a21 * k1[i];
        rhs(tmp, m, k2);
        for (int i = 0; i < N; ++i) tmp[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
        rhs(tmp, m, k3);
        for (int i = 0; i < N; ++i)
            tmp[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
        rhs(tmp, m, k4);
        for (int i = 0; i < N; ++i)
            tmp[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
        rhs(tmp, m, k5);
        for (int i = 0; i < N; ++i)
            tmp[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] +
                                 a65 * k5[i]);
        rhs(tmp, m, k6);
        for (int i = 0; i < N; ++i) {
            const double inc =
                h * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]) - carry[i];
            ynew[i] = y[i] + inc;
            carry_new[i] = (ynew[i] - y[i]) - inc;
        }
        rhs(ynew, m, k7);

        double err = 0.0;
        for (int i = 0; i < N; ++i) {
            const double e = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] +
                                  e6 * k6[i] + e7 * k7[i]);
            const double sc = atol + rtol * std::max(std::fabs(y[i]), std::fabs(ynew[i]));
            const double r = std::fabs(e) / sc;
            if (!(r <= err)) err = r;  // also propagates NaN
        }
        if (!std::isfinite(err)) return Status::ABORT_NAN;

        const double factor =
            err > 0.0 ? std::min(5.0, std::max(0.2, 0.9 * std::pow(err, -0.2))) : 5.0;
        if (err <= 1.0) {
            step.t0 = t;
            step.h = h;
            step.y0 = y;
            step.f0 = k1;
            step.y1 = ynew;
            step.f1 = k7;
            t = last ? T : t + h;
            y = ynew;
            carry = carry_new;
            k1 = k7;
            if (distances(y, m).min() < d_abort) return Status::ABORT_COLLISION;
            if (!observe(step)) return Status::STOPPED;
        }
        h *= factor;
        if (t < T && t + h == t) return Status::ABORT_STEPS;
    }
    return Status::OK;
}

// ----------------------------------------------------------- minima tracking

// Finds local minima of a scalar function of the state along a trajectory,
// sampling 4 points per step on the Hermite interpolant and refining each
// bracket by golden-section search.
template <class Func>
class MinimaTracker {
public:
    MinimaTracker(Func func, const State& y0) : func_(func) {
        b_t_ = 0.0;
        b_v_ = func_(y0);
        a_v_ = b_v_;
    }

    // found(t_min, value) is called for every interior local minimum.
    // sample(t, value) is called for every sample, in time order.
    template <class Found, class Sample>
    void add(const Step& step, Found&& found, Sample&& sample) {
        prev_ = cur_;
        cur_ = step;
        for (int k = 1; k <= 4; ++k) {
            const double t = step.t0 + step.h * (0.25 * k);
            const double v = func_(k == 4 ? step.y1 : step.at(t));
            if (count_ >= 1 && b_v_ <= a_v_ && b_v_ < v) refine(a_t_, t, found);
            sample(t, v);
            a_t_ = b_t_;
            a_v_ = b_v_;
            b_t_ = t;
            b_v_ = v;
            ++count_;
        }
    }

private:
    double eval(double t) const { return func_(t >= cur_.t0 ? cur_.at(t) : prev_.at(t)); }

    template <class Found>
    void refine(double lo, double hi, Found&& found) const {
        const double g = 0.6180339887498949;
        double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
        double f1 = eval(x1), f2 = eval(x2);
        for (int i = 0; i < 48; ++i) {
            if (f1 < f2) {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - g * (hi - lo);
                f1 = eval(x1);
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + g * (hi - lo);
                f2 = eval(x2);
            }
        }
        if (f1 < f2)
            found(x1, f1);
        else
            found(x2, f2);
    }

    Func func_;
    Step prev_{}, cur_{};
    double a_t_ = 0.0, a_v_ = 0.0, b_t_ = 0.0, b_v_ = 0.0;
    long long count_ = 0;
};

// ---------------------------------------------------------------- scanning

struct Candidate {
    double t = 0.0, s = 1e300;
};

struct Params {
    double x3, y3, z1, th;  // th = T_half
};

State initial_state(const Params& p) { return {1.0, 0.0, p.z1, p.x3, p.y3, 0, 0, 0, 0, 0}; }

// Coarse integration; returns up to 3 best local speed minima below the trigger.
Status scan(const Params& p, const Config& cfg, std::array<Candidate, 3>& best, int& n_best) {
    State y = initial_state(p);
    const double m = cfg.m;
    const double E = energy(y, m);
    n_best = 0;
    if (!(E < 0.0)) return Status::ABORT_NAN;
    const double V = v_char(E, m);
    const double T_max = cfg.tstar_max / std::pow(std::fabs(E), 1.5);
    const double d_abort = cfg.r_cutoff * r_char(E, m);
    if (distances(y, m).min() < d_abort) return Status::ABORT_COLLISION;

    double armed_at = 1e300;  // first time the normalised speed exceeds 0.05
    auto speed = [m, V](const State& s) { return max_speed(s, m) / V; };
    MinimaTracker<decltype(speed)> tracker(speed, y);
    auto found = [&](double t, double s) {
        if (t <= armed_at || s >= cfg.trigger) return;
        if (n_best < 3) {
            best[n_best++] = {t, s};
        } else {
            int worst = 0;
            for (int i = 1; i < 3; ++i)
                if (best[i].s > best[worst].s) worst = i;
            if (s < best[worst].s) best[worst] = {t, s};
        }
    };
    auto sample = [&](double t, double s) {
        if (s > 0.05 && t < armed_at) armed_at = t;
    };
    return integrate(y, m, T_max, SCAN_RTOL, SCAN_ATOL, d_abort, cfg.max_steps,
                     [&](const Step& st) {
                         tracker.add(st, found, sample);
                         return true;
                     });
}

// ------------------------------------------------------------- refinement

struct Eval {
    std::array<double, 5> F;  // velocities at T_half
    std::array<double, 5> a;  // accelerations at T_half
    double norm2, brake_err;
};

bool residual(const Params& p, const Config& cfg, const Stage& stage, Eval& out) {
    if (!(p.th > 0.0) || !std::isfinite(p.x3 + p.y3 + p.z1 + p.th)) return false;
    State y = initial_state(p);
    const double m = cfg.m;
    const double E = energy(y, m);
    if (!(E < 0.0) || !std::isfinite(E)) return false;
    // A step far beyond the scan window is a runaway, not a refinement.
    if (p.th * std::pow(std::fabs(E), 1.5) > 2.0 * cfg.tstar_max) return false;
    const double d_abort = cfg.r_cutoff * r_char(E, m);
    if (distances(y, m).min() < d_abort) return false;
    if (integrate(y, m, p.th, stage.rtol, stage.atol, d_abort, cfg.max_steps,
                  [](const Step&) { return true; }) != Status::OK)
        return false;
    State f;
    rhs(y, m, f);
    out.norm2 = 0.0;
    double mx = std::fabs(y[7]) / m;
    for (int i = 0; i < 5; ++i) {
        out.F[i] = y[5 + i];
        out.a[i] = f[5 + i];
        out.norm2 += out.F[i] * out.F[i];
        mx = std::max(mx, std::fabs(out.F[i]));
    }
    out.brake_err = mx / v_char(E, m);
    return std::isfinite(out.norm2);
}

bool solve4(double A[4][4], double b[4], double x[4]) {
    for (int c = 0; c < 4; ++c) {
        int piv = c;
        for (int r = c + 1; r < 4; ++r)
            if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
        if (!(std::fabs(A[piv][c]) > 0.0)) return false;
        if (piv != c) {
            for (int k = 0; k < 4; ++k) std::swap(A[c][k], A[piv][k]);
            std::swap(b[c], b[piv]);
        }
        for (int r = c + 1; r < 4; ++r) {
            const double f = A[r][c] / A[c][c];
            for (int k = c; k < 4; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int r = 3; r >= 0; --r) {
        double s = b[r];
        for (int k = r + 1; k < 4; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
        if (!std::isfinite(x[r])) return false;
    }
    return true;
}

// Levenberg-Marquardt on p = (x3, y3, z1, T_half). True if brake_err < stage.tol.
// p only ever moves to points with a smaller residual.
bool refine(Params& p, const Config& cfg, const Stage& stage, double& brake_err) {
    constexpr double DELTA = 1e-7;
    Eval cur;
    if (!residual(p, cfg, stage, cur)) return false;
    double lambda = 1e-3;
    double J[5][4];
    bool need_jacobian = true;
    for (int it = 0; it < 30 && cur.brake_err >= stage.tol; ++it) {
        if (need_jacobian) {
            for (int c = 0; c < 3; ++c) {
                Params plus = p, minus = p;
                double* pp = c == 0 ? &plus.x3 : c == 1 ? &plus.y3 : &plus.z1;
                double* pm = c == 0 ? &minus.x3 : c == 1 ? &minus.y3 : &minus.z1;
                *pp += DELTA;
                *pm -= DELTA;
                Eval ep, em;
                if (!residual(plus, cfg, stage, ep) || !residual(minus, cfg, stage, em)) return false;
                for (int r = 0; r < 5; ++r) J[r][c] = (ep.F[r] - em.F[r]) / (*pp - *pm);
            }
            for (int r = 0; r < 5; ++r) J[r][3] = cur.a[r];
            need_jacobian = false;
        }
        double A[4][4], g[4], dp[4];
        for (int i = 0; i < 4; ++i) {
            g[i] = 0.0;
            for (int r = 0; r < 5; ++r) g[i] -= J[r][i] * cur.F[r];
            for (int k = 0; k < 4; ++k) {
                A[i][k] = 0.0;
                for (int r = 0; r < 5; ++r) A[i][k] += J[r][i] * J[r][k];
            }
        }
        for (int i = 0; i < 4; ++i) A[i][i] += lambda * std::max(A[i][i], 1e-12);
        if (!solve4(A, g, dp)) break;
        const Params trial{p.x3 + dp[0], p.y3 + dp[1], p.z1 + dp[2], p.th + dp[3]};
        Eval next;
        if (residual(trial, cfg, stage, next) && next.norm2 < cur.norm2) {
            p = trial;
            cur = next;
            lambda = std::max(lambda * 0.25, 1e-12);
            need_jacobian = true;
        } else {
            lambda *= 10.0;
            if (lambda > 1e12) break;
        }
    }
    brake_err = cur.brake_err;
    return cur.brake_err < stage.tol;
}

// ----------------------------------------------------------- final filters

enum class Verdict { ACCEPT, PLANAR, COLLISION, TRIVIAL, NOT_PRIMITIVE };

struct Solution {
    Params p;
    double E, T_star, d_min_norm, brake_err;
    long long seed;
    int cand;
};

Verdict classify(const Params& p, const Config& cfg, double& d_min_norm) {
    if (std::min({std::fabs(p.x3), std::fabs(p.y3), std::fabs(p.z1)}) < 1e-3)
        return Verdict::PLANAR;
    State y = initial_state(p);
    const double m = cfg.m;
    const double E = energy(y, m);
    const double R = r_char(E, m), V = v_char(E, m);

    auto speed = [m, V](const State& s) { return max_speed(s, m) / V; };
    auto dist = [m](const State& s) { return distances(s, m).min(); };
    MinimaTracker<decltype(speed)> speed_tracker(speed, y);
    MinimaTracker<decltype(dist)> dist_tracker(dist, y);
    double dmin = dist(y), smax = 0.0;
    bool early_stop = false;

    const Status st = integrate(
        y, m, p.th, FINE_RTOL, FINE_ATOL, cfg.r_cutoff * R, cfg.max_steps, [&](const Step& s) {
            speed_tracker.add(
                s,
                [&](double t, double v) {
                    if (t > 0.02 * p.th && t < 0.98 * p.th && v < 1e-4) early_stop = true;
                },
                [&](double, double v) { smax = std::max(smax, v); });
            dist_tracker.add(
                s, [&](double, double d) { dmin = std::min(dmin, d); },
                [&](double, double d) { dmin = std::min(dmin, d); });
            return true;
        });
    d_min_norm = dmin / R;
    if (st != Status::OK || !(d_min_norm > 1e-3)) return Verdict::COLLISION;
    // T_half -> 0 satisfies v(T_half) = 0 trivially: require the system to move.
    if (smax < 0.05) return Verdict::TRIVIAL;
    if (early_stop) return Verdict::NOT_PRIMITIVE;
    return Verdict::ACCEPT;
}

// ------------------------------------------------------------------ output

bool write_json(const Solution& s, const Config& cfg, std::string& path) {
    char name[128];
    std::snprintf(name, sizeof name, "c2_m%g_T%.8f_d%.5f", cfg.m, s.T_star, s.d_min_norm);
    path = (std::filesystem::path(cfg.out) / (std::string(name) + ".json")).string();
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) return false;
    const double m = cfg.m, x3 = s.p.x3, y3 = s.p.y3, z1 = s.p.z1, z3 = -z1 / m;
    std::fprintf(f, "{\n  \"name\": \"%s\",\n  \"G\": 1.0,\n", name);
    std::fprintf(f, "  \"masses\": [1.0, 1.0, %.17g, %.17g],\n", m, m);
    std::fprintf(f, "  \"T\": %.17g,\n", 2.0 * s.p.th);
    std::fprintf(f,
                 "  \"positions\": [[1.0, 0.0, %.17g], [-1.0, 0.0, %.17g], "
                 "[%.17g, %.17g, %.17g], [%.17g, %.17g, %.17g]],\n",
                 z1, z1, x3, y3, z3, -x3, -y3, z3);
    std::fprintf(f, "  \"velocities\": [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]],\n");
    std::fprintf(f, "  \"T_star\": %.17g,\n  \"energy\": %.17g,\n", s.T_star, s.E);
    std::fprintf(f,
                 "  \"metadata\": {\"source\": \"search_c2\", \"seed\": %lld, "
                 "\"brake_err\": %.17g, \"d_min_norm\": %.17g}\n}\n",
                 s.seed, s.brake_err, s.d_min_norm);
    return std::fclose(f) == 0;
}

// ---------------------------------------------------------------- selftest

int selftest(double rtol, double atol) {
    const double m = 1.0;
    for (double T : {1.0, 2.5}) {
        State y = initial_state({0.3, 0.9, 0.8, 0.0});
        const double E0 = energy(y, m);
        const Status st = integrate(y, m, T, rtol, atol, 0.0, 10000000,
                                    [](const Step&) { return true; });
        if (st != Status::OK) {
            std::fprintf(stderr, "selftest integration failed at T=%g\n", T);
            return 1;
        }
        std::printf("STATE %.17g", T);
        for (double v : y) std::printf(" %.17g", v);
        std::printf("\nENERGY %.17g %.17g %.17g\n", T, energy(y, m),
                    std::fabs((energy(y, m) - E0) / E0));
    }
    return 0;
}

// ------------------------------------------------------------------ search

double frac(double x) { return x - std::floor(x); }

// Deterministic R3 low-discrepancy seed inside the fundamental domain.
Params seed_point(long long i, double m) {
    constexpr double phi = 1.220744084605759475;
    const double n = static_cast<double>(i + 1);
    const double u = frac(0.5 + n / phi);
    const double v = frac(0.5 + n / (phi * phi));
    const double w = frac(0.5 + n / (phi * phi * phi));
    const double rho_max = m == 1.0 ? 1.0 : 2.2;
    const double rho = 0.2 + (rho_max - 0.2) * u;
    const double ang = 0.05 + (PI / 2 - 0.1) * v;
    return {rho * std::cos(ang), rho * std::sin(ang), 0.15 + 1.85 * w, 0.0};
}

int search(const Config& cfg) {
    std::filesystem::create_directories(cfg.out);
    std::vector<Solution> hits;
    long long n_coll = 0, n_steps = 0, n_nan = 0, n_cand = 0, n_conv = 0;
    long long n_planar = 0, n_fcoll = 0, n_trivial = 0, n_nonprim = 0;
    double best_fail = 1e300;
    omp_set_num_threads(cfg.threads);
    const auto t0 = std::chrono::steady_clock::now();

#pragma omp parallel for schedule(dynamic, 32) \
    reduction(+ : n_coll, n_steps, n_nan, n_cand, n_conv, n_planar, n_fcoll, n_trivial, n_nonprim)
    for (long long i = 0; i < cfg.count; ++i) {
        const long long seed = cfg.start + i;
        const Params base = seed_point(seed, cfg.m);
        std::array<Candidate, 3> best;
        int n_best = 0;
        const Status st = scan(base, cfg, best, n_best);
        n_coll += st == Status::ABORT_COLLISION;
        n_steps += st == Status::ABORT_STEPS;
        n_nan += st == Status::ABORT_NAN;
        std::sort(best.begin(), best.begin() + n_best,
                  [](const Candidate& a, const Candidate& b) { return a.t < b.t; });
        for (int c = 0; c < n_best; ++c) {
            ++n_cand;
            Params p = base;
            p.th = best[c].t;
            double err = 1e300;
            if (!refine(p, cfg, CONVERGE, err)) {
#pragma omp critical(best_fail)
                best_fail = std::min(best_fail, err);
                continue;
            }
            ++n_conv;
            // Best effort: the orbit is already converged if the target is missed.
            refine(p, cfg, POLISH, err);
            double dmin = 0.0;
            const Verdict v = classify(p, cfg, dmin);
            n_planar += v == Verdict::PLANAR;
            n_fcoll += v == Verdict::COLLISION;
            n_trivial += v == Verdict::TRIVIAL;
            n_nonprim += v == Verdict::NOT_PRIMITIVE;
            if (v != Verdict::ACCEPT) continue;
            const double E = energy(initial_state(p), cfg.m);
            const Solution s{p, E, 2.0 * p.th * std::pow(std::fabs(E), 1.5), dmin, err, seed, c};
#pragma omp critical(hits)
            hits.push_back(s);
        }
    }

    const double wall =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Deduplicate in seed order so the output does not depend on thread timing.
    std::sort(hits.begin(), hits.end(), [](const Solution& a, const Solution& b) {
        return a.seed != b.seed ? a.seed < b.seed : a.cand < b.cand;
    });
    std::vector<Solution> unique;
    for (const Solution& s : hits) {
        const bool dup = std::any_of(unique.begin(), unique.end(), [&](const Solution& u) {
            return std::fabs(u.T_star - s.T_star) < 1e-5 * u.T_star &&
                   std::fabs(u.d_min_norm - s.d_min_norm) < 1e-4;
        });
        if (!dup) unique.push_back(s);
    }

    std::printf("m=%g seeds=[%lld, %lld) tstar_max=%g trigger=%g threads=%d\n", cfg.m,
                cfg.start, cfg.start + cfg.count, cfg.tstar_max, cfg.trigger, cfg.threads);
    std::printf("wall time            : %.3f s\n", wall);
    std::printf("trajectories/sec     : %.1f (scan + refinement)\n", cfg.count / wall);
    std::printf("scan aborts          : collision=%lld steps=%lld nan=%lld\n", n_coll, n_steps,
                n_nan);
    std::printf("candidates           : %lld\n", n_cand);
    std::printf("converged            : %lld\n", n_conv);
    std::printf("rejected             : planar=%lld collision=%lld trivial=%lld "
                "non-primitive=%lld\n",
                n_planar, n_fcoll, n_trivial, n_nonprim);
    if (best_fail < 1e300)
        std::printf("best unconverged err : %.3e\n", best_fail);
    std::printf("accepted hits        : %zu\n", hits.size());
    std::printf("unique orbits        : %zu\n", unique.size());

    int rc = 0;
    for (const Solution& s : unique) {
        std::string path;
        if (write_json(s, cfg, path)) {
            std::printf("ORBIT seed=%lld T*=%.10f d_min=%.5f brake_err=%.2e %s\n", s.seed,
                        s.T_star, s.d_min_norm, s.brake_err, path.c_str());
        } else {
            std::fprintf(stderr, "cannot write %s\n", path.c_str());
            rc = 1;
        }
    }
    return rc;
}

bool parse(int argc, char** argv, Config& cfg) {
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--selftest") {
            cfg.selftest = true;
            continue;
        }
        if (i + 1 >= argc) return false;
        const char* v = argv[++i];
        char* end = nullptr;
        if (a == "--out") {
            cfg.out = v;
            continue;
        }
        const double x = std::strtod(v, &end);
        if (end == v || *end != '\0' || !std::isfinite(x)) return false;
        if (a == "--m") cfg.m = x;
        else if (a == "--start") cfg.start = static_cast<long long>(x);
        else if (a == "--count") cfg.count = static_cast<long long>(x);
        else if (a == "--tstar-max") cfg.tstar_max = x;
        else if (a == "--trigger") cfg.trigger = x;
        else if (a == "--rtol") cfg.rtol = x;
        else if (a == "--atol") cfg.atol = x;
        else if (a == "--threads") cfg.threads = static_cast<int>(x);
        else if (a == "--r-cutoff") cfg.r_cutoff = x;
        else if (a == "--max-steps") cfg.max_steps = static_cast<long long>(x);
        else return false;
    }
    return cfg.m > 0 && cfg.start >= 0 && cfg.count > 0 && cfg.tstar_max > 0 &&
           cfg.threads > 0 && cfg.max_steps > 0;
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    if (!parse(argc, argv, cfg)) {
        std::fprintf(stderr,
                     "usage: search_c2 [--m M] [--start N] [--count N] [--tstar-max X] "
                     "[--trigger X] [--threads N] [--out DIR] [--r-cutoff X] [--max-steps N] "
                     "[--selftest [--rtol X --atol X]] "
                     "\n");
        return 2;
    }
    return cfg.selftest ? selftest(cfg.rtol, cfg.atol) : search(cfg);
}
