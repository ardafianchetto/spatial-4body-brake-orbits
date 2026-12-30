// Continuation of a spatial 4-body brake orbit (G = 1) in the four masses.
//
// Predictor-corrector along m(s) = (1 - s) * m_start + s * m_target. The full 24D
// system is integrated and neither a spatial nor a mass symmetry is assumed.
//
// Shape coordinates u = (ax, ay, wx, wy, wz), with translation, rotation and scale fixed:
//   r1 - r2 = (2, 0, 0),  r3 - r4 = (2 ax, 2 ay, 0),  com(1,2) - com(3,4) = w,  sum m_i r_i = 0.
// With --arclength s is an unknown too and the branch is followed through folds in s.
//
// Unknowns p = (u, T_half). The residual is the 12 mass-weighted velocities at T_half; six of
// them are dependent because linear and angular momentum vanish, so solutions are isolated.
//
// Nothing here is authoritative: every result must pass verifier/verify.py.

#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int N = 24;  // r0..r3, v0..v3
constexpr int NP = 6;  // ax, ay, wx, wy, wz, T_half
constexpr int NF = 12;
using State = std::array<double, N>;
using Masses = std::array<double, 4>;
using Params = std::array<double, NP>;
constexpr int PAIRS[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

constexpr double D_ABORT = 1e-4;  // in units of R_char
constexpr double FD_DELTA = 1e-7;
constexpr double AY_MIN = 1e-4;
constexpr long long MAX_STEPS = 2000000;

// Integrator tolerance, brake_err target and iteration limit of the corrector.
struct Stage {
    double rtol, atol, tol;
    int max_iter;
};
constexpr Stage TRACK{1e-13, 1e-14, 1e-11, 25};
constexpr Stage POLISH{1e-15, 1e-17, 2e-14, 12};  // tol: stop early at round-off level
constexpr double POLISH_ACCEPT = 1e-12;

// ------------------------------------------------------------------ physics

inline double distance2(const State& y, int i, int j, double d[3]) {
    for (int k = 0; k < 3; ++k) d[k] = y[3 * j + k] - y[3 * i + k];
    return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
}

double min_distance(const State& y) {
    double best = 1e300, d[3];
    for (const auto& pr : PAIRS) best = std::min(best, distance2(y, pr[0], pr[1], d));
    return std::sqrt(best);
}

inline void rhs(const State& y, const Masses& m, State& f) {
    for (int i = 0; i < 12; ++i) {
        f[i] = y[12 + i];
        f[12 + i] = 0.0;
    }
    for (const auto& pr : PAIRS) {
        const int i = pr[0], j = pr[1];
        double d[3];
        const double d2 = distance2(y, i, j, d);
        const double c = 1.0 / (d2 * std::sqrt(d2));
        for (int k = 0; k < 3; ++k) {
            f[12 + 3 * i + k] += m[j] * c * d[k];
            f[12 + 3 * j + k] -= m[i] * c * d[k];
        }
    }
}

double energy(const State& y, const Masses& m) {
    double E = 0.0, d[3];
    for (int i = 0; i < 4; ++i) {
        const double* v = &y[12 + 3 * i];
        E += 0.5 * m[i] * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    }
    for (const auto& pr : PAIRS) E -= m[pr[0]] * m[pr[1]] / std::sqrt(distance2(y, pr[0], pr[1], d));
    return E;
}

double r_char(const Masses& m, double E) {
    double s = 0.0;
    for (const auto& pr : PAIRS) s += m[pr[0]] * m[pr[1]];
    return s / std::fabs(E);
}

double v_char(const Masses& m, double E) {
    return std::sqrt(std::fabs(E) / (m[0] + m[1] + m[2] + m[3]));
}

// --------------------------------------------------------------- integrator

// Adaptive Dormand-Prince 5(4) with FSAL and compensated state update.
// d_min receives the smallest pair distance over the accepted steps.
bool integrate(State& y, const Masses& m, double T, double rtol, double atol, double d_abort,
               double& d_min) {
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

    d_min = min_distance(y);
    if (!(d_min > d_abort)) return false;
    State k1, k2, k3, k4, k5, k6, k7, tmp, ynew, carry{}, carry_new;
    rhs(y, m, k1);
    double t = 0.0, h = std::min(T, 1e-4);

    for (long long n = 0; t < T; ++n) {
        if (n >= MAX_STEPS) return false;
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
        if (!std::isfinite(err)) return false;

        if (err <= 1.0) {
            t = last ? T : t + h;
            y = ynew;
            carry = carry_new;
            k1 = k7;
            d_min = std::min(d_min, min_distance(y));
            if (d_min < d_abort) return false;
        }
        h *= err > 0.0 ? std::min(5.0, std::max(0.2, 0.9 * std::pow(err, -0.2))) : 5.0;
        if (t < T && t + h == t) return false;
    }
    return true;
}

// ------------------------------------------------------------- shape space

State initial_state(const Params& p, const Masses& m) {
    const double M12 = m[0] + m[1], M34 = m[2] + m[3], M = M12 + M34;
    const double e12[3] = {2.0, 0.0, 0.0}, e34[3] = {2.0 * p[0], 2.0 * p[1], 0.0};
    State y{};
    for (int k = 0; k < 3; ++k) {
        const double R12 = M34 / M * p[2 + k], R34 = -M12 / M * p[2 + k];
        y[k] = R12 + m[1] / M12 * e12[k];
        y[3 + k] = R12 - m[0] / M12 * e12[k];
        y[6 + k] = R34 + m[3] / M34 * e34[k];
        y[9 + k] = R34 - m[2] / M34 * e34[k];
    }
    return y;
}

// Centre, scale and rotate positions into the canonical frame and extract p.
Params align(std::array<double, 12> r, const Masses& m, double T_half) {
    const double M = m[0] + m[1] + m[2] + m[3];
    for (int k = 0; k < 3; ++k) {
        double c = 0.0;
        for (int i = 0; i < 4; ++i) c += m[i] * r[3 * i + k] / M;
        for (int i = 0; i < 4; ++i) r[3 * i + k] -= c;
    }
    double e1[3], e2[3], e3[3], d34[3], n1 = 0.0, proj = 0.0, n2 = 0.0;
    for (int k = 0; k < 3; ++k) {
        e1[k] = r[k] - r[3 + k];
        n1 += e1[k] * e1[k];
    }
    n1 = std::sqrt(n1);
    if (!(n1 > 0.0)) throw std::runtime_error("bodies 1 and 2 coincide");
    for (int k = 0; k < 3; ++k) {
        e1[k] /= n1;
        d34[k] = r[6 + k] - r[9 + k];
        proj += d34[k] * e1[k];
    }
    for (int k = 0; k < 3; ++k) {
        e2[k] = d34[k] - proj * e1[k];
        n2 += e2[k] * e2[k];
    }
    n2 = std::sqrt(n2);
    if (!(n2 / n1 > AY_MIN)) throw std::runtime_error("r1-r2 and r3-r4 are parallel: frame undefined");
    for (int k = 0; k < 3; ++k) e2[k] /= n2;
    for (int k = 0; k < 3; ++k)
        e3[k] = e1[(k + 1) % 3] * e2[(k + 2) % 3] - e1[(k + 2) % 3] * e2[(k + 1) % 3];

    const double scale = 2.0 / n1;
    std::array<double, 12> q;
    for (int i = 0; i < 4; ++i) {
        const double* a = &r[3 * i];
        q[3 * i] = scale * (e1[0] * a[0] + e1[1] * a[1] + e1[2] * a[2]);
        q[3 * i + 1] = scale * (e2[0] * a[0] + e2[1] * a[1] + e2[2] * a[2]);
        q[3 * i + 2] = scale * (e3[0] * a[0] + e3[1] * a[1] + e3[2] * a[2]);
    }
    Params p{};
    p[0] = 0.5 * (q[6] - q[9]);
    p[1] = 0.5 * (q[7] - q[10]);
    for (int k = 0; k < 3; ++k)
        p[2 + k] = (m[0] * q[k] + m[1] * q[3 + k]) / (m[0] + m[1]) -
                   (m[2] * q[6 + k] + m[3] * q[9 + k]) / (m[2] + m[3]);
    p[5] = T_half * std::pow(scale, 1.5);

    const State y = initial_state(p, m);
    double diff = 0.0;
    for (int i = 0; i < 12; ++i) diff = std::max(diff, std::fabs(y[i] - q[i]));
    std::printf("ALIGN max_diff=%.3e\n", diff);
    if (!(diff < 1e-12)) throw std::runtime_error("canonical reconstruction error >= 1e-12");
    return p;
}

// --------------------------------------------------------------- corrector

struct Eval {
    std::array<double, NF> F, Ft;  // mass-weighted velocities and accelerations at T_half
    double norm2, brake_err, d_min_norm, E;
};

bool residual(const Params& p, const Masses& m, const Stage& stage, Eval& out) {
    for (double x : p)
        if (!std::isfinite(x)) return false;
    if (!(p[5] > 0.0) || std::fabs(p[1]) < AY_MIN) return false;
    State y = initial_state(p, m);
    out.E = energy(y, m);
    if (!(out.E < 0.0) || !std::isfinite(out.E)) return false;
    const double R = r_char(m, out.E);
    double d_min;
    if (!integrate(y, m, p[5], stage.rtol, stage.atol, D_ABORT * R, d_min)) return false;
    out.d_min_norm = d_min / R;

    State f;
    rhs(y, m, f);
    double v2max = 0.0;
    out.norm2 = 0.0;
    for (int i = 0; i < 4; ++i) {
        const double w = std::sqrt(m[i]);
        double v2 = 0.0;
        for (int k = 3 * i; k < 3 * i + 3; ++k) {
            out.F[k] = w * y[12 + k];
            out.Ft[k] = w * f[12 + k];
            v2 += y[12 + k] * y[12 + k];
            out.norm2 += out.F[k] * out.F[k];
        }
        v2max = std::max(v2max, v2);
    }
    out.brake_err = std::sqrt(v2max) / v_char(m, out.E);
    return std::isfinite(out.norm2);
}

template <int K>
bool solve(double (&A)[K][K], double (&b)[K], double (&x)[K]) {
    for (int c = 0; c < K; ++c) {
        int piv = c;
        for (int r = c + 1; r < K; ++r)
            if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
        if (!(std::fabs(A[piv][c]) > 0.0)) return false;
        if (piv != c) {
            for (int k = 0; k < K; ++k) std::swap(A[c][k], A[piv][k]);
            std::swap(b[c], b[piv]);
        }
        for (int r = c + 1; r < K; ++r) {
            const double f = A[r][c] / A[c][c];
            for (int k = c; k < K; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int r = K - 1; r >= 0; --r) {
        double s = b[r];
        for (int k = r + 1; k < K; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
        if (!std::isfinite(x[r])) return false;
    }
    return true;
}

struct Correction {
    Params p;
    Eval e;
    int iterations = 0;  // trial steps, accepted or not
    bool ok = false;     // the start point could be evaluated
};

// Levenberg-Marquardt. Returns the visited point with the lowest brake_err.
Correction correct(Params p, const Masses& m, const Stage& stage) {
    Correction best;
    Eval cur;
    if (!residual(p, m, stage, cur)) return best;
    best.p = p;
    best.e = cur;
    best.ok = true;
    const double T_ref = p[5];
    double lambda = 1e-6, J[NF][NP];
    bool need_jacobian = true;
    while (best.iterations < stage.max_iter && best.e.brake_err >= stage.tol) {
        if (need_jacobian) {
            for (int c = 0; c < 5; ++c) {
                Params plus = p, minus = p;
                plus[c] += FD_DELTA;
                minus[c] -= FD_DELTA;
                Eval ep, em;
                if (!residual(plus, m, stage, ep) || !residual(minus, m, stage, em)) return best;
                for (int r = 0; r < NF; ++r) J[r][c] = (ep.F[r] - em.F[r]) / (plus[c] - minus[c]);
            }
            for (int r = 0; r < NF; ++r) J[r][5] = cur.Ft[r];
            need_jacobian = false;
        }
        double A[NP][NP], g[NP], dp[NP];
        for (int i = 0; i < NP; ++i) {
            g[i] = 0.0;
            for (int r = 0; r < NF; ++r) g[i] -= J[r][i] * cur.F[r];
            for (int k = 0; k < NP; ++k) {
                A[i][k] = 0.0;
                for (int r = 0; r < NF; ++r) A[i][k] += J[r][i] * J[r][k];
            }
        }
        for (int i = 0; i < NP; ++i) A[i][i] += lambda * std::max(A[i][i], 1e-12);
        ++best.iterations;
        Params trial = p;
        Eval next;
        bool accepted = false;
        if (solve(A, g, dp)) {
            for (int i = 0; i < NP; ++i) trial[i] += dp[i];
            // T_half -> 0 zeroes the residual trivially and 2 T_half is another root:
            // a large change of T_half means the branch has been lost.
            accepted = std::fabs(trial[5] / T_ref - 1.0) < 0.3 && residual(trial, m, stage, next) &&
                       next.norm2 < cur.norm2;
        }
        if (accepted) {
            p = trial;
            cur = next;
            if (cur.brake_err < best.e.brake_err) {
                best.p = p;
                best.e = cur;
            }
            lambda = std::max(lambda * 0.1, 1e-14);
            need_jacobian = true;
        } else {
            lambda *= 10.0;
            if (lambda > 1e8) break;
        }
    }
    return best;
}

// ------------------------------------------------------- pseudo-arclength

constexpr int NX = NP + 1;  // p and s
using Point = std::array<double, NX>;

Params shape_of(const Point& x) {
    Params p;
    std::copy(x.begin(), x.begin() + NP, p.begin());
    return p;
}

double dot(const Point& a, const Point& b) {
    double d = 0.0;
    for (int i = 0; i < NX; ++i) d += a[i] * b[i];
    return d;
}

// Solutions near x form a curve in (p, s), regular also where s has a fold.
// `masses(s)` is the mass path.
template <class MassPath>
class ArcCorrector {
public:
    explicit ArcCorrector(MassPath masses) : masses_(masses) {}

    bool evaluate(const Point& x, Eval& e) const {
        const Masses m = masses_(x[NP]);
        for (double v : m)
            if (!(v > 0.0)) return false;
        return residual(shape_of(x), m, TRACK, e);
    }

    // Gauss-Newton on F(x) = 0 together with t . (x - pred) = 0. A failure is
    // handled by the caller with a shorter step, so no damping is used.
    bool correct(Point& x, const Point& t, Eval& e, int& iterations) const {
        const Point pred = x;
        if (!evaluate(x, e)) return false;
        for (iterations = 0; e.brake_err >= TRACK.tol; ++iterations) {
            if (iterations >= 8) return false;
            double A[NX][NX], g[NX], dx[NX], along = 0.0;
            if (!normal_matrix(x, e, t, A, g)) return false;
            for (int i = 0; i < NX; ++i) along += t[i] * (x[i] - pred[i]);
            for (int i = 0; i < NX; ++i) g[i] -= t[i] * along;
            if (!solve(A, g, dx)) return false;
            for (int i = 0; i < NX; ++i) x[i] += dx[i];
            // Same guard as in the fixed-s corrector: T_half -> 0 is a trivial root.
            if (!(std::fabs(x[5] / pred[5] - 1.0) < 0.3) || !evaluate(x, e)) return false;
        }
        return true;
    }

    // Unit tangent at a converged point, oriented along `t`.
    bool tangent(const Point& x, const Eval& e, Point& t) const {
        double A[NX][NX], unused[NX], b[NX], v[NX], norm = 0.0;
        if (!normal_matrix(x, e, t, A, unused)) return false;
        std::copy(t.begin(), t.end(), b);
        if (!solve(A, b, v)) return false;  // (J^T J + t t^T) v = t  =>  J v = 0
        for (double c : v) norm += c * c;
        for (int i = 0; i < NX; ++i) t[i] = v[i] / std::sqrt(norm);
        return true;
    }

private:
    // A = J^T J + t t^T, g = -J^T F.
    bool normal_matrix(const Point& x, const Eval& e, const Point& t, double (&A)[NX][NX],
                       double (&g)[NX]) const {
        double J[NF][NX];
        for (int c = 0; c < NX; ++c) {
            if (c == 5) {
                for (int r = 0; r < NF; ++r) J[r][c] = e.Ft[r];
                continue;
            }
            Point plus = x, minus = x;
            plus[c] += FD_DELTA;
            minus[c] -= FD_DELTA;
            Eval ep, em;
            if (!evaluate(plus, ep) || !evaluate(minus, em)) return false;
            for (int r = 0; r < NF; ++r) J[r][c] = (ep.F[r] - em.F[r]) / (plus[c] - minus[c]);
        }
        for (int i = 0; i < NX; ++i) {
            g[i] = 0.0;
            for (int r = 0; r < NF; ++r) g[i] -= J[r][i] * e.F[r];
            for (int k = 0; k < NX; ++k) {
                A[i][k] = t[i] * t[k];
                for (int r = 0; r < NF; ++r) A[i][k] += J[r][i] * J[r][k];
            }
        }
        return true;
    }

    MassPath masses_;
};

// -------------------------------------------------------------- JSON input

// Minimal JSON reader: keeps the numbers of every top-level value, flattened.
class JsonReader {
public:
    explicit JsonReader(std::string text) : s_(std::move(text)) {
        if (s_.compare(0, 3, "\xEF\xBB\xBF") == 0) i_ = 3;
        expect('{');
        if (peek() == '}') return;
        do {
            const std::string key = string();
            expect(':');
            std::vector<double> numbers;
            if (peek() == '"') {
                const std::string v = string();
                if (key == "name") name = v;
            } else {
                value(numbers);
            }
            entries_.emplace_back(key, std::move(numbers));
        } while (accept(','));
        expect('}');
    }

    // Empty if the key is absent.
    std::vector<double> numbers(const char* key) const {
        for (const auto& e : entries_)
            if (e.first == key) return e.second;
        return {};
    }

    std::string name;  // raw, still JSON-escaped

private:
    [[noreturn]] static void fail() { throw std::runtime_error("malformed JSON input"); }
    char peek() {
        while (i_ < s_.size() && std::strchr(" \t\r\n", s_[i_])) ++i_;
        if (i_ >= s_.size()) fail();
        return s_[i_];
    }
    bool accept(char c) {
        if (peek() != c) return false;
        ++i_;
        return true;
    }
    void expect(char c) {
        if (!accept(c)) fail();
    }
    std::string string() {
        expect('"');
        const size_t start = i_;
        while (i_ < s_.size() && s_[i_] != '"') i_ += s_[i_] == '\\' ? 2 : 1;
        if (i_ >= s_.size()) fail();
        return s_.substr(start, i_++ - start);
    }
    void value(std::vector<double>& out) {
        const char c = peek();
        if (c == '"') {
            string();
        } else if (c == '[' || c == '{') {
            const char close = c == '[' ? ']' : '}';
            ++i_;
            if (accept(close)) return;
            do {
                if (c == '{') {
                    string();
                    expect(':');
                }
                value(out);
            } while (accept(','));
            expect(close);
        } else if (std::isalpha(static_cast<unsigned char>(c))) {  // true, false, null
            while (i_ < s_.size() && std::isalpha(static_cast<unsigned char>(s_[i_]))) ++i_;
        } else {
            char* end = nullptr;
            out.push_back(std::strtod(&s_[i_], &end));
            if (end == &s_[i_]) fail();
            i_ = end - s_.data();
        }
    }

    std::string s_;
    size_t i_ = 0;
    std::vector<std::pair<std::string, std::vector<double>>> entries_;
};

// ------------------------------------------------------------------ driver

// True if the corrector moved further than half the secant step. Past a fold the corrector
// can converge to an unrelated branch; on a resolved branch corrections are much smaller.
bool jumped(const Params& from, const Params& pred, const Params& to) {
    double step = 0.0, correction = 0.0;
    for (int i = 0; i < NP; ++i) {
        step += (pred[i] - from[i]) * (pred[i] - from[i]);
        correction += (to[i] - pred[i]) * (to[i] - pred[i]);
    }
    return correction > 0.25 * step;
}

struct Config {
    std::string input, out, csv;
    Masses target{};
    double ds = 0.05, max_ds = 0.10, min_ds = 1e-4;
    std::array<int, 4> order{0, 1, 2, 3};  // body i of the run is body order[i] of the seed
    int max_steps = 400;             // --arclength only
    bool has_target = false, selftest = false, arclength = false;
};

double t_star(const Params& p, double E) { return 2.0 * p[5] * std::pow(std::fabs(E), 1.5); }

void open_parent(const std::string& path) {
    const auto dir = std::filesystem::path(path).parent_path();
    if (!dir.empty()) std::filesystem::create_directories(dir);
}

void write_json(const std::string& path, const Correction& c, const Masses& m, const Config& cfg,
                const std::string& seed, int steps, double s) {
    open_parent(path);
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    const State y = initial_state(c.p, m);
    const auto& t = cfg.target;
    std::fprintf(f, "{\n  \"name\": \"%s\",\n  \"G\": 1.0,\n",
                 std::filesystem::path(path).stem().string().c_str());
    std::fprintf(f, "  \"masses\": [%.17g, %.17g, %.17g, %.17g],\n", m[0], m[1], m[2], m[3]);
    std::fprintf(f, "  \"T\": %.17g,\n  \"positions\": [", 2.0 * c.p[5]);
    for (int i = 0; i < 4; ++i)
        std::fprintf(f, "%s[%.17g, %.17g, %.17g]", i ? ", " : "", y[3 * i], y[3 * i + 1], y[3 * i + 2]);
    std::fprintf(f, "],\n  \"velocities\": [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]],\n");
    std::fprintf(f, "  \"T_star\": %.17g,\n  \"energy\": %.17g,\n", t_star(c.p, c.e.E), c.e.E);
    std::fprintf(f,
                 "  \"metadata\": {\"source\": \"continue_4body\", \"seed_orbit\": \"%s\", "
                 "\"seed_order\": [%d, %d, %d, %d], \"target_masses\": [%.17g, %.17g, %.17g, %.17g], \"s\": %.17g, \"steps\": %d, "
                 "\"d_min_norm\": %.17g, \"brake_err\": %.17g}\n}\n",
                 seed.c_str(), cfg.order[0] + 1, cfg.order[1] + 1, cfg.order[2] + 1,
                 cfg.order[3] + 1, t[0], t[1], t[2], t[3], s, steps, c.e.d_min_norm, c.e.brake_err);
    if (std::fclose(f) != 0) throw std::runtime_error("cannot write " + path);
}

int run(const Config& cfg) {
    const auto t0 = std::chrono::steady_clock::now();
    std::ifstream in(cfg.input, std::ios::binary);
    if (!in) throw std::runtime_error("cannot read " + cfg.input);
    const JsonReader json(std::string(std::istreambuf_iterator<char>(in), {}));
    const auto jm = json.numbers("masses"), jT = json.numbers("T"), jr = json.numbers("positions");
    if (jm.size() != 4 || jT.size() != 1 || jr.size() != 12)
        throw std::runtime_error("input needs masses[4], T and positions[4][3]");
    for (double v : json.numbers("velocities"))
        if (v != 0.0) throw std::runtime_error("input is not a brake orbit: velocities must be zero");
    Masses m_start;
    std::array<double, 12> r;
    for (int i = 0; i < 4; ++i) {
        m_start[i] = jm[cfg.order[i]];
        for (int k = 0; k < 3; ++k) r[3 * i + k] = jr[3 * cfg.order[i] + k];
    }
    for (double v : m_start)
        if (!(v > 0.0)) throw std::runtime_error("masses must be positive");
    const std::string seed =
        json.name.empty() ? std::filesystem::path(cfg.input).stem().string() : json.name;

    FILE* csv = nullptr;
    if (!cfg.csv.empty()) {
        open_parent(cfg.csv);
        csv = std::fopen(cfg.csv.c_str(), "w");
        if (!csv) throw std::runtime_error("cannot write " + cfg.csv);
        std::fprintf(csv, "s,ds,iterations,m1,m2,m3,m4,ax,ay,wx,wy,wz,T_half,T_star,energy,"
                          "d_min_norm,brake_err\n");
    }
    auto masses_at = [&](double s) {
        if (s == 1.0) return cfg.target;
        Masses m;
        for (int i = 0; i < 4; ++i) m[i] = (1.0 - s) * m_start[i] + s * cfg.target[i];
        return m;
    };
    auto record = [&](double s, double ds, const Correction& c) {
        std::printf("STEP s=%.6f ds=%.6f it=%d T*=%.8f d_min=%.5f brake_err=%.2e\n", s, ds,
                    c.iterations, t_star(c.p, c.e.E), c.e.d_min_norm, c.e.brake_err);
        if (!csv) return;
        const Masses m = masses_at(s);
        std::fprintf(csv, "%.17g,%.17g,%d", s, ds, c.iterations);
        for (double v : m) std::fprintf(csv, ",%.17g", v);
        for (double v : c.p) std::fprintf(csv, ",%.17g", v);
        std::fprintf(csv, ",%.17g,%.17g,%.17g,%.17g\n", t_star(c.p, c.e.E), c.e.E, c.e.d_min_norm,
                     c.e.brake_err);
    };

    Correction cur = correct(align(r, m_start, 0.5 * jT[0]), m_start, TRACK);
    if (!cur.ok || !(cur.e.brake_err < TRACK.tol)) {
        if (csv) std::fclose(csv);
        throw std::runtime_error("the seed orbit does not converge at s = 0");
    }
    record(0.0, 0.0, cur);

    double s = 0.0, ds = cfg.ds, ds_prev = 0.0;
    Params p_prev{};
    int steps = 0, rejected = 0;
    while (!cfg.arclength && s < 1.0 && ds >= cfg.min_ds) {
        const double s_next = s + ds > 1.0 - 1e-9 ? 1.0 : s + ds;
        const double h = s_next - s;
        Params pred = cur.p;
        if (ds_prev > 0.0)
            for (int i = 0; i < NP; ++i) pred[i] += h / ds_prev * (cur.p[i] - p_prev[i]);
        const Correction next = correct(pred, masses_at(s_next), TRACK);
        if (!next.ok || !(next.e.brake_err < TRACK.tol) ||
            (ds_prev > 0.0 && jumped(cur.p, pred, next.p))) {
            ++rejected;
            ds = 0.5 * h;
            continue;
        }
        p_prev = cur.p;
        cur = next;
        ds_prev = h;
        s = s_next;
        ++steps;
        record(s, h, cur);
        if (cur.iterations <= 5) ds = std::min(ds * 1.5, cfg.max_ds);
    }
    if (cfg.arclength) {
        const ArcCorrector<decltype(masses_at)> arc(masses_at);
        // Corrected point where the segment a -> b meets s = level, if it is on this branch.
        auto crossing = [&](const Point& a, const Point& b, double level, Correction& c) {
            const double w = (level - a[NP]) / (b[NP] - a[NP]);
            Params p;
            double len = 0.0, off = 0.0;
            for (int i = 0; i < NP; ++i) {
                p[i] = a[i] + w * (b[i] - a[i]);
                len += (b[i] - a[i]) * (b[i] - a[i]);
            }
            c = correct(p, masses_at(level), TRACK);
            for (int i = 0; i < NP; ++i) off += (c.p[i] - p[i]) * (c.p[i] - p[i]);
            return c.ok && c.e.brake_err < TRACK.tol && off <= 0.25 * len;
        };
        const Params p_seed = cur.p;
        Point x{}, t{};
        std::copy(cur.p.begin(), cur.p.end(), x.begin());
        t[NP] = 1.0;  // start towards the target
        if (!arc.tangent(x, cur.e, t)) throw std::runtime_error("no tangent at s = 0");
        const char* reason = "max-steps";
        int returns = 0;
        while (steps < cfg.max_steps) {
            if (ds < cfg.min_ds) {
                reason = "min-ds";
                break;
            }
            Point next = x, t_next = t;
            for (int i = 0; i < NX; ++i) next[i] += ds * t[i];
            const Point pred = next;
            Correction c;
            bool ok = arc.correct(next, t, c.e, c.iterations) && arc.tangent(next, c.e, t_next);
            // A large correction or a sharp turn means the step is too long for this branch.
            double off = 0.0;
            for (int i = 0; i < NX; ++i) off += (next[i] - pred[i]) * (next[i] - pred[i]);
            ok = ok && off <= 0.25 * ds * ds && dot(t, t_next) > 0.8;

            const bool hits_target = ok && next[NP] >= 1.0;
            const bool returns_to_start = ok && steps > 0 && (x[NP] > 0.0) != (next[NP] > 0.0);
            Correction at;
            if (hits_target) ok = crossing(x, next, 1.0, at);
            if (returns_to_start) ok = crossing(x, next, 0.0, at);
            if (!ok) {
                ++rejected;
                ds *= 0.5;
                continue;
            }
            ++steps;
            if (hits_target) {
                cur = at;
                s = 1.0;
                record(s, ds, cur);
                reason = "target";
                break;
            }
            if (returns_to_start) {  // another orbit with the seed masses
                double diff = 0.0;
                for (int i = 0; i < NP; ++i) diff = std::max(diff, std::fabs(at.p[i] - p_seed[i]));
                std::printf("RETURN s=0 T*=%.10f d_min=%.5f distance_to_seed=%.3e\n",
                            t_star(at.p, at.e.E), at.e.d_min_norm, diff);
                if (diff < 1e-7) {
                    reason = "closed-loop";
                    break;
                }
                const Correction pol = correct(at.p, m_start, POLISH);
                if (pol.ok && pol.e.brake_err < POLISH_ACCEPT) {
                    const std::filesystem::path q(cfg.out);
                    const std::string name =
                        q.stem().string() + "_s0_" + std::to_string(++returns) + ".json";
                    write_json((q.parent_path() / name).string(), pol, m_start, cfg, seed, steps, 0.0);
                }
            }
            if (t[NP] * t_next[NP] < 0.0)
                std::printf("FOLD between s=%.8f and s=%.8f T*=%.6f\n", x[NP], next[NP],
                            t_star(shape_of(next), c.e.E));
            x = next;
            t = t_next;
            c.p = shape_of(x);
            c.ok = true;
            cur = c;
            s = x[NP];
            record(s, ds, cur);
            if (s < -1.0) {
                reason = "s-range";
                break;
            }
            if (cur.iterations <= 3) ds = std::min(ds * 1.5, cfg.max_ds);
        }
        std::printf("END %s\n", reason);
    }
    if (csv) std::fclose(csv);

    const Masses m = masses_at(s);
    const Correction fin = correct(cur.p, m, POLISH);
    const bool polished = fin.ok && fin.e.brake_err < POLISH_ACCEPT;
    const bool reached = s == 1.0;
    std::string path = cfg.out;
    if (!reached) {  // never leave an orbit with other masses under the requested name
        const std::filesystem::path q(cfg.out);
        path = (q.parent_path() / (q.stem().string() + "_partial.json")).string();
    }
    if (polished) write_json(path, fin, m, cfg, seed, steps, s);
    const double wall =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("RESULT %s s=%.6f steps=%d rejected=%d polish_brake_err=%.3e d_min=%.5f "
                "T*=%.10f wall=%.3f\n",
                !reached ? "STALLED" : polished ? "OK" : "POLISH_FAILED", s, steps, rejected,
                fin.ok ? fin.e.brake_err : NAN, fin.ok ? fin.e.d_min_norm : NAN,
                fin.ok ? t_star(fin.p, fin.e.E) : NAN, wall);
    if (polished) std::printf("ORBIT %s\n", path.c_str());
    return reached && polished ? 0 : 1;
}

// ---------------------------------------------------------------- selftest

// Prints the initial state and the state at t = 1.5 for tests/test_continue_4body.py.
int selftest() {
    const Masses m{1.0, 0.9, 0.8, 0.7};
    State y{1.0, 0.1, 0.6,  -1.1, -0.2, 0.5,  0.3, 0.9, -0.7,  -0.4, -0.8, -0.6,
            0.1, 0.2, -0.1, 0.05, -0.3, 0.1,  -0.2, 0.1, 0.15, 0.1,  0.05, -0.2};
    auto print = [](const char* tag, const auto& a) {
        std::printf("%s", tag);
        for (double v : a) std::printf(" %.17g", v);
        std::printf("\n");
    };
    print("MASSES", m);
    print("INITIAL", y);
    const double E0 = energy(y, m);
    double d_min;
    if (!integrate(y, m, 1.5, 1e-14, 1e-16, 0.0, d_min)) return 1;
    print("STATE", y);
    std::printf("DRIFT %.17g\n", std::fabs((energy(y, m) - E0) / E0));
    return 0;
}

// --------------------------------------------------------------------- CLI

bool number(const char*& s, double& x) {
    char* end = nullptr;
    x = std::strtod(s, &end);
    if (end == s || !std::isfinite(x)) return false;
    s = end;
    return true;
}

bool parse(int argc, char** argv, Config& cfg) {
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--selftest") {
            cfg.selftest = true;
            continue;
        }
        if (a == "--arclength") {
            cfg.arclength = true;
            continue;
        }
        if (i + 1 >= argc) return false;
        const char* v = argv[++i];
        if (a == "--input") cfg.input = v;
        else if (a == "--out") cfg.out = v;
        else if (a == "--branch-csv") cfg.csv = v;
        else if (a == "--target-masses") {
            for (int k = 0; k < 4; ++k) {
                if (k && *v++ != ',') return false;
                if (!number(v, cfg.target[k]) || !(cfg.target[k] > 0.0)) return false;
            }
            if (*v) return false;
            cfg.has_target = true;
        } else if (a == "--seed-order") {
            int seen = 0;
            for (int k = 0; k < 4; ++k) {
                if (k && *v++ != ',') return false;
                if (*v < '1' || *v > '4') return false;
                cfg.order[k] = *v++ - '1';
                seen |= 1 << cfg.order[k];
            }
            if (*v || seen != 15) return false;
        } else if (a == "--max-steps") {
            double n;
            if (!number(v, n) || *v || !(n >= 1.0 && n <= 1e6)) return false;
            cfg.max_steps = static_cast<int>(n);
        } else {
            double* x = a == "--ds" ? &cfg.ds : a == "--max-ds" ? &cfg.max_ds
                      : a == "--min-ds" ? &cfg.min_ds : nullptr;
            if (!x || !number(v, *x) || *v || !(*x > 0.0)) return false;
        }
    }
    cfg.ds = std::min(cfg.ds, cfg.max_ds);
    return cfg.selftest || (!cfg.input.empty() && !cfg.out.empty() && cfg.has_target);
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    if (!parse(argc, argv, cfg)) {
        std::fprintf(stderr,
                     "usage: continue_4body --input SEED.json --target-masses m1,m2,m3,m4 "
                     "--out OUT.json [--branch-csv BRANCH.csv] [--ds 0.05] [--max-ds 0.10] "
                     "[--min-ds 1e-4] [--seed-order 1,2,3,4] "
                     "[--arclength [--max-steps 400]] | --selftest\n"
                     "--arclength: follow the branch through folds in s; ds is then arc length in "
                     "(shape, T_half, s).\n"
                     "--seed-order: relabel the seed bodies first. The same orbit then follows "
                     "another mass path,\n              which can avoid a fold.\n"
                     "exit: 0 = target reached, 1 = stalled or not polished, 2 = bad input\n");
        return 2;
    }
    try {
        return cfg.selftest ? selftest() : run(cfg);
    } catch (const std::exception& exc) {
        std::fprintf(stderr, "ERROR: %s\n", exc.what());
        return 2;
    }
}
