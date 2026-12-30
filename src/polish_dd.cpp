// High-precision polish of a spatial 4-body brake orbit (G = 1).
//
// Double-double arithmetic (~31 digits), Taylor series integrator of order 26 and the
// symmetry-free 12x6 Levenberg-Marquardt corrector of continue_4body.cpp:
//   r1 - r2 = (2, 0, 0),  r3 - r4 = (2 ax, 2 ay, 0),  com(1,2) - com(3,4) = w,  sum m_i r_i = 0,
//   unknowns (ax, ay, wx, wy, wz, T_half), residual = mass-weighted velocities at T_half.
// long double is avoided on purpose: with MSVC it is a 64-bit double.
//
// Nothing here is authoritative: results are judged by verifier/verify_hp.py, which shares
// neither the arithmetic nor the integration method with this file.

#include "dd_taylor.h"

// The error-free transformations below are destroyed by reassociation or contraction.
#pragma float_control(precise, on, push)
#pragma fp_contract(off)

namespace {

constexpr int NP = 6;  // ax, ay, wx, wy, wz, T_half
constexpr int NF = 12;
using Params = std::array<dd, NP>;
constexpr double FD_DELTA = 1e-14;
constexpr double AY_MIN = 1e-4;
constexpr double TARGET = 1e-26;      // accepted brake_err
constexpr int MAX_ITER = 30;

// ------------------------------------------------------------- shape space

State initial_state(const Params& p, const Masses& m) {
    const dd M12 = m[0] + m[1], M34 = m[2] + m[3], M = M12 + M34;
    const dd e12[3] = {2.0, 0.0, 0.0}, e34[3] = {p[0] * 2.0, p[1] * 2.0, 0.0};
    State y{};
    for (int k = 0; k < 3; ++k) {
        const dd R12 = M34 / M * p[2 + k], R34 = -(M12 / M * p[2 + k]);
        y.r[k] = R12 + m[1] / M12 * e12[k];
        y.r[3 + k] = R12 - m[0] / M12 * e12[k];
        y.r[6 + k] = R34 + m[3] / M34 * e34[k];
        y.r[9 + k] = R34 - m[2] / M34 * e34[k];
    }
    return y;
}

// Centre, scale and rotate positions into the canonical frame and extract p.
Params align(const Vec12& r, const Masses& m, const dd& T_half) {
    dd e1[3], e2[3], e3[3], d34[3], w[3], n1, n2, proj;
    for (int k = 0; k < 3; ++k) {
        e1[k] = r[k] - r[3 + k];
        d34[k] = r[6 + k] - r[9 + k];
        w[k] = (m[0] * r[k] + m[1] * r[3 + k]) / (m[0] + m[1]) -
               (m[2] * r[6 + k] + m[3] * r[9 + k]) / (m[2] + m[3]);
        n1 += e1[k] * e1[k];
    }
    n1 = sqrt(n1);
    if (!(n1.hi > 0.0)) throw std::runtime_error("bodies 1 and 2 coincide");
    for (int k = 0; k < 3; ++k) {
        e1[k] = e1[k] / n1;
        proj += d34[k] * e1[k];
    }
    for (int k = 0; k < 3; ++k) {
        e2[k] = d34[k] - proj * e1[k];
        n2 += e2[k] * e2[k];
    }
    n2 = sqrt(n2);
    if (!(n2.hi / n1.hi > AY_MIN)) throw std::runtime_error("r1-r2 and r3-r4 are parallel: frame undefined");
    for (int k = 0; k < 3; ++k) e2[k] = e2[k] / n2;
    for (int k = 0; k < 3; ++k)
        e3[k] = e1[(k + 1) % 3] * e2[(k + 2) % 3] - e1[(k + 2) % 3] * e2[(k + 1) % 3];

    const dd scale = dd(2.0) / n1;
    auto dot = [](const dd (&a)[3], const dd (&b)[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    return {scale * proj * 0.5,   scale * n2 * 0.5,     scale * dot(e1, w),
            scale * dot(e2, w),   scale * dot(e3, w),   T_half * scale * sqrt(scale)};
}

// --------------------------------------------------------------- corrector

struct Eval {
    std::array<dd, NF> F, Ft;  // mass-weighted velocities and accelerations at T_half
    dd norm2, E;
    double brake_err = 0.0, d_min_norm = 0.0;
    int steps = 0;
};

bool residual(const Params& p, const Masses& m, Eval& out) {
    for (const dd& x : p)
        if (!finite(x)) return false;
    if (!(p[5].hi > 0.0) || std::fabs(p[1].hi) < AY_MIN) return false;
    State y = initial_state(p, m);
    out.E = energy(y, m);
    if (!(out.E.hi < 0.0) || !finite(out.E)) return false;
    const double R = r_char(m, out.E.hi);
    double d_min;
    if (!integrate(y, m, p[5], D_MIN * R, d_min, out.steps)) return false;
    out.d_min_norm = d_min / R;

    const Vec12 a = acceleration(y.r, m);
    double v2max = 0.0;
    out.norm2 = 0.0;
    for (int i = 0; i < 4; ++i) {
        const dd w = sqrt(m[i]);
        dd v2;
        for (int k = 3 * i; k < 3 * i + 3; ++k) {
            out.F[k] = w * y.v[k];
            out.Ft[k] = w * a[k];
            v2 += y.v[k] * y.v[k];
            out.norm2 += out.F[k] * out.F[k];
        }
        v2max = std::max(v2max, v2.hi);
    }
    out.brake_err = std::sqrt(v2max) / v_char(m, out.E.hi);
    return finite(out.norm2);
}

bool solve(dd (&A)[NP][NP], dd (&b)[NP], dd (&x)[NP]) {
    for (int c = 0; c < NP; ++c) {
        int piv = c;
        for (int r = c + 1; r < NP; ++r)
            if (abs(A[piv][c]) < abs(A[r][c])) piv = r;
        if (!(std::fabs(A[piv][c].hi) > 0.0)) return false;
        if (piv != c) {
            std::swap(A[c], A[piv]);
            std::swap(b[c], b[piv]);
        }
        for (int r = c + 1; r < NP; ++r) {
            const dd f = A[r][c] / A[c][c];
            for (int k = c; k < NP; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int r = NP - 1; r >= 0; --r) {
        dd s = b[r];
        for (int k = r + 1; k < NP; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
        if (!finite(x[r])) return false;
    }
    return true;
}

// Levenberg-Marquardt from p. Returns false if the start point cannot be evaluated.
// The iteration goes on below TARGET until round-off stops the progress.
bool correct(Params& p, const Masses& m, Eval& cur, int& iterations) {
    iterations = 0;
    if (!residual(p, m, cur)) return false;
    const dd T_ref = p[5];
    // The input is already converged to double precision: hardly any damping is needed, and
    // the damping must vanish faster than the residual to keep the convergence quadratic.
    double lambda = 1e-14;
    dd J[NF][NP];
    bool need_jacobian = true;
    while (iterations < MAX_ITER && cur.brake_err > 0.0) {
        if (need_jacobian) {
            for (int c = 0; c < 5; ++c) {
                Params plus = p, minus = p;
                plus[c] += FD_DELTA;
                minus[c] -= FD_DELTA;
                Eval ep, em;
                if (!residual(plus, m, ep) || !residual(minus, m, em)) return true;
                for (int r = 0; r < NF; ++r) J[r][c] = (ep.F[r] - em.F[r]) / (plus[c] - minus[c]);
            }
            for (int r = 0; r < NF; ++r) J[r][5] = cur.Ft[r];
            need_jacobian = false;
        }
        dd A[NP][NP], g[NP], dp[NP];
        for (int i = 0; i < NP; ++i) {
            for (int r = 0; r < NF; ++r) g[i] -= J[r][i] * cur.F[r];
            for (int k = 0; k < NP; ++k)
                for (int r = 0; r < NF; ++r) A[i][k] += J[r][i] * J[r][k];
        }
        for (int i = 0; i < NP; ++i) A[i][i] += A[i][i] * lambda;
        ++iterations;
        Params trial = p;
        Eval next;
        bool accepted = false;
        if (solve(A, g, dp)) {
            for (int i = 0; i < NP; ++i) trial[i] += dp[i];
            // T_half -> 0 zeroes the residual trivially and 2 T_half is another root.
            accepted = std::fabs((trial[5] / T_ref).hi - 1.0) < 0.01 && residual(trial, m, next) &&
                       next.norm2 < cur.norm2;
        }
        if (!accepted) {
            if (cur.brake_err < TARGET) break;
            lambda = std::max(lambda, 1e-14) * 100.0;
            if (lambda > 1e8) break;
            continue;
        }
        const double gain = cur.brake_err / next.brake_err;
        p = trial;
        cur = next;
        std::printf("ITER %d brake_err=%.3e lambda=%.0e\n", iterations, cur.brake_err, lambda);
        if (cur.brake_err < TARGET && gain < 10.0) break;
        lambda = lambda > 1e-28 ? lambda * 1e-6 : 0.0;
        need_jacobian = true;
    }
    return true;
}

// ------------------------------------------------------------------ driver

double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

void write_json(const std::string& path, const Input& in, const Params& p, const Eval& e,
                double seed_err, double moved, int iterations) {
    const auto dir = std::filesystem::path(path).parent_path();
    if (!dir.empty()) std::filesystem::create_directories(dir);
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    const State y = initial_state(p, in.m);
    const dd T = p[5] * 2.0;
    auto num = [&](const dd& x) { std::fprintf(f, "%.17g", x.hi + 0.0); };  // no "-0"
    auto hp = [&](const dd& x) { std::fprintf(f, "\"%s\"", to_string(x).c_str()); };
    auto list = [&](const auto& a, auto print, int n) {
        std::fprintf(f, "[");
        for (int i = 0; i < n; ++i) {
            if (i) std::fprintf(f, ", ");
            print(a[i]);
        }
        std::fprintf(f, "]");
    };
    auto positions = [&](auto print) {
        std::fprintf(f, "[");
        for (int i = 0; i < 4; ++i) {
            if (i) std::fprintf(f, ", ");
            list(&y.r[3 * i], print, 3);
        }
        std::fprintf(f, "]");
    };
    std::fprintf(f, "{\n  \"name\": \"%s\",\n  \"G\": 1.0,\n  \"masses\": ",
                 std::filesystem::path(path).stem().string().c_str());
    list(in.m, num, 4);
    std::fprintf(f, ",\n  \"T\": ");
    num(T);
    std::fprintf(f, ",\n  \"positions\": ");
    positions(num);
    std::fprintf(f, ",\n  \"velocities\": [[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]],\n  \"masses_hp\": ");
    list(in.m, hp, 4);
    std::fprintf(f, ",\n  \"T_hp\": ");
    hp(T);
    std::fprintf(f, ",\n  \"positions_hp\": ");
    positions(hp);
    std::fprintf(f, ",\n  \"hp_precision_digits\": %d,\n  \"hp_brake_err\": %.17g,\n", DIGITS, e.brake_err);
    const double E = e.E.hi;
    std::fprintf(f, "  \"T_star\": %.17g,\n  \"energy\": %.17g,\n", T.hi * std::pow(std::fabs(E), 1.5), E);
    std::fprintf(f,
                 "  \"metadata\": {\"source\": \"polish_dd\", \"seed_orbit\": \"%s\", \"iterations\": %d, "
                 "\"taylor_steps\": %d, \"d_min_norm\": %.17g, \"seed_brake_err\": %.17g, "
                 "\"max_shift\": %.17g}\n}\n",
                 in.name.c_str(), iterations, e.steps, e.d_min_norm, seed_err, moved);
    if (std::fclose(f) != 0) throw std::runtime_error("cannot write " + path);
}

int run(const std::string& input, const std::string& out) {
    const auto t0 = std::chrono::steady_clock::now();
    const Input in = read_input(input);
    const Params start = align(in.r, in.m, in.T * 0.5);
    Eval e;
    if (!residual(start, in.m, e)) throw std::runtime_error("the input orbit cannot be integrated");
    const double seed_err = e.brake_err;
    std::printf("SEED brake_err=%.3e d_min=%.5f steps=%d\n", seed_err, e.d_min_norm, e.steps);
    Params p = start;
    int iterations;
    correct(p, in.m, e, iterations);
    double moved = 0.0;
    for (int i = 0; i < NP; ++i) moved = std::max(moved, std::fabs((p[i] - start[i]).hi));
    const bool ok = e.brake_err < TARGET && e.d_min_norm > D_MIN;
    if (ok) write_json(out, in, p, e, seed_err, moved, iterations);
    std::printf("RESULT %s brake_err_dd=%.3e d_min=%.5f T*=%.12f iterations=%d taylor_steps=%d "
                "max_shift=%.3e wall=%.3f\n",
                ok ? "OK" : "FAILED", e.brake_err, e.d_min_norm,
                2.0 * p[5].hi * std::pow(std::fabs(e.E.hi), 1.5), iterations, e.steps, moved,
                seconds_since(t0));
    if (ok) std::printf("ORBIT %s\n", out.c_str());
    return ok ? 0 : 1;
}

// ---------------------------------------------------------------- selftest

// Prints dd results for tests/test_hp_pipeline.py, which compares them with mpmath.
int selftest() {
    Masses m;
    State y;
    const char* masses[4] = {"1", "0.9", "0.8", "0.7"};
    const char* r[12] = {"1.0", "0.1", "0.6", "-1.1", "-0.2", "0.5", "0.3", "0.9", "-0.7", "-0.4", "-0.8", "-0.6"};
    const char* v[12] = {"0.1", "0.2", "-0.1", "0.05", "-0.3", "0.1", "-0.2", "0.1", "0.15", "0.1", "0.05", "-0.2"};
    for (int i = 0; i < 4; ++i) m[i] = to_dd(masses[i]);
    for (int i = 0; i < 12; ++i) {
        y.r[i] = to_dd(r[i]);
        y.v[i] = to_dd(v[i]);
    }
    auto print = [](const char* tag, const auto& a) {
        std::printf("%s", tag);
        for (const dd& x : a) std::printf(" %s", to_string(x).c_str());
        std::printf("\n");
    };
    // sqrt(2), 1/3, (1/3) * 3 - 1, sqrt(2)^2 - 2
    const dd root = sqrt(dd(2.0)), third = dd(1.0) / dd(3.0);
    print("ARITHMETIC", std::array<dd, 4>{root, third, third * dd(3.0) - dd(1.0), root * root - dd(2.0)});
    print("MASSES", m);
    print("POSITIONS", y.r);
    print("VELOCITIES", y.v);
    const dd E0 = energy(y, m);
    const auto t0 = std::chrono::steady_clock::now();
    double d_min;
    int steps;
    if (!integrate(y, m, dd(1.0), 0.0, d_min, steps)) return 1;
    const double wall = seconds_since(t0);
    print("POSITIONS_T", y.r);
    print("VELOCITIES_T", y.v);
    const dd E = energy(y, m);
    print("ENERGY", std::array<dd, 2>{E0, E});
    std::printf("DRIFT %.17g\nSTEPS %d\nWALL %.6f\n", std::fabs(((E - E0) / E0).hi), steps, wall);
    return 0;
}

}  // namespace

#pragma float_control(pop)

int main(int argc, char** argv) {
    std::string input, out;
    bool self = false, bad = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--selftest") self = true;
        else if (a == "--input" && i + 1 < argc) input = argv[++i];
        else if (a == "--out" && i + 1 < argc) out = argv[++i];
        else bad = true;
    }
    if (bad || (!self && (input.empty() || out.empty()))) {
        std::fprintf(stderr, "usage: polish_dd --input IN.json --out OUT.json | --selftest\n"
                             "exit: 0 = brake_err < 1e-26, OUT.json written; 1 = not reached, nothing written; "
                             "2 = bad input\n");
        return 2;
    }
    try {
        return self ? selftest() : run(input, out);
    } catch (const std::exception& exc) {
        std::fprintf(stderr, "ERROR: %s\n", exc.what());
        return 2;
    }
}
