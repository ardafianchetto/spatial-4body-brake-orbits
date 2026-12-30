// Pseudo-arclength driver in the mass ratio mu, masses (1, 1, mu, mu), on top of the UNCHANGED double-double
// core of src/polish_dd.cpp (residual, frame, linear solver, JSON output, D_MIN = 1e-4).
// Needed because continue_4body.exe (64 bit) stalls on orbits with d_min_norm near 1e-4.
// No symmetry is assumed. The points are scan points; the judge is verifier/verify_hp.py.
#define main polish_main
#include "../../../src/polish_dd.cpp"
#undef main

namespace {
constexpr int NX = 7;  // ax, ay, wx, wy, wz, T_half, mu
using Point = std::array<dd, NX>;
using Vec = std::array<double, NX>;
constexpr Vec WEIGHT{1, 1, 1, 1, 1, 0.125, 1};
constexpr double TOL = 1e-23;

Masses masses_of(const dd& mu) { return {dd(1.0), dd(1.0), mu, mu}; }
Params shape_of(const Point& x) { return {x[0], x[1], x[2], x[3], x[4], x[5]}; }
bool eval(const Point& x, Eval& e) { return x[6].hi > 0.0 && residual(shape_of(x), masses_of(x[6]), e); }

struct Jacobian { dd a[NF][NX]; };

bool jacobian(const Point& x, const Eval& e, Jacobian& J) {
    for (int c = 0; c < NX; ++c) {
        if (c == 5) {
            for (int r = 0; r < NF; ++r) J.a[r][5] = e.Ft[r];
            continue;
        }
        Point plus = x, minus = x;
        plus[c] += FD_DELTA;
        minus[c] -= FD_DELTA;
        Eval ep, em;
        if (!eval(plus, ep) || !eval(minus, em)) return false;
        for (int r = 0; r < NF; ++r) J.a[r][c] = (ep.F[r] - em.F[r]) / (plus[c] - minus[c]);
    }
    return true;
}

template <int M>
bool least_squares(const Jacobian& J, const std::array<dd, NF>& rhs, const Vec* t, std::array<dd, M>& x) {
    // min |J x - rhs| for the first M unknowns; with t also (W^2 t) . x = 0
    dd A[M][M + 1];
    for (int i = 0; i < M; ++i) {
        for (int r = 0; r < NF; ++r) {
            for (int k = 0; k < M; ++k) A[i][k] += J.a[r][i] * J.a[r][k];
            A[i][M] += J.a[r][i] * rhs[r];
        }
    }
    if (t)
        for (int i = 0; i < M; ++i)
            for (int k = 0; k < M; ++k) A[i][k] += dd((*t)[i] * WEIGHT[i] * WEIGHT[i]) * dd((*t)[k] * WEIGHT[k] * WEIGHT[k]);
    for (int c = 0; c < M; ++c) {
        int piv = c;
        for (int r = c + 1; r < M; ++r)
            if (abs(A[piv][c]) < abs(A[r][c])) piv = r;
        if (!(std::fabs(A[piv][c].hi) > 0.0)) return false;
        std::swap(A[c], A[piv]);
        for (int r = c + 1; r < M; ++r) {
            const dd f = A[r][c] / A[c][c];
            for (int k = c; k <= M; ++k) A[r][k] -= f * A[c][k];
        }
    }
    for (int r = M - 1; r >= 0; --r) {
        dd s = A[r][M];
        for (int k = r + 1; k < M; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
        if (!finite(x[r])) return false;
    }
    return true;
}

double dot(const Vec& a, const Vec& b) {
    double s = 0.0;
    for (int i = 0; i < NX; ++i) s += a[i] * b[i] * WEIGHT[i] * WEIGHT[i];
    return s;
}

// Null vector of J: inverse iteration on J^T J + ref ref^T works at folds as well.
bool tangent(const Jacobian& J, const Vec& ref, Vec& t) {
    // solve J t = 0, ref . t = 1 in the least-squares sense
    dd A[NX][NX + 1];
    for (int i = 0; i < NX; ++i) {
        for (int k = 0; k < NX; ++k) {
            for (int r = 0; r < NF; ++r) A[i][k] += J.a[r][i] * J.a[r][k];
            A[i][k] += dd(ref[i]) * dd(ref[k]);
        }
        A[i][NX] = ref[i];
    }
    for (int c = 0; c < NX; ++c) {
        int piv = c;
        for (int r = c + 1; r < NX; ++r)
            if (abs(A[piv][c]) < abs(A[r][c])) piv = r;
        if (!(std::fabs(A[piv][c].hi) > 0.0)) return false;
        std::swap(A[c], A[piv]);
        for (int r = c + 1; r < NX; ++r) {
            const dd f = A[r][c] / A[c][c];
            for (int k = c; k <= NX; ++k) A[r][k] -= f * A[c][k];
        }
    }
    Vec v{};
    for (int r = NX - 1; r >= 0; --r) {
        dd s = A[r][NX];
        for (int k = r + 1; k < NX; ++k) s -= A[r][k] * v[k];
        v[r] = (s / A[r][r]).hi;
    }
    const double n = std::sqrt(dot(v, v)), sign = dot(v, ref) < 0.0 ? -1.0 : 1.0;
    if (!(n > 0.0) || !std::isfinite(n)) return false;
    for (int i = 0; i < NX; ++i) t[i] = sign * v[i] / n;
    return true;
}

// Chord iteration with the Jacobian J, renewed when it converges slowly. t == nullptr: mu is fixed.
bool correct_point(Point& x, Eval& e, Jacobian J, const Vec* t, int& iterations) {
    int renewed = 0;
    if (!eval(x, e)) return false;
    double best = e.brake_err;
    for (iterations = 0; iterations < 30; ++iterations) {
        if (e.brake_err < TOL) return true;
        std::array<dd, NF> rhs;
        for (int r = 0; r < NF; ++r) rhs[r] = -e.F[r];
        Point next = x;
        if (t) {
            std::array<dd, NX> d;
            if (!least_squares<NX>(J, rhs, t, d)) return false;
            for (int i = 0; i < NX; ++i) next[i] += d[i];
        } else {
            std::array<dd, NP> d;
            if (!least_squares<NP>(J, rhs, nullptr, d)) return false;
            for (int i = 0; i < NP; ++i) next[i] += d[i];
        }
        Eval en;
        if (!eval(next, en)) return false;
        if (en.brake_err > 0.1 * best) {
            if (en.brake_err < best) { x = next; e = en; best = en.brake_err; }
            if (++renewed > 3 || !jacobian(x, e, J)) return e.brake_err < 1e-20;
            continue;
        }
        x = next;
        e = en;
        best = en.brake_err;
    }
    return e.brake_err < 1e-20;
}

int branch(const std::string& input, const std::string& order, int side, const std::string& dir, double max_ds, double mu_lo,
           double mu_hi, double max_wall) {
    const auto t0 = std::chrono::steady_clock::now();
    Input in = read_input(input);
    Vec12 r;
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k) r[3 * i + k] = in.r[3 * (order[2 * i] - '1') + k];
    const Params p0 = align(r, masses_of(dd(1.0)), in.T * 0.5);
    Point x{p0[0], p0[1], p0[2], p0[3], p0[4], p0[5], dd(1.0)};
    Eval e;
    if (!eval(x, e)) throw std::runtime_error("the seed cannot be integrated");
    auto J = std::make_unique<Jacobian>();
    int it = 0, n = 0;
    if (!jacobian(x, e, *J) || !correct_point(x, e, *J, nullptr, it)) throw std::runtime_error("the seed does not converge");
    Vec ref{}, t;
    ref[6] = side;
    if (!jacobian(x, e, *J) || !tangent(*J, ref, t)) throw std::runtime_error("no tangent");
    auto save = [&](const std::string& name, const Point& q, const Eval& ev, double ds) {
        Input head = in;
        head.m = masses_of(q[6]);
        write_json(dir + "/" + name + ".json", head, shape_of(q), ev, 0.0, 0.0, it);
        std::printf("POINT %s mu=%.12f ds=%.3e it=%d brake_err=%.1e d_min=%.4e T_half=%.10f tmu=%+.4f wall=%.1f\n", name.c_str(),
                    q[6].hi, ds, it, ev.brake_err, ev.d_min_norm, q[5].hi, t[6], seconds_since(t0));
        std::fflush(stdout);
    };
    auto label = [](int k) { char b[16]; std::snprintf(b, sizeof b, "p%04d", k); return std::string(b); };
    save(label(n), x, e, 0.0);
    double ds = std::min(1e-3, max_ds), ds_prev = 0.0;
    Vec t_prev{};
    const char* reason = "wall";
    while (seconds_since(t0) < max_wall) {
        if (ds < 1e-8) { reason = "min-ds"; break; }
        Point y = x;
        for (int i = 0; i < NX; ++i) y[i] += dd(ds * t[i] + (ds_prev > 0.0 ? 0.5 * ds * ds / ds_prev * (t[i] - t_prev[i]) : 0.0));  // quadratic
        const Point pred = y;
        Eval ey;
        bool ok = correct_point(y, ey, *J, &t, it);
        Vec off, t_new;
        for (int i = 0; i < NX; ++i) off[i] = (y[i] - pred[i]).hi;
        ok = ok && dot(off, off) <= 0.04 * ds * ds;
        auto Jy = std::make_unique<Jacobian>();
        Vec tw;
        for (int i = 0; i < NX; ++i) tw[i] = t[i] * WEIGHT[i] * WEIGHT[i];
        ok = ok && jacobian(y, ey, *Jy) && tangent(*Jy, tw, t_new) && dot(t, t_new) > 0.97;
        if (!ok) { ds *= 0.4; continue; }
        if (n > 0 && (x[6].hi - 1.0) * (y[6].hi - 1.0) < 0.0) {  // back at equal masses
            Point z = x;
            const dd w = (dd(1.0) - x[6]) / (y[6] - x[6]);
            for (int i = 0; i < NX; ++i) z[i] += w * (y[i] - x[i]);
            z[6] = dd(1.0);
            Eval ez;
            if (correct_point(z, ez, *Jy, nullptr, it)) save("return", z, ez, ds);
            reason = "back at mu = 1";
            break;
        }
        if (t[6] * t_new[6] < 0.0) std::printf("FOLD between mu=%.12f and mu=%.12f\n", x[6].hi, y[6].hi);
        t_prev = t; ds_prev = ds;
        x = y; e = ey; t = t_new; *J = *Jy;
        save(label(++n), x, e, ds);
        if (x[6].hi < mu_lo || x[6].hi > mu_hi) { reason = "mu window"; break; }
        if (it <= 7) ds = std::min(1.5 * ds, max_ds);
        else if (it > 12) ds *= 0.7;
    }
    std::printf("END %s points=%d mu=%.12f d_min=%.4e ds=%.2e wall=%.1f\n", reason, n + 1, x[6].hi, e.d_min_norm, ds, seconds_since(t0));
    return 0;
}

// Orbit at exactly mu, seeded by Lagrange interpolation between saved branch points (bodies already in branch order).
int solve_at(double mu, const std::string& out, const std::vector<std::string>& files) {
    std::vector<Point> q;
    Input in;
    for (const auto& f : files) {
        in = read_input(f);
        const Params p = align(in.r, in.m, in.T * 0.5);
        q.push_back({p[0], p[1], p[2], p[3], p[4], p[5], in.m[2] / in.m[0]});
    }
    Point x{};
    for (size_t i = 0; i < q.size(); ++i) {
        dd w(1.0);
        for (size_t k = 0; k < q.size(); ++k)
            if (k != i) w = w * ((dd(mu) - q[k][6]) / (q[i][6] - q[k][6]));
        for (int c = 0; c < NX; ++c) x[c] += w * q[i][c];
    }
    x[6] = dd(mu);
    Eval e;
    auto J = std::make_unique<Jacobian>();
    int it = 0;
    if (!eval(x, e) || !jacobian(x, e, *J) || !correct_point(x, e, *J, nullptr, it)) throw std::runtime_error("no convergence");
    in.m = masses_of(x[6]);
    write_json(out, in, shape_of(x), e, 0.0, 0.0, it);
    return 0;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc >= 6 && std::string(argv[1]) == "at") {
        try {
            return solve_at(std::atof(argv[2]), argv[3], {argv + 4, argv + argc});
        } catch (const std::exception& exc) {
            std::fprintf(stderr, "ERROR: %s\n", exc.what());
            return 2;
        }
    }
    if (argc != 9) {
        std::fprintf(stderr, "usage: branch_dd SEED_hp.json 1,2,3,4 <+1|-1> OUT_DIR MAX_DS MU_LO MU_HI MAX_WALL_S\n       branch_dd at MU OUT.json POINT.json POINT.json ...\n");
        return 2;
    }
    try {
        std::filesystem::create_directories(argv[4]);
        return branch(argv[1], argv[2], std::atoi(argv[3]), argv[4], std::atof(argv[5]), std::atof(argv[6]), std::atof(argv[7]), std::atof(argv[8]));
    } catch (const std::exception& exc) {
        std::fprintf(stderr, "ERROR: %s\n", exc.what());
        return 2;
    }
}
