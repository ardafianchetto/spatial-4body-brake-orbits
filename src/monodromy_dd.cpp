// Monodromy matrix of a spatial 4-body brake orbit (G = 1) in double-double arithmetic.
//
// Integrates the orbit together with the full 24x24 variational equations over one period
//   d(dr)/dt = dv,  d(dv_i)/dt = sum_j m_j K_ij (dr_j - dr_i),  K = |d|^-3 I - 3 |d|^-5 d d^T,
// with Taylor series of order 26. K(t) is expanded exactly along the series of the orbit
// (dd_taylor.h): no finite differences, no reduction, no symmetry assumption.
//
// Output: M = d(r,v)(T) / d(r,v)(0) as 32-digit strings. With --half-shift the orbit is first
// carried to its other brake point, t = T/2, and M belongs to the period that starts there.
// Judged by verifier/stability_hp.py (symplecticity in canonical coordinates, 50 digits).

#include "dd_taylor.h"

#include <immintrin.h>

#include <memory>

#pragma float_control(precise, on, push)
#pragma fp_contract(off)

namespace {

// ------------------------------------------- four double-doubles at once

struct dd4 {
    __m256d hi, lo;
};

inline dd4 zero4() { return {_mm256_setzero_pd(), _mm256_setzero_pd()}; }
inline dd4 spread(const dd& a) { return {_mm256_set1_pd(a.hi), _mm256_set1_pd(a.lo)}; }

inline dd4 quick_two_sum4(__m256d a, __m256d b) {
    const __m256d s = _mm256_add_pd(a, b);
    return {s, _mm256_sub_pd(b, _mm256_sub_pd(s, a))};
}

inline dd4 two_sum4(__m256d a, __m256d b) {
    const __m256d s = _mm256_add_pd(a, b), bb = _mm256_sub_pd(s, a);
    return {s, _mm256_add_pd(_mm256_sub_pd(a, _mm256_sub_pd(s, bb)), _mm256_sub_pd(b, bb))};
}

// Same algorithms as the scalar operators in dd_taylor.h.
inline dd4 operator+(const dd4& a, const dd4& b) {
    dd4 s = two_sum4(a.hi, b.hi);
    const dd4 t = two_sum4(a.lo, b.lo);
    s = quick_two_sum4(s.hi, _mm256_add_pd(s.lo, t.hi));
    return quick_two_sum4(s.hi, _mm256_add_pd(s.lo, t.lo));
}

inline dd4 operator-(const dd4& a, const dd4& b) {
    const __m256d sign = _mm256_set1_pd(-0.0);
    return a + dd4{_mm256_xor_pd(b.hi, sign), _mm256_xor_pd(b.lo, sign)};
}

inline dd4 operator*(const dd4& a, const dd4& b) {
    const __m256d p = _mm256_mul_pd(a.hi, b.hi);
    const __m256d e = _mm256_fmsub_pd(a.hi, b.hi, p);
    const __m256d cross = _mm256_add_pd(_mm256_mul_pd(a.hi, b.lo), _mm256_mul_pd(a.lo, b.hi));
    return quick_two_sum4(p, _mm256_add_pd(e, cross));
}

// ----------------------------------------------------- variational series

constexpr int COLS = 24, BLOCKS = COLS / 4;
constexpr double TRUNC_LIMIT = 1e-28;  // guaranteed bound of the relative truncation error per step

struct Matrix {
    dd r[12][COLS], v[12][COLS];  // d(r, v)(t) / d(r, v)(0)
};

struct Variation {
    dd4 x[12][ORDER + 2][BLOCKS], v[12][ORDER + 1][BLOCKS], d[6][3][ORDER][BLOCKS];
    dd K[6][3][3][ORDER];

    // K = w I - 3 q d d^T with w = s^(-3/2) from the orbit series and q = s^(-5/2):
    //   k s_0 q_k = sum_{j=1..k} (-5j/2 - (k-j)) s_j q_{k-j}.
    void tensor(const Series& o) {
        for (int p = 0; p < 6; ++p) {
            dd q[ORDER], qd[3][ORDER];
            const dd s0_inv = dd(1.0) / o.s[p][0];
            for (int k = 0; k < ORDER; ++k) {
                if (k == 0) {
                    q[0] = o.w[p][0] * s0_inv;
                } else {
                    dd t;
                    for (int j = 1; j <= k; ++j) t += o.s[p][j] * q[k - j] * (-1.5 * j - k);
                    q[k] = t / dd(k) * s0_inv;
                }
                for (int a = 0; a < 3; ++a) {
                    dd t;
                    for (int j = 0; j <= k; ++j) t += q[j] * o.d[p][a][k - j];
                    qd[a][k] = t;
                }
                for (int a = 0; a < 3; ++a)
                    for (int b = a; b < 3; ++b) {
                        dd t;
                        for (int j = 0; j <= k; ++j) t += qd[a][j] * o.d[p][b][k - j];
                        t = t * -3.0;
                        if (a == b) t += o.w[p][k];
                        K[p][a][b][k] = K[p][b][a][k] = t;
                    }
            }
        }
    }

    void expand(const Matrix& y, const Series& orbit, const Masses& m) {
        tensor(orbit);
        for (int i = 0; i < 12; ++i)
            for (int b = 0; b < BLOCKS; ++b) {
                x[i][0][b] = load(&y.r[i][4 * b]);
                v[i][0][b] = load(&y.v[i][4 * b]);
            }
        dd4 mass[4], inverse[ORDER + 2];
        for (int i = 0; i < 4; ++i) mass[i] = spread(m[i]);
        for (int k = 1; k <= ORDER + 1; ++k) inverse[k] = spread(dd(1.0) / dd(k));
        for (int k = 0; k < ORDER; ++k) {
            dd4 acc[12][BLOCKS];
            for (auto& row : acc)
                for (dd4& c : row) c = zero4();
            for (int p = 0; p < 6; ++p) {
                const int i = PAIRS[p][0], j = PAIRS[p][1];
                for (int c = 0; c < 3; ++c)
                    for (int b = 0; b < BLOCKS; ++b) d[p][c][k][b] = x[3 * j + c][k][b] - x[3 * i + c][k][b];
                for (int a = 0; a < 3; ++a) {
                    dd4 f[BLOCKS];
                    for (dd4& c : f) c = zero4();
                    for (int c = 0; c < 3; ++c)
                        for (int n = 0; n <= k; ++n) {
                            const dd4 g = spread(K[p][a][c][n]);
                            for (int b = 0; b < BLOCKS; ++b) f[b] = f[b] + g * d[p][c][k - n][b];
                        }
                    for (int b = 0; b < BLOCKS; ++b) {
                        acc[3 * i + a][b] = acc[3 * i + a][b] + mass[j] * f[b];
                        acc[3 * j + a][b] = acc[3 * j + a][b] - mass[i] * f[b];
                    }
                }
            }
            for (int i = 0; i < 12; ++i)
                for (int b = 0; b < BLOCKS; ++b) {
                    x[i][k + 1][b] = v[i][k][b] * inverse[k + 1];
                    v[i][k + 1][b] = acc[i][b] * inverse[k + 1];
                }
        }
        for (int i = 0; i < 12; ++i)
            for (int b = 0; b < BLOCKS; ++b) x[i][ORDER + 1][b] = v[i][ORDER][b] * inverse[ORDER + 1];
    }

    // Largest |entry| of every column in the coefficients c[.][n].
    template <class Coefficients>
    static std::array<double, COLS> column_max(const Coefficients& c, int n) {
        std::array<double, COLS> top{};
        for (int i = 0; i < 12; ++i)
            for (int b = 0; b < BLOCKS; ++b) {
                alignas(32) double e[4];
                _mm256_store_pd(e, c[i][n][b].hi);
                for (int l = 0; l < 4; ++l) top[4 * b + l] = std::max(top[4 * b + l], std::fabs(e[l]));
            }
        return top;
    }

    std::array<double, COLS> scale() const {
        auto a = column_max(x, 0);
        const auto b = column_max(v, 0);
        for (int c = 0; c < COLS; ++c) a[c] = std::max({1.0, a[c], b[c]});
        return a;
    }

    // Same rule as Series::step(), applied to every column relative to its own size: the last two
    // terms of both series stay below SERIES_TOL, far inside TRUNC_LIMIT.
    double step() const {
        const auto size = scale();
        double h = 1e300;
        auto limit = [&](const auto& coefficients, int n) {
            const auto top = column_max(coefficients, n);
            for (int c = 0; c < COLS; ++c)
                if (top[c] > 0.0) h = std::min(h, std::pow(SERIES_TOL * size[c] / top[c], 1.0 / n));
        };
        limit(v, ORDER - 1);
        limit(v, ORDER);
        limit(x, ORDER);
        limit(x, ORDER + 1);
        return h;
    }

    // Size of the last kept terms at step h, relative to max(1, |column|).
    double truncation(double h) const {
        const auto size = scale(), tx = column_max(x, ORDER + 1), tv = column_max(v, ORDER);
        double worst = 0.0;
        for (int c = 0; c < COLS; ++c)
            worst = std::max(worst, std::max(tx[c] * std::pow(h, ORDER + 1), tv[c] * std::pow(h, ORDER)) / size[c]);
        return worst;
    }

    void at(const dd& h, Matrix& y) const {
        const dd4 s = spread(h);
        for (int i = 0; i < 12; ++i)
            for (int b = 0; b < BLOCKS; ++b) {
                dd4 a = x[i][ORDER + 1][b], c = v[i][ORDER][b];
                for (int k = ORDER; k >= 0; --k) a = a * s + x[i][k][b];
                for (int k = ORDER - 1; k >= 0; --k) c = c * s + v[i][k][b];
                store(a, &y.r[i][4 * b]);
                store(c, &y.v[i][4 * b]);
            }
    }

private:
    static dd4 load(const dd* a) {
        return {_mm256_set_pd(a[3].hi, a[2].hi, a[1].hi, a[0].hi), _mm256_set_pd(a[3].lo, a[2].lo, a[1].lo, a[0].lo)};
    }
    static void store(const dd4& a, dd* out) {
        alignas(32) double hi[4], lo[4];
        _mm256_store_pd(hi, a.hi);
        _mm256_store_pd(lo, a.lo);
        for (int l = 0; l < 4; ++l) out[l] = {hi[l], lo[l]};
    }
};

struct Stats {
    int steps = 0;
    double truncation = 0.0;
};

void integrate_variational(State& y, Matrix& M, const Masses& m, const dd& T, Stats& stats) {
    const auto orbit = std::make_unique<Series>();
    const std::unique_ptr<Variation> var(new Variation);
    dd t;
    while (t < T) {
        if (++stats.steps > MAX_STEPS) throw std::runtime_error("too many steps");
        orbit->expand(y, m);
        var->expand(M, *orbit, m);
        dd h(std::min(orbit->step(), var->step()));
        if (!finite(h) || !(h.hi > 0.0)) throw std::runtime_error("step size underflow");
        const bool last = !(t + h < T);
        if (last) h = T - t;
        stats.truncation = std::max(stats.truncation, var->truncation(h.hi));
        y = orbit->at(h);
        var->at(h, M);
        t = last ? T : t + h;
    }
    if (!(stats.truncation < TRUNC_LIMIT)) throw std::runtime_error("truncation error above the limit");
}

double max_abs(const Vec12& a) {
    double s = 0.0;
    for (const dd& x : a) s = std::max(s, std::fabs(x.hi));
    return s;
}

int run(const std::string& input, const std::string& out, bool half_shift) {
    const auto t0 = std::chrono::steady_clock::now();
    const Input in = read_input(input);
    State y{};
    y.r = in.r;
    if (half_shift) {
        double d_min;
        int steps;
        if (!integrate(y, in.m, in.T * 0.5, 0.0, d_min, steps)) throw std::runtime_error("cannot reach T/2");
        const double rest = max_abs(y.v);
        std::printf("HALF max|v(T/2)|=%.3e\n", rest);
        if (!(rest < 1e-20)) throw std::runtime_error("no brake point at T/2: polish the orbit first");
        y.v = Vec12{};  // below the resolution of the positions
    }
    const State start = y;
    const auto M = std::make_unique<Matrix>();
    for (int i = 0; i < 12; ++i) M->r[i][i] = M->v[i][12 + i] = dd(1.0);
    Stats stats;
    integrate_variational(y, *M, in.m, in.T, stats);
    Vec12 miss;
    for (int i = 0; i < 12; ++i) miss[i] = y.r[i] - start.r[i];
    const double closure = std::max(max_abs(miss), max_abs(y.v));

    const auto dir = std::filesystem::path(out).parent_path();
    if (!dir.empty()) std::filesystem::create_directories(dir);
    FILE* f = std::fopen(out.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + out);
    auto list = [&](const dd* a, int n) {
        std::fprintf(f, "[");
        for (int i = 0; i < n; ++i) std::fprintf(f, "%s\"%s\"", i ? ", " : "", to_string(a[i]).c_str());
        std::fprintf(f, "]");
    };
    std::fprintf(f, "{\n  \"name\": \"%s\",\n  \"start\": \"%s\",\n  \"masses_hp\": ", in.name.c_str(),
                 half_shift ? "T/2" : "0");
    list(in.m.data(), 4);
    std::fprintf(f, ",\n  \"T_hp\": \"%s\",\n  \"positions_hp\": [", to_string(in.T).c_str());
    for (int i = 0; i < 4; ++i) {
        if (i) std::fprintf(f, ", ");
        list(&start.r[3 * i], 3);
    }
    std::fprintf(f, "],\n  \"taylor_steps\": %d,\n  \"truncation_rel\": %.17g,\n  \"closure_dd\": %.17g,\n"
                    "  \"coordinates\": \"(r1..r4, v1..v4)\",\n  \"M\": [\n",
                 stats.steps, stats.truncation, closure);
    for (int i = 0; i < 24; ++i) {
        std::fprintf(f, "    ");
        list(i < 12 ? M->r[i] : M->v[i - 12], COLS);
        std::fprintf(f, i < 23 ? ",\n" : "\n");
    }
    std::fprintf(f, "  ]\n}\n");
    if (std::fclose(f) != 0) throw std::runtime_error("cannot write " + out);
    std::printf("RESULT OK steps=%d truncation_rel=%.3e closure=%.3e wall=%.3f\n", stats.steps, stats.truncation,
                closure, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return 0;
}

}  // namespace

#pragma float_control(pop)

int main(int argc, char** argv) {
    std::string input, out;
    bool half = false, bad = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--half-shift") half = true;
        else if (a == "--input" && i + 1 < argc) input = argv[++i];
        else if (a == "--out" && i + 1 < argc) out = argv[++i];
        else bad = true;
    }
    if (bad || input.empty() || out.empty()) {
        std::fprintf(stderr, "usage: monodromy_dd --input ORBIT_hp.json --out M.json [--half-shift]\n");
        return 2;
    }
    try {
        return run(input, out, half);
    } catch (const std::exception& exc) {
        std::fprintf(stderr, "ERROR: %s\n", exc.what());
        return 2;
    }
}
