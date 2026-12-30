// Shared double-double core of polish_dd.cpp and monodromy_dd.cpp (G = 1): arithmetic (~31 digits),
// exact decimal conversion, Newtonian forces, Taylor series integrator of order 26, orbit JSON input.
// long double is avoided on purpose: with MSVC it is a 64-bit double.
#pragma once

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The error-free transformations below are destroyed by reassociation or contraction.
#pragma float_control(precise, on, push)
#pragma fp_contract(off)

namespace {

// ----------------------------------------------------------- double-double

struct dd {
    double hi = 0.0, lo = 0.0;
    dd() = default;
    dd(double h) : hi(h) {}
    dd(double h, double l) : hi(h), lo(l) {}
};

inline dd quick_two_sum(double a, double b) {  // needs |a| >= |b|
    const double s = a + b;
    return {s, b - (s - a)};
}

inline dd two_sum(double a, double b) {  // Knuth
    const double s = a + b, bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}

inline dd two_prod(double a, double b) {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
}

inline dd operator-(const dd& a) { return {-a.hi, -a.lo}; }

inline dd operator+(const dd& a, const dd& b) {
    dd s = two_sum(a.hi, b.hi);
    const dd t = two_sum(a.lo, b.lo);
    s = quick_two_sum(s.hi, s.lo + t.hi);
    return quick_two_sum(s.hi, s.lo + t.lo);
}

inline dd operator-(const dd& a, const dd& b) { return a + (-b); }

inline dd operator*(const dd& a, const dd& b) {
    const dd p = two_prod(a.hi, b.hi);
    return quick_two_sum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}

inline dd operator*(const dd& a, double b) {
    const dd p = two_prod(a.hi, b);
    return quick_two_sum(p.hi, p.lo + a.lo * b);
}

inline dd operator*(double a, const dd& b) { return b * a; }

inline dd operator/(const dd& a, const dd& b) {  // long division with three partial quotients
    const double q1 = a.hi / b.hi;
    dd r = a - b * q1;
    const double q2 = r.hi / b.hi;
    r = r - b * q2;
    const double q3 = r.hi / b.hi;
    return quick_two_sum(q1, q2) + dd(q3);
}

inline dd& operator+=(dd& a, const dd& b) { return a = a + b; }
inline dd& operator-=(dd& a, const dd& b) { return a = a - b; }

inline dd sqrt(const dd& a) {
    if (!(a.hi > 0.0)) return a.hi == 0.0 ? dd(0.0) : dd(NAN);
    dd x(std::sqrt(a.hi));
    for (int i = 0; i < 2; ++i) x = x + (a - x * x) / (x * 2.0);  // Newton: 16 -> 32 digits
    return x;
}

inline bool operator<(const dd& a, const dd& b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
inline dd abs(const dd& a) { return a.hi < 0.0 ? -a : a; }
inline bool finite(const dd& a) { return std::isfinite(a.hi) && std::isfinite(a.lo); }

// ------------------------------------------------------ decimal conversion

// Fixed-point decimal number, used only to convert between text and dd without error.
class Decimal {
public:
    explicit Decimal(double x) {
        char buf[INT + FRAC + 8];
        if (!(std::fabs(x) < 1e30)) throw std::runtime_error("number out of range");
        std::snprintf(buf, sizeof buf, "%.*f", FRAC, x);  // exact digits of the binary value
        parse(buf);
    }
    explicit Decimal(const std::string& text) { parse(text.c_str()); }

    Decimal operator-(const Decimal& b) const { return add(b, !b.neg_); }
    Decimal operator+(const Decimal& b) const { return add(b, b.neg_); }

    double nearest() const {
        std::string s = neg_ ? "-" : "";
        for (int i = 0; i < INT + FRAC; ++i) {
            if (i == INT) s += '.';
            s += static_cast<char>('0' + d_[i]);
        }
        return std::strtod(s.c_str(), nullptr);
    }

    // Rounded to `digits` significant digits.
    std::string str(int digits) const {
        int first = 0;
        while (first < INT + FRAC && d_[first] == 0) ++first;
        if (first == INT + FRAC) return "0";
        std::string s;
        for (int i = first; i < first + digits; ++i) s += static_cast<char>('0' + at(i));
        if (at(first + digits) >= 5) {
            int i = digits - 1;
            while (i >= 0 && s[i] == '9') s[i--] = '0';
            if (i >= 0) {
                ++s[i];
            } else {
                s = "1" + s.substr(0, digits - 1);
                --first;
            }
        }
        const int exponent = INT - 1 - first;
        const std::string sign = neg_ ? "-" : "";
        if (exponent < -5 || exponent >= digits)
            return sign + s.substr(0, 1) + "." + s.substr(1) + "e" + std::to_string(exponent);
        if (exponent < 0) return sign + "0." + std::string(-exponent - 1, '0') + s;
        if (exponent == digits - 1) return sign + s;
        return sign + s.substr(0, exponent + 1) + "." + s.substr(exponent + 1);
    }

private:
    static constexpr int INT = 40, FRAC = 200;
    std::array<int, INT + FRAC> d_{};
    bool neg_ = false;

    Decimal() = default;
    int at(int i) const { return i < INT + FRAC ? d_[i] : 0; }

    void parse(const char* s) {
        std::vector<int> digits;
        int point = -1;
        if (*s == '-' || *s == '+') neg_ = *s++ == '-';
        for (; std::isdigit(static_cast<unsigned char>(*s)) || *s == '.'; ++s) {
            if (*s != '.') digits.push_back(*s - '0');
            else if (point < 0) point = static_cast<int>(digits.size());
            else throw std::runtime_error("malformed number");
        }
        if (digits.empty()) throw std::runtime_error("malformed number");
        if (point < 0) point = static_cast<int>(digits.size());
        if (*s == 'e' || *s == 'E') {
            char* end = nullptr;
            point += static_cast<int>(std::strtol(s + 1, &end, 10));
            if (end == s + 1) throw std::runtime_error("malformed number");
            s = end;
        }
        if (*s) throw std::runtime_error("malformed number");
        for (int i = 0; i < static_cast<int>(digits.size()); ++i) {
            const int k = INT - point + i;
            if (k < 0 && digits[i]) throw std::runtime_error("number out of range");
            if (k >= 0 && k < INT + FRAC) d_[k] = digits[i];
        }
    }

    Decimal add(const Decimal& b, bool b_neg) const {
        Decimal r;
        if (neg_ == b_neg) {
            r.neg_ = neg_;
            for (int i = INT + FRAC - 1, carry = 0; i >= 0; --i) {
                const int v = d_[i] + b.d_[i] + carry;
                r.d_[i] = v % 10;
                carry = v / 10;
            }
            return r;
        }
        const bool swap = d_ < b.d_;  // lexicographic = by magnitude
        const auto &big = swap ? b.d_ : d_, &small = swap ? d_ : b.d_;
        r.neg_ = swap ? b_neg : neg_;
        for (int i = INT + FRAC - 1, borrow = 0; i >= 0; --i) {
            const int v = big[i] - small[i] - borrow;
            borrow = v < 0;
            r.d_[i] = v + 10 * borrow;
        }
        return r;
    }
};

dd to_dd(const std::string& text) {
    const Decimal x(text);
    const double hi = x.nearest();
    return quick_two_sum(hi, (x - Decimal(hi)).nearest());
}

constexpr int DIGITS = 32;
std::string to_string(const dd& x) { return (Decimal(x.hi) + Decimal(x.lo)).str(DIGITS); }

// ----------------------------------------------------------------- physics

using Vec12 = std::array<dd, 12>;
struct State {
    Vec12 r, v;
};
using Masses = std::array<dd, 4>;
constexpr int PAIRS[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

constexpr int ORDER = 26;             // of the velocity series; positions get one term more
constexpr double SERIES_TOL = 1e-32;  // size of the last two terms relative to max(1, |y|)
constexpr int MAX_STEPS = 100000;
constexpr double D_MIN = 1e-4;        // in units of R_char

Vec12 acceleration(const Vec12& r, const Masses& m) {
    Vec12 a{};
    for (const auto& pr : PAIRS) {
        const int i = 3 * pr[0], j = 3 * pr[1];
        const dd d[3] = {r[j] - r[i], r[j + 1] - r[i + 1], r[j + 2] - r[i + 2]};
        const dd d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        const dd c = dd(1.0) / (d2 * sqrt(d2));
        for (int k = 0; k < 3; ++k) {
            a[i + k] += m[pr[1]] * c * d[k];
            a[j + k] -= m[pr[0]] * c * d[k];
        }
    }
    return a;
}

dd energy(const State& y, const Masses& m) {
    dd E;
    for (int i = 0; i < 12; ++i) E += m[i / 3] * y.v[i] * y.v[i] * 0.5;
    for (const auto& pr : PAIRS) {
        dd d2;
        for (int k = 0; k < 3; ++k) {
            const dd d = y.r[3 * pr[1] + k] - y.r[3 * pr[0] + k];
            d2 += d * d;
        }
        E -= m[pr[0]] * m[pr[1]] / sqrt(d2);
    }
    return E;
}

double r_char(const Masses& m, double E) {
    double s = 0.0;
    for (const auto& pr : PAIRS) s += m[pr[0]].hi * m[pr[1]].hi;
    return s / std::fabs(E);
}

double v_char(const Masses& m, double E) {
    return std::sqrt(std::fabs(E) / (m[0].hi + m[1].hi + m[2].hi + m[3].hi));
}

// ------------------------------------------------------- Taylor integrator

// Series of the 24D solution around the current point:
//   d = r_j - r_i,  s = d.d,  w = s^(-3/2)  with  k s_0 w_k = sum_{j=1..k} (-3j/2 - (k-j)) s_j w_{k-j},
//   v_{k+1} = (sum m w d)_k / (k + 1),  x_{k+1} = v_k / (k + 1).
struct Series {
    dd x[12][ORDER + 2], v[12][ORDER + 1];
    dd d[6][3][ORDER], s[6][ORDER], w[6][ORDER];

    void expand(const State& y, const Masses& m) {
        dd inverse[ORDER + 2];
        for (int k = 1; k <= ORDER + 1; ++k) inverse[k] = dd(1.0) / dd(k);
        for (int i = 0; i < 12; ++i) {
            x[i][0] = y.r[i];
            v[i][0] = y.v[i];
        }
        dd s0_inv[6];
        for (int k = 0; k < ORDER; ++k) {
            dd acc[12];
            for (int p = 0; p < 6; ++p) {
                const int a = PAIRS[p][0], b = PAIRS[p][1];
                dd sum;
                for (int c = 0; c < 3; ++c) {
                    dd* q = d[p][c];
                    q[k] = x[3 * b + c][k] - x[3 * a + c][k];
                    for (int j = 0; 2 * j < k; ++j) sum += q[j] * q[k - j] * 2.0;
                    if (k % 2 == 0) sum += q[k / 2] * q[k / 2];
                }
                s[p][k] = sum;
                if (k == 0) {
                    s0_inv[p] = dd(1.0) / sum;
                    w[p][0] = s0_inv[p] / sqrt(sum);
                } else {
                    dd t;
                    for (int j = 1; j <= k; ++j) t += s[p][j] * w[p][k - j] * (-0.5 * j - k);
                    w[p][k] = t * inverse[k] * s0_inv[p];
                }
                for (int c = 0; c < 3; ++c) {
                    dd f;
                    for (int j = 0; j <= k; ++j) f += w[p][j] * d[p][c][k - j];
                    acc[3 * a + c] += m[b] * f;
                    acc[3 * b + c] -= m[a] * f;
                }
            }
            for (int i = 0; i < 12; ++i) {
                x[i][k + 1] = v[i][k] * inverse[k + 1];
                v[i][k + 1] = acc[i] * inverse[k + 1];
            }
        }
        for (int i = 0; i < 12; ++i) x[i][ORDER + 1] = v[i][ORDER] * inverse[ORDER + 1];
    }

    // Largest h for which the last two terms of both series stay below the tolerance.
    double step() const {
        double h = 1e300;
        auto limit = [&](const auto& c, int n) {
            double scale = 1.0, top = 0.0;
            for (int i = 0; i < 12; ++i) {
                scale = std::max(scale, std::fabs(c[i][0].hi));
                top = std::max(top, std::fabs(c[i][n].hi));
            }
            if (top > 0.0) h = std::min(h, std::pow(SERIES_TOL * scale / top, 1.0 / n));
        };
        limit(v, ORDER - 1);
        limit(v, ORDER);
        limit(x, ORDER);
        limit(x, ORDER + 1);
        return h;
    }

    State at(const dd& h) const {
        State y;
        for (int i = 0; i < 12; ++i) {
            dd a = x[i][ORDER + 1], b = v[i][ORDER];
            for (int k = ORDER; k >= 0; --k) a = a * h + x[i][k];
            for (int k = ORDER - 1; k >= 0; --k) b = b * h + v[i][k];
            y.r[i] = a;
            y.v[i] = b;
        }
        return y;
    }

    // Smallest pair distance on [0, h], sampled in double precision.
    double min_distance(double h) const {
        constexpr int SAMPLES = 16;
        double best = 1e300;
        for (int n = 0; n <= SAMPLES; ++n) {
            const double t = h * n / SAMPLES;
            double q[12];
            for (int i = 0; i < 12; ++i) {
                q[i] = x[i][ORDER + 1].hi;
                for (int k = ORDER; k >= 0; --k) q[i] = q[i] * t + x[i][k].hi;
            }
            for (const auto& pr : PAIRS) {
                double d2 = 0.0;
                for (int k = 0; k < 3; ++k) {
                    const double e = q[3 * pr[1] + k] - q[3 * pr[0] + k];
                    d2 += e * e;
                }
                best = std::min(best, d2);
            }
        }
        return std::sqrt(best);
    }
};

// Integrates y over [0, T]. d_min receives the smallest pair distance met.
bool integrate(State& y, const Masses& m, const dd& T, double d_abort, double& d_min, int& steps) {
    Series series;
    dd t;
    d_min = 1e300;
    for (steps = 0; t < T; ++steps) {
        if (steps >= MAX_STEPS) return false;
        series.expand(y, m);
        dd h(series.step());
        if (!finite(h) || !(h.hi > 0.0)) return false;
        const bool last = !(t + h < T);
        if (last) h = T - t;
        d_min = std::min(d_min, series.min_distance(h.hi));
        if (!(d_min > d_abort)) return false;
        y = series.at(h);
        for (const dd& c : y.v)
            if (!finite(c)) return false;
        t = last ? T : t + h;
    }
    return true;
}

// -------------------------------------------------------------- JSON input

// Minimal JSON reader: keeps the scalars of every top-level value as text, flattened.
class JsonReader {
public:
    explicit JsonReader(std::string text) : s_(std::move(text)) {
        if (s_.compare(0, 3, "\xEF\xBB\xBF") == 0) i_ = 3;
        expect('{');
        if (peek() == '}') return;
        do {
            const std::string key = string();
            expect(':');
            std::vector<std::string> scalars;
            value(scalars);
            entries_.emplace_back(key, std::move(scalars));
        } while (accept(','));
        expect('}');
    }

    // Empty if the key is absent.
    std::vector<std::string> get(const char* key) const {
        for (const auto& e : entries_)
            if (e.first == key) return e.second;
        return {};
    }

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
    void value(std::vector<std::string>& out) {
        const char c = peek();
        if (c == '"') {
            out.push_back(string());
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
        } else {
            const size_t start = i_;
            while (i_ < s_.size() && !std::strchr(",]} \t\r\n", s_[i_])) ++i_;
            if (i_ == start) fail();
            out.push_back(s_.substr(start, i_ - start));
        }
    }

    std::string s_;
    size_t i_ = 0;
    std::vector<std::pair<std::string, std::vector<std::string>>> entries_;
};

// Shortest decimal that identifies the double: 0.90000000000000002 -> 0.9.
std::string shortest(const std::string& text) {
    char buf[64];
    const auto res = std::to_chars(buf, buf + sizeof buf, Decimal(text).nearest());
    return {buf, res.ptr};
}

struct Input {
    std::string name;
    Masses m;
    Vec12 r;
    dd T;
};

Input read_input(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot read " + path);
    const JsonReader json(std::string(std::istreambuf_iterator<char>(in), {}));
    for (const auto& v : json.get("velocities"))
        if (Decimal(v).nearest() != 0.0) throw std::runtime_error("input is not a brake orbit: velocities must be zero");
    for (const auto& G : json.get("G"))
        if (Decimal(G).nearest() != 1.0) throw std::runtime_error("only G = 1 is supported");

    // The 32-digit fields win if the file has already been polished.
    auto masses = json.get("masses_hp"), T = json.get("T_hp"), r = json.get("positions_hp");
    if (masses.empty() || T.empty() || r.empty()) {
        masses = json.get("masses");
        T = json.get("T");
        r = json.get("positions");
        for (auto& x : masses) x = shortest(x);  // the masses are parameters: 0.9 means 9/10
    }
    if (masses.size() != 4 || T.size() != 1 || r.size() != 12)
        throw std::runtime_error("input needs masses[4], T and positions[4][3]");
    Input q;
    const auto name = json.get("name");
    q.name = name.size() == 1 ? name[0] : std::filesystem::path(path).stem().string();
    for (int i = 0; i < 4; ++i) {
        q.m[i] = to_dd(masses[i]);
        if (!(q.m[i].hi > 0.0)) throw std::runtime_error("masses must be positive");
    }
    for (int i = 0; i < 12; ++i) q.r[i] = to_dd(r[i]);
    q.T = to_dd(T[0]);
    if (!(q.T.hi > 0.0)) throw std::runtime_error("T must be positive");
    return q;
}

}  // namespace

#pragma float_control(pop)
