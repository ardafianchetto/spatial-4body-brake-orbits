"""Second verifier, independent of Arb and of rigorous_taylor.py: pure Python integers.

Imports only the standard library. Numbers are fixed-point balls (m, r): the real number
lies in [m - r, m + r] / 2^P. Differences from the main code: own arithmetic, time-scaled
Taylor coefficients (q_k h^k), the three columns of dy/dx0 integrated directly (no 6x6
transfer matrices), rational a priori bounds, Krawczyk in exact fractions.

usage: independent_check.py [--radius-exp 20] [--order 40] [--bits 170] [--shift 0] --out F
"""
import argparse
import json
import os
import sys
import time
from fractions import Fraction as Fr
from math import isqrt
from operator import mul

HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = ((0, 1), (0, 2), (1, 2))
OF = ((0, 1), (0, 2), (1, 2))      # OF[i]: indices of the pairs that contain coordinate i
P = 170
ONE = 1 << P


class Series:
    """Coefficient balls: m midpoints, r radii, a = |m|, s = |m| + r."""
    __slots__ = ("m", "r", "a", "s")

    def __init__(self):
        self.m, self.r, self.a, self.s = [], [], [], []

    def push(self, m, r):
        self.m.append(m)
        self.r.append(r)
        self.a.append(abs(m))
        self.s.append(abs(m) + r)


def conv(x, y, k):
    e = k + 1
    m = sum(map(mul, x.m[:e], y.m[k::-1]))
    r = sum(map(mul, x.a[:e], y.r[k::-1])) + sum(map(mul, x.r[:e], y.s[k::-1]))
    return m >> P, (r >> P) + 2      # floor of m: error < 1; floor of r: < 1


def scale(m, r, f):
    """ball * exact nonnegative-or-negative Fraction."""
    n, d = f.numerator, f.denominator
    return m * n // d, r * abs(n) // d + 2


def inv_ball(m, r):
    lo, hi = m - r, m + r
    if lo <= 0:
        raise ArithmeticError("S not positive")
    a = (ONE * ONE) // hi                    # <= 1/hi
    b = -((-ONE * ONE) // lo)                # >= 1/lo
    return (a + b) // 2, (b - a) // 2 + 2


def sqrt_ball(m, r):
    lo, hi = m - r, m + r
    if lo < 0:
        raise ArithmeticError("sqrt")
    a = isqrt(lo * ONE)
    b = isqrt(hi * ONE) + 1
    return (a + b) // 2, (b - a) // 2 + 2


def mulb(x, y):
    r = abs(x[0]) * y[1] + x[1] * (abs(y[0]) + y[1])
    return (x[0] * y[0]) >> P, (r >> P) + 2


def series(q0, v0, h, n, cols=None):
    """Scaled coefficients Q_k = q_k h^k, k = 0..n+1. cols: list of (dq0, dv0)."""
    h2 = h * h
    Q = []
    for i in range(3):
        s = Series()
        s.push(*q0[i])
        s.push(*scale(*v0[i], h))
        Q.append(s)
    X = []
    for dq, dv in cols or []:
        c = []
        for i in range(3):
            s = Series()
            s.push(*dq[i])
            s.push(*scale(*dv[i], h))
            c.append(s)
        X.append(c)
    S = [Series() for _ in PAIRS]
    W = [Series() for _ in PAIRS]
    U = [Series() for _ in PAIRS]
    G = [Series() for _ in range(3)]
    dS = [[Series() for _ in PAIRS] for _ in X]
    dG = [[Series() for _ in range(3)] for _ in X]
    iS = [None] * 3
    for k in range(n):
        sq = [conv(Q[i], Q[i], k) for i in range(3)]
        for j, (a, b) in enumerate(PAIRS):
            S[j].push(sq[a][0] + sq[b][0], sq[a][1] + sq[b][1])
            if k == 0:
                iS[j] = inv_ball(S[j].m[0], S[j].r[0])
                root = sqrt_ball(*iS[j])
                w = mulb(iS[j], root)
                W[j].push(*w)
                U[j].push(*mulb(iS[j], w))
            else:
                for A, Z in ((3, W[j]), (5, U[j])) if X else ((3, W[j]),):
                    wt = [A * l + 2 * (k - l) for l in range(1, k + 1)]
                    sm = list(map(mul, wt, S[j].m[1: k + 1]))
                    sr = list(map(mul, wt, S[j].r[1: k + 1]))
                    m = sum(map(mul, sm, Z.m[k - 1::-1]))
                    r = sum(map(mul, map(abs, sm), Z.r[k - 1::-1])) + sum(map(mul, sr, Z.s[k - 1::-1]))
                    t = mulb((m >> P, (r >> P) + 2), iS[j])
                    Z.push(-t[0] // (2 * k), t[1] // (2 * k) + 2)
        f = -h2 / (4 * (k + 1) * (k + 2))
        for i in range(3):
            a, b = OF[i]
            G[i].push(W[a].m[k] + W[b].m[k], W[a].r[k] + W[b].r[k])
            Q[i].push(*scale(*conv(Q[i], G[i], k), f))
        for c in range(len(X)):
            x = X[c]
            cr = [conv(Q[i], x[i], k) for i in range(3)]
            dW = []
            for j, (a, b) in enumerate(PAIRS):
                dS[c][j].push(2 * (cr[a][0] + cr[b][0]), 2 * (cr[a][1] + cr[b][1]))
                t = conv(U[j], dS[c][j], k)
                dW.append((-3 * t[0] // 2, 3 * t[1] // 2 + 2))
            for i in range(3):
                a, b = OF[i]
                dG[c][i].push(dW[a][0] + dW[b][0], dW[a][1] + dW[b][1])
                t, u = conv(x[i], G[i], k), conv(Q[i], dG[c][i], k)
                x[i].push(*scale(t[0] + u[0], t[1] + u[1], f))
    return Q, X


def evaluate(s, h, n, tail_q, tail_v):
    """q(h) = sum_{k<=n} Q_k and v(h) = sum_{k<=n} (k+1) Q_{k+1} / h, plus truncation bounds."""
    q = sum(s.m[: n + 1]), sum(s.r[: n + 1]) + up_int(tail_q)
    m = sum((k + 1) * s.m[k + 1] for k in range(n + 1))
    r = sum((k + 1) * s.r[k + 1] for k in range(n + 1))
    m, r = scale(m, r, 1 / h)
    return q, (m, r + up_int(tail_v))


def up_int(f):
    """Smallest integer >= f * 2^P."""
    return -((-f.numerator << P) // f.denominator)


def rnd_up(f, bits=80):
    return Fr(-((-f.numerator << bits) // f.denominator), 1 << bits)


def sqrt_up(f):
    n = -((-f.numerator << 160) // f.denominator)
    return Fr(isqrt(n) + 1, 1 << 80)


def inv32_up(m):
    """Upper bounds of m^(-3/2), m^(-5/2) for a rational lower bound m > 0."""
    n = (m.numerator << 200) // m.denominator
    root = Fr(isqrt(n), 1 << 100)            # <= sqrt(m)
    i = 1 / m
    return rnd_up(i / root), rnd_up(i * i / root)


def exp_up(x):
    assert x < 64
    return rnd_up(rnd_up(1 / (1 - x / 64), 120) ** 64)


def apriori(B, rho):
    """Picard inclusion in the complex disc |t| <= rho for every start in the box B.
    Returns (Rq, Rv, sup|f|, a, |q| bounds, |v| bounds) or None."""
    q = [Fr(abs(m) + r, ONE) for m, r in B[:3]]
    v = [Fr(abs(m) + r, ONE) for m, r in B[3:]]
    q, v = [rnd_up(x) for x in q], [rnd_up(x) for x in v]
    lowS = []
    for a, b in PAIRS:
        la = max(0, abs(B[a][0]) - B[a][1])
        lb = max(0, abs(B[b][0]) - B[b][1])
        lowS.append(Fr(la * la + lb * lb, ONE * ONE))
    Rv, Rq = [Fr(0)] * 3, [rho * x for x in v]
    for _ in range(30):
        i32, i52 = [], []
        for j, (a, b) in enumerate(PAIRS):
            m = lowS[j] - 2 * q[a] * Rq[a] - Rq[a] ** 2 - 2 * q[b] * Rq[b] - Rq[b] ** 2
            if m * 50 <= lowS[j]:
                return None
            x, y = inv32_up(m)
            i32.append(x)
            i52.append(y)
        f = [rnd_up((q[i] + Rq[i]) * (i32[OF[i][0]] + i32[OF[i][1]]) / 4) for i in range(3)]
        if all(rho * f[i] < Rv[i] and rho * (v[i] + Rv[i]) < Rq[i] for i in range(3)):
            a = Fr(0)                                        # inclusion proved for (Rq, Rv)
            for i in range(3):
                row = i32[OF[i][0]] + i32[OF[i][1]]
                for j in OF[i]:
                    c, d = PAIRS[j]
                    row += 3 * (q[i] + Rq[i]) * i52[j] * (q[c] + Rq[c] + q[d] + Rq[d])
                a = max(a, row / 4)
            return Rq, Rv, f, rnd_up(a), q, v
        slack = max(f) * rho / 1000
        Rv = [rnd_up(rho * f[i] * Fr(102, 100) + slack) for i in range(3)]
        sq = max(v[i] + Rv[i] for i in range(3)) * rho / 1000
        Rq = [rnd_up(rho * (v[i] + Rv[i]) * Fr(102, 100) + sq) for i in range(3)]
    return None


def round_dyadic(x, bits=20):
    e = 0
    while x < 1:
        x *= 2
        e += 1
    return Fr(int(x * (1 << bits)), 1 << (bits + e))


def run(x0, r, T, n, verbose=True):
    t0 = time.time()
    near = lambda f: ((f.numerator << P) // f.denominator, 1)
    zero, one = (0, 0), (ONE, 0)
    y = [near(x) for x in x0] + [zero] * 3
    cols = [([one if i == c else zero for i in range(3)], [zero] * 3) for c in range(3)]
    ru = up_int(r)
    t, k, rho = Fr(0), 0, Fr(1)
    minS = None

    def box():
        out = []
        for i in range(6):
            spread = 0
            for c in range(3):
                m, e = cols[c][i // 3][i % 3]
                spread += (abs(m) + e) * ru
            out.append((y[i][0], y[i][1] + (spread >> P) + 2))
        return out

    while t < T:
        B = box()
        rho = round_dyadic(rho * Fr(5, 4))
        while (ap := apriori(B, rho)) is None:
            rho = round_dyadic(rho * Fr(9, 10))
            if rho < Fr(1, 10**9):
                raise ArithmeticError("no a priori enclosure")
        Rq, Rv, f, a, qa, va = ap
        h = min(rho / 8, T - t)
        th = h / rho
        tail = rnd_up(th ** (n + 1) / (1 - th), 300)
        w = sqrt_up(a)
        ex = exp_up(w * rho)
        Qp, _ = series(y[:3], y[3:], h, n)
        _, X = series(B[:3], B[3:], h, n, cols)
        ev = [evaluate(Qp[i], h, n, Rq[i] * tail, Rv[i] * tail) for i in range(3)]
        new = []
        for c in range(3):
            dq, dv = cols[c]
            N0 = max(max(Fr(abs(m) + e, ONE) for m, e in dq), max(Fr(abs(m) + e, ONE) for m, e in dv) / w)
            g = N0 * ex * tail
            e = [evaluate(X[c][i], h, n, g, g * w) for i in range(3)]
            new.append(([z[0] for z in e], [z[1] for z in e]))
        # collision bound on the real tube of this step
        d = [h * (va[i] + h * f[i]) for i in range(3)]
        for j, pr in enumerate(PAIRS):
            s = Fr(0)
            for i in pr:
                s += max(Fr(0), Fr(abs(B[i][0]) - B[i][1], ONE) - d[i]) ** 2
            if minS is None or s < minS:
                minS = s
        cols = new
        y = [z[0] for z in ev] + [z[1] for z in ev]
        t += h
        k += 1
        if verbose and k % 200 == 0:
            print(f"  step {k} t={float(t):.6f} {time.time() - t0:.0f}s", flush=True)
    F = y[3:]
    DF = [[cols[c][1][i] for c in range(3)] for i in range(3)]
    # approximate inverse, then exact rational Krawczyk with balls (m, r)/2^P
    M = [[Fr(DF[i][j][0], ONE) for j in range(3)] for i in range(3)]
    cof = lambda i, j: (M[(i + 1) % 3][(j + 1) % 3] * M[(i + 2) % 3][(j + 2) % 3]
                        - M[(i + 1) % 3][(j + 2) % 3] * M[(i + 2) % 3][(j + 1) % 3])
    det = sum(M[0][j] * cof(0, j) for j in range(3))
    Y = [[Fr(int(cof(j, i) / det * 2**100), 2**100) for j in range(3)] for i in range(3)]
    lo_dev, up_dev, norm = [], [], Fr(0)
    for i in range(3):
        c = sum(Y[i][j] * Fr(F[j][0], ONE) for j in range(3))
        e = sum(abs(Y[i][j]) * Fr(F[j][1], ONE) for j in range(3))
        row = Fr(0)
        for j in range(3):
            z = (1 if i == j else 0) - sum(Y[i][l] * M[l][j] for l in range(3))
            row += abs(z) + sum(abs(Y[i][l]) * Fr(DF[l][j][1], ONE) for l in range(3))
        norm = max(norm, row)
        up_dev.append(abs(c) + e + row * r)
        lo_dev.append(abs(c) - e - row * r)
    inside = all(u < r for u in up_dev)
    disjoint = any(l > r for l in lo_dev)
    fl = lambda z: f"{float(z):.6e}"
    return dict(verdict="CONTAINED" if inside else ("NO_ZERO_IN_BOX" if disjoint else "INCONCLUSIVE"),
                K_minus_x0_abs_upper=[fl(u) for u in up_dev], contraction_norm_upper=fl(norm),
                F_x0_mid=[fl(Fr(m, ONE)) for m, _ in F], F_x0_radius=[fl(Fr(e, ONE)) for _, e in F],
                DF_mid=[[float(z) for z in row] for row in M],
                DF_max_radius=fl(max(Fr(z[1], ONE) for row in DF for z in row)),
                min_S_lower=fl(minS), min_S_lower_positive=minS > 0,
                steps=k, seconds=round(time.time() - t0, 1))


def main():
    global P, ONE
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius-exp", type=int, default=20)
    ap.add_argument("--order", type=int, default=40)
    ap.add_argument("--bits", type=int, default=170)
    ap.add_argument("--shift", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    P = a.bits
    ONE = 1 << P
    with open(os.path.join(HERE, "refined_point.json")) as f:
        ref = json.load(f)
    r = Fr(1, 10**a.radius_exp)
    x0 = [Fr(s) + a.shift * r for s in ref["x0"]]
    out = dict(settings=vars(a), half_period=ref["half_period"])
    out.update(run(x0, r, Fr(ref["half_period"]), a.order))
    with open(os.path.join(HERE, a.out), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    return 0 if out["verdict"] == "CONTAINED" else 1


if __name__ == "__main__":
    sys.exit(main())
