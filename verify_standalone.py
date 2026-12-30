"""Independent check of the brake orbits of the spatial four-body problem (Newton, G = 1).

    python verify_standalone.py             3 showcase orbits, 2 orbits with unequal masses, the 15 printed initial conditions
    python verify_standalone.py --all       all 75 orbits: 68 of the catalogue, 1 addendum, 6 points of the mass families
    python verify_standalone.py --theorem   Theorem 3 for T* = 49.56 (D4) and T* = 43.32 (D2d)
    option: --workers N (processes, default: number of processors minus 2)

Needs Python 3.9+ and mpmath. It imports no other file of this project; it only reads the orbit files, the three lists
that name them, and the tables printed in the paper. Exit code: 0 = everything passed, 1 = a check failed.
Run times on a desktop PC with 10 processes: about 8 s, 23 s and 44 s.

Method: the 24 first-order equations are integrated over the whole period [0, T] with a Taylor series of order 30 and
variable step. No symmetry is assumed and nothing is mirrored. Arithmetic: mpmath with 50 digits. The sums of products
inside a step run on integers in fixed point (value * 2**BITS, about 63 decimals), which is mpmath's own format for series
and several times faster than mpf objects. The programs behind the paper use a Taylor series in double-double arithmetic
(C++) and extrapolation of Stoermer's rule in 50 digits.

Units as in the paper: R = sum m_i m_j / |E|, V = (|E| / sum m_i)**(1/2), T_inv = T V / R (Eq. 3) and
Lambda = ln(max |multiplier|) / T_inv (Eq. 4).
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys
import time
from collections import namedtuple
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from itertools import permutations
from operator import mul
from pathlib import Path

import mpmath as mp

mp.mp.dps = 50
ORDER = 30        # of the Taylor series
TOL = 1e-36       # last two terms of the position series, relative to the distance of the closest pair
TOL_THEOREM = 1e-34  # the same for the finite differences of Theorem 3
BITS = 210        # fixed point; the smallest squared distances are 1e-8, so they keep 55 digits
ONE = 1 << BITS
DELTA = 83        # finite differences: displacement 2**-83 = 1e-25
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
dot = getattr(math, "sumprod", lambda a, b: sum(map(mul, a, b)))  # exact for integers; math.sumprod: Python 3.12
HERE = Path(__file__).resolve().parent
GATE = HERE / "solutions" / "publication_gate"
SHOWCASE = ["d2_m1_T49.56357649_d0.00012", "d2_m1_T43.32138176_d0.00023", "d2_m1_T54.83913358_d0.00006"]
UNEQUAL = ["asym_m004_10_09_08_07", "asym_m005_10_09_08_07"]
# (key, heading, limit, True = the value has to be smaller), Section 2.3 of the paper
CHECKS = [("closure_r", "|dr(T)|/R", 1e-20, True), ("closure_v", "|v(T)|/V", 1e-20, True), ("rest", "|v(T/2)|/V", 1e-22, True),
          ("energy", "dE/E", 1e-24, True), ("com", "c.o.m.", 1e-29, True), ("d_min", "d_min/R", 1e-4, False),
          ("flat", "max s3/s1", 1e-3, False), ("slow", "min |v|/V", 1e-3, False)]
PRINTED_LIMIT = 2.25e-15  # Table 3: "the speed at T/2 is at most 2.2e-15 in units of V"


def fix(x):
    return int(mp.ldexp(x, BITS))


def real(n):
    return mp.ldexp(mp.mpf(n), -BITS)


# ------------------------------------------------------------------ Taylor integrator (integers in fixed point)

Step = namedtuple("Step", "h shift u X Q x v stop")


def taylor(x, v, m, shift):
    """Series of the 12 positions and of the 6 squared distances in u = t / tau with tau = 2**-shift.

    For every pair d = r_j - r_i, q = |d|**2 and s = q**(-3/2), so that q s' = -3/2 q' s. Order by order:
    2 k q[0] s[k] = -sum_{n=1..k} (2 k + n) q[n] s[k-n]   and   (k + 1)(k + 2) x[k+2] = tau**2 sum_j m_j (d s)[k].
    """
    X = [[a, b >> shift] for a, b in zip(x, v)]
    w = [c >> 2 * shift for c in m]
    D, Q, NQ, S = [([], [], []) for _ in PAIRS], [[] for _ in PAIRS], [[] for _ in PAIRS], [[] for _ in PAIRS]
    for k in range(ORDER - 1):
        acc, half = [0] * 12, (k + 1) // 2
        for (i, j), d, q, nq, s in zip(PAIRS, D, Q, NQ, S):
            total = 0
            for c in range(3):
                a = d[c]
                a.append(X[3 * j + c][k] - X[3 * i + c][k])
                total += 2 * dot(a[:half], a[:k - half:-1]) + (0 if k % 2 else a[k // 2] ** 2)
            q.append(total >> BITS)
            nq.append(k * q[k])
            if k == 0:
                s.append((1 << 3 * BITS) // (q[0] * math.isqrt(q[0] << BITS)))
            else:
                back = s[::-1]
                s.append(-(2 * k * dot(q[1:], back) + dot(nq[1:], back)) // (2 * k * q[0]))
            back = s[::-1]
            for c in range(3):
                f = dot(d[c], back) >> BITS
                acc[3 * i + c] += w[j] * f
                acc[3 * j + c] -= w[i] * f
        for c in range(12):
            X[c].append(acc[c] // ((k + 1) * (k + 2) << BITS))
    return X, Q


def horner(c, u):
    total = c[-1]
    for a in c[-2::-1]:
        total = a + (total * u >> BITS)
    return total


def flow(m, x, v, stops, sizes=None, tol=TOL):
    """One Step after the other from t = 0 through the times `stops`. sizes: repeat the steps (h, shift, stop) of a former run."""
    t, shift, todo = 0, 0, iter(sizes or ())
    for stop in stops:
        end = False
        while not end:
            if sizes:
                h, shift, end = next(todo)
                X, Q = taylor(x, v, m, shift)
            else:
                X, Q = taylor(x, v, m, shift)
                limit = tol * math.sqrt(min(q[0] for q in Q) / ONE)
                size = [(k, max(abs(a[k]) for a in X) / ONE) for k in (ORDER - 1, ORDER)]
                h = int(math.ldexp(min((limit / a) ** (1 / k) for k, a in size if a), BITS - shift))  # odd terms vanish at rest
                end = t + h >= stop
                h = stop - t if end else h
            u = h << shift
            x, v = [horner(a, u) for a in X], [horner([k * c for k, c in enumerate(a)][1:], u) << shift for a in X]
            t += h
            yield Step(h, shift, u, X, Q, x, v, end)
            if not (sizes or end):
                shift = max(0, math.floor(BITS - math.log2(h)) - 1)  # tau = 2 h to 4 h: rounding errors grow with u**ORDER, so u < 1


# ------------------------------------------------------------------ quantities along an orbit

def energy(m, x, v):
    kinetic = sum(m[k // 3] * v[k] ** 2 for k in range(12)) >> 2 * BITS + 1
    return kinetic - sum(m[i] * m[j] // math.isqrt(sum((x[3 * j + c] - x[3 * i + c]) ** 2 for c in range(3))) for i, j in PAIRS)


def scales(m, x):
    """R and V of Eq. (2) and |E| for a start from rest."""
    E = -real(energy(m, x, [0] * 12))
    return mp.fsum(real(m[i]) * real(m[j]) for i, j in PAIRS) / E, mp.sqrt(E / real(sum(m))), E


def largest(v):
    """Largest Euclidean norm of the four 3-vectors."""
    return max(mp.sqrt(mp.fsum(real(c) ** 2 for c in v[k:k + 3])) for k in (0, 3, 6, 9))


def poly(c, u):
    total = 0.0
    for a in reversed(c):
        total = total * u + a
    return total


def minimum(f, lo, hi):
    """Smallest value of f on [lo, hi] by golden section."""
    g = (math.sqrt(5) - 1) / 2
    for _ in range(50):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        lo, hi = (lo, b) if f(a) < f(b) else (a, hi)
    return f((lo + hi) / 2)


def flatness(r, m):
    """sigma3 / sigma1 of the 4 x 3 matrix of the positions about the centre of mass (eigenvalues of its 3 x 3 Gram matrix)."""
    mean = [sum(m[i] * r[3 * i + c] for i in range(4)) / sum(m) for c in range(3)]
    p = [[r[3 * i + c] - mean[c] for i in range(4)] for c in range(3)]
    (a, d, e), (_, b, f), (_, _, c) = [[dot(p[i], p[j]) for j in range(3)] for i in range(3)]
    q = (a + b + c) / 3
    a, b, c = a - q, b - q, c - q
    s = math.sqrt((a * a + b * b + c * c + 2 * (d * d + e * e + f * f)) / 6)
    if s < 1e-12 * q:
        return 1.0
    det = (a * (b * c - f * f) - d * (d * c - f * e) + e * (d * f - b * e)) / (2 * s ** 3)
    angle = math.acos(max(-1.0, min(1.0, det))) / 3
    return math.sqrt(max(0.0, q + 2 * s * math.cos(angle + 2 * math.pi / 3)) / (q + 2 * s * math.cos(angle)))


def read_orbit(path):
    """Masses, positions and period in fixed point from the decimal strings of the file, and the smallest number of digits."""
    o = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    texts = [*o["masses_hp"], *(c for r in o["positions_hp"] for c in r), o["T_hp"]]
    if len(texts) != 17 or o.get("G", 1) != 1 or any(c != 0 for r in o["velocities"] for c in r):
        raise ValueError(f"{path}: not a start from rest with G = 1")
    digits = min(len(re.sub(r"e.*|\D", "", s.lower()).lstrip("0")) for s in texts)
    values = [fix(mp.mpf(s)) for s in texts]
    return values[:4], values[4:16], values[16], digits


def verify_orbit(path):
    """All quantities of CHECKS for one orbit file."""
    m, x0, T, digits = read_orbit(path)
    R, V, E = scales(m, x0)
    E0, mass, masses = energy(m, x0, [0] * 12), sum(m), [c / ONE for c in m]
    drift = com = steps = 0
    shortest, slow, flat, power, last, first_half = math.inf, math.inf, (0.0,), 0, None, True
    for s in flow(m, x0, [0] * 12, (T // 2, T)):
        steps += 1
        drift = max(drift, abs(energy(m, s.x, s.v) - E0))
        com = max(com, sum((sum(m[i] * s.x[3 * i + c] for i in range(4)) // mass) ** 2 for c in range(3)))
        u = s.u / ONE
        X, Q = ([[c / ONE for c in a[:18]] for a in series] for series in (s.X, s.Q))  # 0.06**18: exact in doubles
        for q in Q:
            slope = [k * c for k, c in enumerate(q)][1:]
            inside = slope[0] < 0 < poly(slope, u)
            shortest = min(shortest, q[0], poly(q, u), minimum(lambda t: poly(q, t), 0.0, u) if inside else math.inf)
        for t in (0.0, u / 4, u / 2, 3 * u / 4):
            flat = max(flat, (flatness([poly(a, t) for a in X], masses), t, u, X), key=lambda e: e[0])
        if first_half:  # inner minima of |v|: v.a changes from - to + between the starts of two steps
            before, power = power, sum(a[1] * a[2] for a in s.X)
            if before < 0 < power:
                V1, tau, u1 = last
                slow = min(slow, minimum(lambda t: math.sqrt(sum(poly(a, t) ** 2 for a in V1)), 0.0, u1) / tau)
            last = [[k * c for k, c in enumerate(a)][1:] for a in X], 2.0 ** -s.shift, u
        if s.stop and first_half:
            rest, first_half = largest(s.v), False
    _, t, u, X = flat
    flat = -minimum(lambda t: -flatness([poly(a, t) for a in X], masses), t - u / 4, t + u / 4)
    return {"T_star": T_star(T, E), "T_inv": mp.nstr(real(T) * V / R, 30), "steps": steps, "digits": digits,
            "closure_r": float(largest([a - b for a, b in zip(s.x, x0)]) / R), "closure_v": float(largest(s.v) / V), "rest": float(rest / V),
            "energy": float(real(drift) / E), "com": float(mp.ldexp(mp.sqrt(com), -BITS)), "d_min": float(mp.sqrt(shortest) / R),
            "flat": flat, "slow": slow / float(V)}


def T_star(T, E):
    return mp.nstr(real(T) * E ** mp.mpf(1.5), 30)


def verify_printed(row):
    """A row T*, x, y, z of Table 3: four unit masses at rest, E = -1. Returns E + 1 and |v(T*/2)| / V."""
    T, x, y, z = (fix(mp.mpf(s)) for s in row)
    m, r = [ONE] * 4, [x, y, z, x, -y, -z, -x, y, -z, -x, -y, z]
    _, V, E = scales(m, r)
    for s in flow(m, r, [0] * 12, (T // 2,)):
        pass
    return float(1 - E), float(largest(s.v) / V)


# ------------------------------------------------------------------ data files and printed tables

def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def manifests():
    """{name: (file, SHA-256, set)} of the 68 + 1 + 6 orbits."""
    merge = HERE / "solutions" / "catalog_merge"
    sets = {"catalogue": read(merge / "manifest_main.json")["orbits"], "addendum": [read(merge / "addendum" / "subthreshold_close_approach.json")["orbit"]],
            "family": read(GATE / "manifest_bifurcation.json")["orbits"]}
    return {o["name"]: (HERE / o["file"], o["sha256"], label) for label, orbits in sets.items() for o in orbits}


def cells(line):
    """Cells of a table row; numbers such as $3.46\\times 10^{-4}$ become 3.46e-4."""
    line = re.sub(r"\$([\d.]+)\\times 10\^\{(-?\d+)\}\$", r"\1e\2", line.strip().rstrip("\\"))
    return [c.strip() for c in line.split("&")]


def printed_tables():
    """{name: {quantity: text}} from Tables 8, 2 and 7 as printed."""
    out = {}
    for name in ("main_catalogue.tex", "addendum.tex"):
        for c in map(cells, (GATE / "tables" / name).read_text(encoding="utf-8").splitlines()):
            if c[0].startswith(r"\texttt{"):
                out[c[0][8:-1].replace(r"\_", "_")] = {"T_star": c[1], "T_inv": c[2], "d_min": c[5], "elliptic": c[6], "max_mod": c[8]}
    rows = [c for c in map(cells, (GATE / "tables" / "bifurcation.tex").read_text(encoding="utf-8").splitlines()) if c[0].startswith("$T^*")]
    families = [name for name, (_, _, label) in manifests().items() if label == "family"]  # same order as the table
    return {**out, **{name: {"T_inv": c[3], "d_min": c[5]} for name, c in zip(families, rows)}}


def printed_initial():
    """The rows of Table 3 as text."""
    rows = [cells(re.sub(r"\\,\$\^\{\\dagger\}\$", "", line)) for line in (GATE / "table_initial.tex").read_text(encoding="utf-8").splitlines()]
    return [c for c in rows if len(c) == 4 and re.fullmatch(r"\d+\.\d+", c[0])]


def agrees(value, text):
    """True if the value rounds to the printed text."""
    return abs(Decimal(str(value)) - Decimal(text)) <= Decimal("0.5000001").scaleb(Decimal(text).as_tuple().exponent)


# ------------------------------------------------------------------ Theorem 3

def reference(name):
    """(masses, r(0), T, r(T/2), step sizes) of the orbit itself."""
    m, x0, T, _ = read_orbit(manifests()[name][0])
    run = list(flow(m, x0, [0] * 12, (T // 2, T), tol=TOL_THEOREM))
    return m, x0, T, next(s for s in run if s.stop).x, [(s.h, s.shift, s.stop) for s in run]


def displaced(job):
    """Canonical states (q, p) at T/2 and T after displacing coordinate k of (q, p) by +-2**-DELTA, with given steps."""
    m, x, k, sign, sizes = job
    x, v, d = list(x), [0] * 12, sign << BITS - DELTA
    if k < 12:
        x[k] += d
    else:
        v[k - 12] += (d << BITS) // m[(k - 12) // 3]
    return [[*s.x, *(m[c // 3] * s.v[c] >> BITS for c in range(12))] for s in flow(m, x, v, (0, 0), sizes) if s.stop]


def orthonormal(vectors):
    """Gram-Schmidt, applied twice; vectors that depend on earlier ones are dropped."""
    out = []
    for w in vectors:
        for _ in range(2):
            for e in out:
                c = mp.fdot(e, w)
                w = [a - c * b for a, b in zip(w, e)]
        size = mp.sqrt(mp.fdot(w, w))
        if size > 1e-20:
            out.append([a / size for a in w])
    return out


def columns(vectors):
    return mp.matrix(vectors).T


def restrict(A, basis):
    return mp.matrix(basis) * A * columns(basis)


def norm(A):
    return mp.mnorm(A, mp.inf)


def relative(A, B):
    return float(norm(A - B) / norm(B))


def self_dual(m, x, y):
    """[(order, Q, permutation)] with Q r_i = r'_perm(i), Q orthogonal, for the rest shapes x = r(0), y = r(T/2)."""
    def body(z, i):
        return [real(c) for c in z[3 * i:3 * i + 3]]
    back, out = mp.inverse(columns([body(x, i) for i in range(3)])), []
    for perm in permutations(range(4)):
        if any(m[perm[i]] != m[i] for i in range(4)):
            continue
        Q = columns([body(y, perm[i]) for i in range(3)]) * back
        if norm(Q.T * Q - mp.eye(3)) < 1e-12:  # the fourth body follows from the centre of mass
            n, A, p = 1, Q, perm
            while p != (0, 1, 2, 3) or norm(A - mp.eye(3)) > 1e-12:
                n, A, p = n + 1, Q * A, tuple(perm[i] for i in p)
            out.append((n, Q, perm))
    return out


def reduced_space(m, x):
    """Orthonormal basis of W = N^omega / N at the rest point x: the complement of N + J N in the 24-dimensional space.

    N is spanned by 3 translations, 3 rotations and the flow direction (0, force); canonical coordinates (q, p).
    """
    r, zero = [real(c) for c in x], [mp.mpf(0)] * 12
    unit = [[mp.mpf(a == b) for a in range(24)] for b in range(24)]
    axes = [e[:3] for e in unit[:3]]
    N = [e * 4 + zero for e in axes]
    N += [sum(([e[1] * r[k + 2] - e[2] * r[k + 1], e[2] * r[k] - e[0] * r[k + 2], e[0] * r[k + 1] - e[1] * r[k]] for k in (0, 3, 6, 9)), []) + zero for e in axes]
    N += [zero + [real(m[c // 3]) * 2 * real(a[2]) for c, a in enumerate(taylor(x, [0] * 12, m, 0)[0])]]
    N += [[*n[12:], *(-c for c in n[:12])] for n in N]
    return orthonormal(N + unit)[14:]


def theorem(job):
    """Theorem 3 and Corollary 4 for one orbit: (True if they hold, text)."""
    name, (m, x0, T, x1, sizes), ends = job
    out, ok = [], True
    # half-period map P = D phi_(T/2) and monodromy matrix M = D phi_T at x(0), central differences in (q, p)
    P, M = (columns([[mp.ldexp(mp.mpf(a - b), DELTA - 1 - BITS) for a, b in zip(ends[2 * k][n], ends[2 * k + 1][n])] for k in range(24)]) for n in (0, 1))
    J, R0 = mp.matrix(24), mp.diag([1] * 12 + [-1] * 12)
    for k in range(12):
        J[k, k + 12], J[k + 12, k] = 1, -1
    W, symmetries = reduced_space(m, x0), self_dual(m, x0, x1)
    symplectic = float(norm(M.T * J * M - J) / norm(M) ** 2)
    out.append(f"{name}: {len(sizes)} steps, 48 displaced orbits, orders of the self-dual g: {sorted(g[0] for g in symmetries)}")
    out.append(f"  M^T J M = J                      relative error {symplectic:.1e}  (|M| = {float(norm(M)):.1e})")
    for _, Q, perm in (g for g in symmetries if g[0] == 4):
        S = mp.matrix(24)
        for i in range(4):
            for a in range(3):
                for b in range(3):
                    S[3 * perm[i] + a, 3 * i + b] = S[12 + 3 * perm[i] + a, 12 + 3 * i + b] = Q[a, b]
        S2, N = S * S, S.T * P
        minus, plus = (orthonormal([[(a + sign * b) / 2 for a, b in zip(w, S2 * mp.matrix(w))] for w in W]) for sign in (-1, 1))
        Mm, Nm, Rm = (restrict(A, minus) for A in (M, N, R0))
        inverse, square = mp.inverse(Nm), Nm * Nm
        errors = [relative(-square, Mm), relative(Rm * Nm * Rm.T, -inverse)]
        wrong = min(relative(square, Mm), relative(Rm * Nm * Rm.T, inverse))
        # p(M-) = (l^2 - a l + 1)^2 means e1 = 2 a and e2 = a^2 + 2
        e1, t2 = (mp.fsum(A[i, i] for i in range(A.rows)) for A in (Mm, Mm * Mm))
        errors.append(float(abs((e1 ** 2 - t2) / 2 - e1 ** 2 / 4 - 2) / max(1, abs(e1) ** 2)))
        pair = sorted(mp.eig(Mm, left=False, right=False), key=lambda z: (-round(float(abs(z)), 9), -float(z.imag)))[:2]
        errors.append(float(abs(pair[0] - pair[1]) / abs(pair[0])))
        elliptic = abs(abs(pair[0]) - 1) < 1e-10
        shown = f"exp(+-i {mp.nstr(mp.degrees(abs(mp.arg(pair[0]))), 10)} deg)" if elliptic else mp.nstr(pair[0].real, 12)
        out += [f"  g = (Q, {perm}), det Q = {int(mp.nint(mp.det(Q))):+d}, dim V- = {len(minus)}, dim V+ = {len(plus)}",
                f"    M- = -N-^2                     relative error {errors[0]:.1e}",
                f"    R0 N- R0^-1 = -N-^-1           relative error {errors[1]:.1e}  (with the other sign both fail: >= {wrong:.2f})",
                f"    p(M-) is a square              relative error {errors[2]:.1e}",
                f"    double multiplier of M         {shown}, relative split {errors[3]:.1e}"]
        ok = ok and max(errors) < 1e-15 and wrong > 0.1 and (len(minus), len(plus)) == (4, 6)
        if elliptic:  # Remark 6: both members have the same Krein sign
            Jm, form = restrict(J, minus), []
            mu, vectors = mp.eig(Nm)
            for k, z in enumerate(mu):
                if (-z * z).imag > 0:
                    v = vectors[:, k]
                    form.append(float((mp.j * (v.H * Jm * v)[0]).real / (v.H * v)[0].real))
            out.append(f"    Krein forms of its members     {form[0]:+.6f}, {form[1]:+.6f}")
            ok = ok and len(form) == 2 and form[0] * form[1] > 0
    multipliers = mp.eig(restrict(M, W), left=False, right=False)
    top, pairs = max(abs(z) for z in multipliers), sum(abs(abs(z) - 1) < 1e-10 < abs(z.imag) for z in multipliers) // 2
    R, V, _ = scales(m, x0)
    T_inv, table = real(T) * V / R, printed_tables()[name]
    out.append(f"  spectrum of M: {pairs}/5 elliptic, max|l| = {mp.nstr(top, 12)} (Table 8: {table['elliptic']}, {table['max_mod']}), "
               f"Lambda = ln(max|l|) / T_inv = {mp.nstr(mp.log(top) / T_inv, 6)}")
    ok = ok and any(g[0] == 4 for g in symmetries) and symplectic < 1e-15 and table["elliptic"] == f"{pairs}/5" and agrees(mp.nstr(top, 20), table["max_mod"])
    return ok, "\n".join([*out, "  CONFIRMED" if ok else "  NOT CONFIRMED"])


# ------------------------------------------------------------------ output

def orbit_table(names, pool):
    """Checks the orbits and compares T*, T_inv and d_min/R with the printed tables; returns the number of failures."""
    files, printed, failures, worst = manifests(), printed_tables(), 0, {}
    print(f"{'orbit':<33}{'T_inv':>13} " + " ".join(f"{head:>10}" for _, head, *_ in CHECKS) + "  steps")
    print(f"{'limit':<46} " + " ".join(f"{'<>'[not less] + f'{limit:.0e}':>10}" for *_, limit, less in CHECKS))
    for name, r in zip(names, pool.map(verify_orbit, [files[n][0] for n in names])):
        path, sha, label = files[name]
        bad = [key for key, _, limit, less in CHECKS if not (r[key] < limit if less else r[key] > limit)]
        if label == "addendum":  # the paper lists it because it misses this limit, and only this one
            bad = [] if bad == ["d_min"] else bad or ["d_min above the limit"]
        bad += [f"printed {key}" for key in ("T_star", "T_inv", "d_min") if key in printed[name] and not agrees(r[key], printed[name][key])]
        bad += ["digits"] * (r["digits"] < 32) + ["SHA-256"] * (hashlib.sha256(path.read_bytes()).hexdigest() != sha)
        failures += bool(bad)
        note = "FAILED: " + ", ".join(bad) if bad else "ok" + ", below the d_min limit as stated in the paper" * (label == "addendum")
        print(f"{name:<33}{float(r['T_inv']):>13.10f} " + " ".join(f"{r[key]:>10.4f}" if key in ("flat", "slow") else f"{r[key]:>10.2e}" for key, *_ in CHECKS).replace("inf", "  -")
              + f"  {r['steps']:>5}  {note}", flush=True)
        for key, _, _, less in CHECKS:
            if key not in worst or (r[key] > worst[key][0]) == less:
                worst[key] = r[key], name
    print("worst values")
    for key, head, limit, less in CHECKS:
        print(f"  {head:<12}{worst[key][0]:>10.4g}  {'<>'[not less]} {limit:.0e}  {worst[key][1]}")
    print(f"{len(names) - failures} of {len(names)} orbits pass. T*, T_inv, d_min/R agree with every digit printed in Tables 2, 7 and 8, "
          f"files with their SHA-256, start values have 32 digits, unless a line says FAILED.")
    return failures


def initial_table(pool):
    """Integrates the printed rows of Table 3; returns the number of failures."""
    rows, failures, worst = printed_initial(), 0, 0.0
    catalogue = {t["T_star"] for t in printed_tables().values() if "T_star" in t}
    print(f"\nTable 3 as printed (20 digits): speed at T*/2, limit {PRINTED_LIMIT:.2e} V\n{'T*':<24}{'E + 1':>10}{'|v|/V':>10}")
    for row, (excess, speed) in zip(rows, pool.map(verify_printed, rows)):
        known = any(agrees(row[0], t) for t in catalogue)
        ok = speed < PRINTED_LIMIT and abs(excess) < 1e-18 and known
        failures, worst = failures + (not ok), max(worst, speed)
        print(f"{row[0]:<24}{excess:>10.1e}{speed:>10.1e}  {'ok' if ok else 'FAILED'}{'' if known else ' (T* not in Tables 2 and 8)'}", flush=True)
    print(f"{len(rows) - failures} of {len(rows)} rows pass, largest speed {worst:.2e} V")
    return failures + (len(rows) != 15)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--all", action="store_true", help="all 75 orbits")
    mode.add_argument("--theorem", action="store_true", help="Theorem 3 on two orbits")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 1) - 2))
    args = ap.parse_args()
    start = time.perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        if args.theorem:
            names = SHOWCASE[:2]
            runs = list(pool.map(reference, names))
            jobs = [(m, x0, k, sign, sizes) for m, x0, _, _, sizes in runs for k in range(24) for sign in (1, -1)]
            ends = list(pool.map(displaced, jobs))
            failures = 0
            for ok, text in pool.map(theorem, [(n, r, ends[48 * i:48 * i + 48]) for i, (n, r) in enumerate(zip(names, runs))]):
                failures += not ok
                print(text + "\n", flush=True)
        elif args.all:
            names = list(manifests())
            failures = orbit_table(names, pool) + (len(names) != 75)
        else:
            failures = orbit_table(SHOWCASE + UNEQUAL, pool) + initial_table(pool)
    print(f"\n{'PASSED' if not failures else f'FAILED: {failures} problem(s)'}, {time.perf_counter() - start:.0f} s with {args.workers} processes")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
