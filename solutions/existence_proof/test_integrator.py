"""Tests of the validated integrator. Usage: test_integrator.py [name ...]  (default: all, in parallel)

kepler     planar Kepler e = 0.9, 2 revolutions: exact solution inside every step enclosure
kepler_box same with a start box: exact solutions of perturbed starts stay inside
homothetic x = y = z in the D2 system (radial Kepler problem, exact cycloid)
identities V f(y0) = f(y(t)), scaling tangent, V^T J V = J on the real orbit
full24     raw 24D four-body Taylor (no symmetry used) against the D2 enclosures, t <= 3
full24_half  same up to the brake time h
accel      exact rational check: 24D accelerations and energy = reduced formulas
fixedpoint ball primitives of independent_check.py on random rational data
broken     a sabotaged truncation bound must be caught by the kepler test
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

from flint import arb, arb_mat, ctx, fmpq

import rigorous_taylor as rt
from rigorous_taylor import D2, KEPLER, ball, integrate

HERE = os.path.dirname(os.path.abspath(__file__))


def kepler_exact(t, a, e):
    """Exact state (q, v) at time t after pericentre as Arb balls (GM = 1), at 70 digits
    so that the reference balls are far thinner than the balls under test."""
    old, ctx.dps = ctx.dps, 70
    try:
        return _kepler_exact(t, a, e)
    finally:
        ctx.dps = old


def _kepler_exact(t, a, e):
    n = 1 / (a * a.sqrt())
    M = n * arb(t)
    E = M.mid()
    for _ in range(200):
        E = (E - (E - e * E.sin() - M.mid()) / (1 - e * E.cos())).mid()
        if abs(E - e * E.sin() - M.mid()) < arb(10) ** (8 - ctx.dps):
            break
    # g(E) = E - e sin E - M is increasing with g' >= 1 - e, so |E - E*| <= |g|/(1-e)
    E = E + ball((E - e * E.sin() - M) / (1 - e))
    s, c = E.sin(), E.cos()
    b = a * (1 - e * e).sqrt()
    Ed = n / (1 - e * c)
    return [a * (c - e), b * s, -a * s * Ed, b * c * Ed]


def kepler_start(a, e):
    # pericentre: exact rational state needs (1+e)/(1-e) a square; not needed, a ball is fine
    return [a * (1 - e), arb(0), arb(0), ((1 + e) / (a * (1 - e))).sqrt()]


def run_kepler(order=40, theta=0.13, t_end=fmpq(13)):
    ctx.dps = 70
    a, e = arb(1), arb(fmpq(9, 10))
    y0 = kepler_start(a, e)
    ctx.dps = 40
    stat = dict(steps=0, inside=0, max_radius=0.0)

    def chk(s):
        ex = kepler_exact(s["t1"], a, e)
        ok = all(p.contains(x) for p, x in zip(s["point"], ex))
        stat["steps"] += 1
        stat["inside"] += ok
        stat["max_radius"] = max(stat["max_radius"], max(float(p.rad()) for p in s["point"]))
    integrate(KEPLER, y0, t_end, order, theta, variational=False, on_step=chk)
    return stat


def t_kepler():
    s = run_kepler()
    return s["inside"] == s["steps"] and s["max_radius"] < 1e-15, s


def t_broken():
    """Drop the truncation bound (order 12, radii ignore the tail): containment must fail."""
    good = run_kepler(order=12, t_end=fmpq(1))
    orig = rt.find_enclosure

    def fake(*a):
        rho, Rq, Rv, L, f = orig(*a)
        return rho, [r * arb(10) ** -30 for r in Rq], [r * arb(10) ** -30 for r in Rv], L, f
    rt.find_enclosure = fake
    try:
        bad = run_kepler(order=12, t_end=fmpq(1))
    finally:
        rt.find_enclosure = orig
    return good["inside"] == good["steps"] and bad["inside"] < bad["steps"], dict(honest=good, sabotaged=bad)


def t_kepler_box():
    ctx.dps = 70
    a, e = arb(1), arb(fmpq(1, 2))
    r = arb(fmpq(1, 10**12))
    x = kepler_start(a, e)
    # starts at pericentre with q = (rp, 0), v = (0, vp); perturb rp and vp at the box corners
    exact = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            rp, vp = x[0] + s1 * r, x[3] + s2 * r
            an = 1 / (2 / rp - vp * vp)
            exact.append((an, 1 - rp / an))
    ctx.dps = 40
    stat = dict(steps=0, inside=0, max_box_radius=0.0)

    def chk(s):
        w = s["V"] * dev
        B = [s["point"][i] + w[i, 0] for i in range(4)]
        ok = all(all(b.contains(y) for b, y in zip(B, kepler_exact(s["t1"], an, en))) for an, en in exact)
        stat["steps"] += 1
        stat["inside"] += ok
        stat["max_box_radius"] = max(stat["max_box_radius"], max(float(b.rad()) for b in B))
    box = [ball(r * (1 + arb(10) ** -20))] * 4
    dev = arb_mat(4, 1, box)
    integrate(KEPLER, x, fmpq(6), 40, 0.13, box=box, on_step=chk)
    return stat["inside"] == stat["steps"], stat


def t_homothetic():
    """x = y = z = s: s'' = -mu/s^2, mu = 2^(-5/2). From rest at s0 = 1 (apocentre):
    s = (1 + cos E)/2, t = (E + sin E) / (2 sqrt(2 mu)).  Collision at E = pi."""
    ctx.dps = 40
    mu = arb(2) ** arb(fmpq(-5, 2))
    w = 2 * (2 * mu).sqrt()
    stat = dict(steps=0, inside=0, max_radius=0.0)

    def chk(s):
        t = arb(s["t1"])
        # g(E) = E + sin E - w t is increasing on [0, pi]; enclose the root by sign change
        lo, hi = arb(0), arb.pi().mid()
        E = arb(1)
        for _ in range(200):
            E = (E - (E + E.sin() - w * t) / (1 + E.cos())).mid()
            E = E.max(lo).min(hi)
        eps = arb(10) ** -33
        assert (E - eps) + (E - eps).sin() - w * t < 0 < (E + eps) + (E + eps).sin() - w * t
        E = E + ball(eps)
        q = (1 + E.cos()) / 2
        v = -E.sin() / 2 * w / (1 + E.cos())
        P = s["point"]
        ok = all(p.overlaps(q) for p in P[:3]) and all(p.overlaps(v) for p in P[3:])
        stat["steps"] += 1
        stat["inside"] += ok
        stat["max_radius"] = max(stat["max_radius"], max(float(p.rad()) for p in P))
    # stop at s about 0.07, before the total collision
    integrate(D2, [arb(1)] * 3 + [arb(0)] * 3, fmpq(256, 100), 40, 0.13, variational=False, on_step=chk)
    stat["note"] = "overlap test, exact solution known to about 1e-32"
    return stat["inside"] == stat["steps"], stat


def refined():
    with open(os.path.join(HERE, "refined_point.json")) as f:
        r = json.load(f)
    p, q = r["half_period"].split("/")
    return [arb(s) for s in r["x0"]], fmpq(int(p), int(q))


def d2_acc(q):
    S = [sum((q[i] * q[i] for i in p), arb(0)) for p in D2.pairs]
    W = [1 / (s * s.sqrt()) for s in S]
    return [-q[i] * sum((W[j] for j in D2.of[i]), arb(0)) / 4 for i in range(3)]


def t_identities():
    ctx.dps = 40
    x, _ = refined()
    y0 = x + [arb(0)] * 3
    T1 = fmpq(9)   # beyond the close approach at t about 8.09
    r = integrate(D2, y0, T1, 40, 0.13)
    V, y = r["V"], r["point"]
    f0 = arb_mat(6, 1, y0[3:] + d2_acc(y0[:3]))
    f1 = y[3:] + d2_acc(y[:3])
    a = V * f0
    # q -> l^2 q, t -> l^3 t: tangent (2q, -v) satisfies V*(2q0,-v0) = (2q,-v) - 3 t f
    b = V * arb_mat(6, 1, [2 * q for q in y0[:3]] + [-v for v in y0[3:]])
    rhs = [2 * y[i] - 3 * arb(T1) * f1[i] for i in range(3)] + [-y[i + 3] - 3 * arb(T1) * f1[i + 3] for i in range(3)]
    J = arb_mat(6, 6, [arb(int(j == i + 3) - int(i == j + 3)) for i in range(6) for j in range(6)])
    D = V.transpose() * J * V - J
    ok1 = all(a[i, 0].overlaps(f1[i]) for i in range(6))
    ok2 = all(b[i, 0].overlaps(rhs[i]) for i in range(6))
    ok3 = all(e.contains(0) for e in D.entries())
    wid = [max(float((a[i, 0] - f1[i]).rad()) for i in range(6)),
           max(float((b[i, 0] - rhs[i]).rad()) for i in range(6)), max(float(e.rad()) for e in D.entries())]
    E0 = -sum((1 / sum((y0[i] ** 2 for i in p), arb(0)).sqrt() for p in D2.pairs), arb(0))
    E1 = 2 * sum((v * v for v in y[3:]), arb(0)) - sum(
        (1 / sum((y[i] ** 2 for i in p), arb(0)).sqrt() for p in D2.pairs), arb(0))
    ok4 = E0.overlaps(E1)
    return ok1 and ok2 and ok3 and ok4, dict(flow=ok1, scaling=ok2, symplectic=ok3, energy=ok4, ball_radii=wid,
                                            energy_value=E0.str(25), steps=r["steps"])


SIGN = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]


def t_accel():
    """Exact on rational data: r^-3 is kept symbolic through the squared distances."""
    import random
    rnd = random.Random(1)
    n_ok = 0
    for _ in range(50):
        q = [Fraction(rnd.randint(-99, 99) or 1, rnd.randint(1, 50)) for _ in range(3)]
        R = [[s[i] * q[i] for i in range(3)] for s in SIGN]
        # squared distances must be 4 S_p with p = the two coordinates whose sign differs
        ok = True
        for a in range(4):
            coef = {}
            for b in range(4):
                if a == b:
                    continue
                p = tuple(i for i in range(3) if SIGN[a][i] != SIGN[b][i])
                d2 = sum((R[a][i] - R[b][i]) ** 2 for i in range(3))
                ok &= len(p) == 2 and d2 == 4 * sum(q[i] ** 2 for i in p)
                # (r_b - r_a)/(8 S_p^{3/2}): vector coefficient of S_p^{-3/2}
                coef[p] = [(R[b][i] - R[a][i]) / 8 for i in range(3)]
            for p in D2.pairs:   # reduced: -(q_i/4) S_p^{-3/2} for i in p, times SIGN
                want = [-SIGN[a][i] * q[i] / 4 if i in p else 0 for i in range(3)]
                ok &= coef[p] == want
        n_ok += ok
    return n_ok == 50, dict(samples=50, passed=n_ok)


def taylor24(R0, V0, n):
    """Taylor coefficients of the raw 4-body problem, unit masses, all 12 coordinates."""
    from rigorous_taylor import conv
    R = [[[R0[a][i], V0[a][i]] for i in range(3)] for a in range(4)]
    pr = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    S = {p: [] for p in pr}
    W = {p: [] for p in pr}
    for k in range(n):
        acc = [[arb(0)] * 3 for _ in range(4)]
        for p in pr:
            a, b = p
            D = [[R[b][i][l] - R[a][i][l] for l in range(k + 1)] for i in range(3)]
            S[p].append(sum((conv(D[i], D[i], k) for i in range(3)), arb(0)))
            if k == 0:
                W[p].append(1 / (S[p][0] * S[p][0].sqrt()))
            else:
                W[p].append(-sum(((3 * l + 2 * (k - l)) * S[p][l] * W[p][k - l] for l in range(1, k + 1)), arb(0))
                            / (2 * k * S[p][0]))
            for i in range(3):
                g = conv(D[i], W[p], k)
                acc[a][i] += g
                acc[b][i] -= g
        for a in range(4):
            for i in range(3):
                R[a][i].append(acc[a][i] / ((k + 1) * (k + 2)))
    return R


def compare24(T1, order):
    """24D run (high-precision numerics, radii stripped, no truncation bound) compared after
    every step with the rigorous D2 enclosure. No symmetry is imposed on the 24D run."""
    x, H0 = refined()
    T1 = H0 if T1 is None else T1
    marks = []
    integrate(D2, x + [arb(0)] * 3, T1, order, 0.13, variational=False,
              on_step=lambda s: marks.append((s["t1"] - s["t0"], s["point"])))
    R = [[(s[i] * x[i]).mid() for i in range(3)] for s in SIGN]
    V = [[arb(0)] * 3 for _ in range(4)]
    worst = arb(0)
    for h, ref in marks:
        c = taylor24(R, V, order)
        H = arb(h)
        R = [[rt.horner(c[a][i], H, order).mid() for i in range(3)] for a in range(4)]
        V = [[rt.horner_d(c[a][i], H, order).mid() for i in range(3)] for a in range(4)]
        for a in range(4):
            for i in range(3):
                worst = worst.max(abs(R[a][i] - SIGN[a][i] * ref[i]).upper())
                worst = worst.max(abs(V[a][i] - SIGN[a][i] * ref[i + 3]).upper())
    vmax = max(float(abs(V[a][i]).upper()) for a in range(4) for i in range(3))
    return float(worst), dict(t_end=float(int(T1.p) / int(T1.q)), steps=len(marks),
                              max_difference=float(worst), max_speed_component_at_end_24D=vmax)


def t_full24():
    ctx.dps = 40
    w, info = compare24(fmpq(3), 40)
    return w < 1e-30, info


def t_full24_half():
    """Same up to the brake time h, through the close approach."""
    ctx.dps = 45
    w, info = compare24(None, 42)
    return w < 1e-20 and info["max_speed_component_at_end_24D"] < 1e-20, info


def t_fixedpoint():
    """independent_check.py primitives: exact results of points in the input balls stay inside."""
    import random
    import independent_check as ic
    rnd = random.Random(7)
    one, bad, n = ic.ONE, 0, 3000

    def rb(lo=-3.0):
        m = int(rnd.uniform(lo, 3) * one)
        r = rnd.choice([0, 1, rnd.randrange(1, 1 << 100)])
        return (m, r), Fraction(m + rnd.randint(-r, r), one)

    def has(b, x):
        return abs(x * one - b[0]) <= b[1]
    for _ in range(n):
        (a, xa), (b, xb), (c, xc) = rb(), rb(), rb(0.1)
        f = Fraction(rnd.randint(-999, 999), rnd.randint(1, 999))
        bad += not has(ic.mulb(a, b), xa * xb)
        bad += not has(ic.scale(*a, f), xa * f)
        bad += not has(ic.inv_ball(*c), 1 / xc)
        m, r = ic.sqrt_ball(*c)
        bad += not (Fraction(m - r, one) ** 2 <= xc <= Fraction(m + r, one) ** 2)
        k = rnd.randint(0, 6)
        A, B, ex = ic.Series(), ic.Series(), [[], []]
        for _ in range(k + 1):
            for s, e in ((A, ex[0]), (B, ex[1])):
                z, x = rb()
                s.push(*z)
                e.append(x)
        bad += not has(ic.conv(A, B, k), sum(ex[0][i] * ex[1][k - i] for i in range(k + 1)))
    return bad == 0, dict(samples=5 * n, violations=bad)


TESTS = dict(fixedpoint=t_fixedpoint, kepler=t_kepler, kepler_box=t_kepler_box, homothetic=t_homothetic, identities=t_identities,
             full24=t_full24, full24_half=t_full24_half, accel=t_accel, broken=t_broken)


def run(name):
    t0 = time.time()
    try:
        ok, info = TESTS[name]()
    except Exception as e:  # a crash is a failure, never a pass
        ok, info = False, dict(error=repr(e))
    return name, bool(ok), info, round(time.time() - t0, 1)


if __name__ == "__main__":
    names = sys.argv[1:] or list(TESTS)
    with ProcessPoolExecutor(min(8, len(names))) as ex:
        res = list(ex.map(run, names))
    for r in res:
        print("PASS" if r[1] else "FAIL", r[0], f"{r[3]}s", r[2])
    if not sys.argv[1:]:
        with open(os.path.join(HERE, "tests.json"), "w") as f:
            json.dump({r[0]: dict(passed=r[1], seconds=r[3], details=r[2]) for r in res}, f, indent=1)
    sys.exit(0 if all(r[1] for r in res) else 1)
