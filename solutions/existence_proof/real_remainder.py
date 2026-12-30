"""Third check: the classical REAL Lagrange remainder instead of the Cauchy estimate.

No complex analysis. Per step, for every start in the ball box B:
  1. real Picard inclusion on [0, h] gives a real box E that contains the solution;
  2. q(h) = sum_{k<=n} q_k h^k + q_{n+1}(y(xi)) h^(n+1), y(xi) in E, componentwise xi, and the
     (n+1)-th coefficient is evaluated in ball arithmetic over all of E;
  3. Phi_{n+1} at xi equals C_{n+1}(y(xi)) Phi(xi), with C the coefficients for a unit start
     and |Phi(xi)| bounded by Gronwall on the real step.
Shared with rigorous_taylor.py: the coefficient recurrences and the Picard inequality check.

usage: real_remainder.py [--radius 1e-20] [--dps 45] [--order 30] [--theta 0.05] --out F
       [--shift K] [--audit]
"""
import argparse
import json
import os
import sys
import time

from flint import arb, arb_mat, ctx, fmpq

import rigorous_taylor as rt
from krawczyk import HERE, dec_to_fmpq, pow10
from rigorous_taylor import D2, ball, horner, horner_d, taylor


def real_step(B, theta):
    q, v = [float(x.mid()) for x in B[:3]], [float(x.mid()) for x in B[3:]]
    h = rt.step_guess_h(rt.guess_rho(D2, q, v), theta)
    for _ in range(40):
        hf = float(int(h.p) / int(h.q))
        g = rt._guess_radii(D2, q, v, hf)
        if g:
            Rq, Rv = [arb(x) for x in g[0]], [arb(x) for x in g[1]]
            res = rt.apriori(D2, B[:3], B[3:], arb(h), Rq, Rv)
            if res:
                return h, Rq, Rv, res[0]
        h = h / 2
    raise rt.EnclosureError("no real a priori box")


def run(x0, r, T, n, theta):
    t0 = time.time()
    y = [arb(v) for v in x0] + [arb(0)] * 3
    V = arb_mat(6, 6, [arb(int(i == j)) for i in range(6) for j in range(6)])
    dev = arb_mat(6, 1, [ball(arb(r))] * 3 + [arb(0)] * 3)
    t, k, minS, worst = fmpq(0), 0, None, 0.0
    while t < T:
        w = V * dev
        B = [y[i] + w[i, 0] for i in range(6)]
        h, Rq, Rv, a = real_step(B, theta)
        last = t + h >= T
        if last:
            h = T - t                      # shorter step: the inclusion still holds
        H = arb(h)
        E = [B[i] + ball(Rq[i]) for i in range(3)] + [B[i + 3] + ball(Rv[i]) for i in range(3)]
        for p in D2.pairs:
            s = sum((E[i] * E[i] for i in p), arb(0)).lower()
            minS = s if minS is None else minS.min(s)
        qp, _ = taylor(D2, y[:3], y[3:], n)
        _, xb = taylor(D2, B[:3], B[3:], n, columns=True)
        qe, xe = taylor(D2, E[:3], E[3:], n + 1, columns=True)
        hp = H ** (n + 1)
        rem = [qe[i][n + 1] * hp for i in range(3)] + [(n + 2) * qe[i][n + 2] * hp for i in range(3)]
        worst = max(worst, max(float(x.abs_upper()) for x in rem))
        y = [horner(qp[i], H, n) for i in range(3)] + [horner_d(qp[i], H, n) for i in range(3)]
        y = [y[i] + rem[i] for i in range(6)]
        om = a.sqrt()
        e = (om * H).exp()
        G = arb_mat(6, 6, [ball(e / om if i < 3 <= j else e * om if j < 3 <= i else e)
                           for i in range(6) for j in range(6)])
        C = arb_mat(6, 6, [xe[j][i][n + 1] if i < 3 else (n + 2) * xe[j][i - 3][n + 2]
                           for i in range(6) for j in range(6)])
        A = arb_mat(6, 6, [horner(xb[j][i], H, n) if i < 3 else horner_d(xb[j][i - 3], H, n)
                           for i in range(6) for j in range(6)])
        V = (A + C * G * hp) * V
        t = T if last else t + h
        k += 1
        if k % 500 == 0:
            print(f"  step {k} t={float(int(t.p) / int(t.q)):.6f} rad={max(float(z.rad()) for z in y):.1e} "
                  f"{time.time() - t0:.0f}s", flush=True)
    F = arb_mat(3, 1, y[3:])
    DF = arb_mat(3, 3, [V[i + 3, j] for i in range(3) for j in range(3)])
    Y = arb_mat(3, 3, [z.mid() for z in arb_mat(3, 3, [z.mid() for z in DF.entries()]).inv().entries()])
    I = arb_mat(3, 3, [arb(int(i == j)) for i in range(3) for j in range(3)])
    M = I - Y * DF
    kd = M * arb_mat(3, 1, [ball(arb(r))] * 3) - Y * F
    inside = all(abs(kd[i, 0]) < r for i in range(3))
    disjoint = any(abs(kd[i, 0]) > r for i in range(3))
    return dict(verdict="CONTAINED" if inside else ("NO_ZERO_IN_BOX" if disjoint else "INCONCLUSIVE"),
                K_minus_x0_abs_upper=[kd[i, 0].abs_upper().str(6, radius=False) for i in range(3)],
                contraction_norm_upper=max(float(sum((abs(M[i, j]) for j in range(3)), arb(0)).abs_upper())
                                           for i in range(3)),
                F_x0_radius=[float(z.rad()) for z in F.entries()],
                DF_max_radius=max(float(z.rad()) for z in DF.entries()),
                min_S_lower=minS.str(12, radius=False), min_S_lower_positive=bool(minS > 0),
                largest_step_remainder=worst, steps=k, seconds=round(time.time() - t0, 1))


def audit(x0, T):
    """Attack the bounds of the main verifier on the real orbit (order 30, 45 digits)."""
    import random
    rnd = random.Random(3)
    res = {}
    # A. ball(r) must contain +-r even when r is not representable in 30 bits
    ok = True
    for _ in range(2000):
        z = arb(fmpq(rnd.randrange(1, 10**30), rnd.randrange(1, 10**30)))
        ok &= bool(ball(z).contains(z.mid())) and bool(ball(z).contains(-z.mid()))
    res["ball_constructor_encloses"] = ok
    # B. every computed Taylor coefficient obeys the claimed Cauchy / Gronwall bounds
    bad, cnt, tight, prev, sat = 0, 0, 0.0, None, []
    def cb(s):
        sat.append(s["box0"])
    rt.integrate(D2, [arb(v) for v in x0] + [arb(0)] * 3, T, 30, 0.13, variational=False, on_step=cb)
    for B in sat[::12]:
        rho, Rq, Rv, a, _ = rt.find_enclosure(D2, B[:3], B[3:])
        q, dq = taylor(D2, B[:3], B[3:], 30, columns=True)
        R, w = arb(rho), a.sqrt()
        g = (w * R).exp()
        for k in range(1, 31):
            pk = R ** k
            pairs = [(q[i][k], Rq[i]) for i in range(3)] + [((k + 1) * q[i][k + 1], Rv[i]) for i in range(3)]
            for m in range(6):
                for i in range(3):
                    pairs.append((dq[m][i][k], g if m < 3 else g / w))
                    pairs.append(((k + 1) * dq[m][i][k + 1], g * w if m < 3 else g))
            for c, bd in pairs:
                x = abs(c) * pk / bd
                cnt += 1
                bad += not x < 1
                tight = max(tight, float(x.mid()))
    res["coefficient_bounds"] = dict(checked=cnt, violations=bad, largest_ratio=tight, states=len(sat[::12]))
    # C. starts at corners/random points of the 1e-12 box end inside the published enclosure
    r = fmpq(1, 10**12)
    box = [ball(arb(r))] * 3 + [arb(0)] * 3
    big = rt.integrate(D2, [arb(v) for v in x0] + [arb(0)] * 3, T, 30, 0.13, box=box)["box"]
    miss = 0
    for n in range(8):
        s = [fmpq(rnd.choice([-1, 1]) if n < 5 else rnd.randint(-99, 99), 1 if n < 5 else 100) * r for _ in range(3)]
        e = rt.integrate(D2, [arb(x0[i] + s[i]) for i in range(3)] + [arb(0)] * 3, T, 30, 0.13,
                         variational=False)["point"]
        miss += not all(big[i].contains(e[i]) for i in range(6))
    res["box_enclosure"] = dict(starts=8, outside=miss)
    res["passed"] = ok and bad == 0 and miss == 0
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", default="1e-20")
    ap.add_argument("--dps", type=int, default=45)
    ap.add_argument("--order", type=int, default=30)
    ap.add_argument("--theta", type=float, default=0.05)
    ap.add_argument("--shift", type=int, default=0)
    ap.add_argument("--audit", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ctx.dps = a.dps
    with open(os.path.join(HERE, "refined_point.json")) as f:
        ref = json.load(f)
    r = pow10(a.radius)
    x0 = [dec_to_fmpq(s) + a.shift * r for s in ref["x0"]]
    p, q = ref["half_period"].split("/")
    T = fmpq(int(p), int(q))
    out = audit(x0, T) if a.audit else run(x0, r, T, a.order, a.theta)
    out = dict(settings=vars(a), **out)
    with open(os.path.join(HERE, a.out), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    return 0 if out.get("passed") or out.get("verdict") == "CONTAINED" else 1


if __name__ == "__main__":
    sys.exit(main())
