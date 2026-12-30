"""Interval Newton (Krawczyk) test for F(x) = velocity at t = h, start at rest at x.

K(X) = x0 - Y F(x0) + (I - Y DF(X)) (X - x0),  X = x0 + [-r, r]^3.
K(X) in int X  =>  F has exactly one zero in X, and DF is regular on X.

usage: krawczyk.py --radius 1e-60 --dps 90 --order 90 --theta 0.13 --out name.json
       [--shift K]   centre moved by K radii in every coordinate (negative control)
"""
import argparse
import json
import os
import sys
import time

from flint import arb, arb_mat, ctx, fmpq

from rigorous_taylor import D2, EnclosureError, ball, integrate

HERE = os.path.dirname(os.path.abspath(__file__))


def dec_to_fmpq(s):
    neg = s.startswith("-")
    a, _, b = s.lstrip("-").partition(".")
    v = fmpq(int(a + b), 10 ** len(b))
    return -v if neg else v


def pow10(s):
    """'1e-60' or '3e-9' -> exact fmpq."""
    m, _, e = s.lower().partition("e")
    e = int(e or 0)
    v = dec_to_fmpq(m)
    return v * 10**e if e >= 0 else v / fmpq(10 ** (-e))


class Monitor:
    """Per-step certificates that hold for EVERY start point in X."""

    def __init__(self, progress):
        self.t0 = time.time()
        self.progress = progress
        self.velocity_ok = True      # some velocity component != 0 on (0, h) for a zero of F
        self.bad_steps = []
        self.first_h = None
        self.last_h = None

    def __call__(self, s):
        # acceleration sign on the tube: q_i'' = -q_i * positive, so q_i of one sign suffices
        acc_nonzero = any((q > 0) or (q < 0) for q in s["tube_q"])
        vel_nonzero = any((v > 0) or (v < 0) for v in s["tube_v"])
        # monotone v_i: nonzero on the whole step if it moves away from 0 after t0, or
        # towards 0 but has not reached it at t1
        for i in range(3):
            q, v0, v1 = s["tube_q"][i], s["box0"][i + 3], s["box1"][i + 3]
            if q > 0 and (v0 < 0 or v1 > 0) or q < 0 and (v0 > 0 or v1 < 0):
                vel_nonzero = True
        if s["k"] == 0:
            ok = acc_nonzero         # v(0) = 0, v_i' keeps one sign -> v_i != 0 on (0, t1]
        elif s["last"]:
            ok = vel_nonzero or acc_nonzero  # at a zero of F: v(h) = 0 -> v_i != 0 on [t0, h)
        else:
            ok = vel_nonzero
        if not ok:
            self.velocity_ok = False
            self.bad_steps.append(s["k"])
        if self.progress and s["k"] % 200 == 0:
            print(f"  step {s['k']} t={float(int(s['t1'].p) / int(s['t1'].q)):.6f} "
                  f"{time.time() - self.t0:.0f}s", flush=True)


def krawczyk(x0, r, half_period, order, theta, progress=False):
    """x0: 3 fmpq, r: fmpq. Returns a JSON-able dict. Raises EnclosureError."""
    X0 = [arb(v) for v in x0]
    rb = arb(r)
    box = [ball(rb)] * 3 + [arb(0)] * 3
    mon = Monitor(progress)
    res = integrate(D2, X0 + [arb(0)] * 3, half_period, order, theta, box=box, on_step=mon)
    F = arb_mat(3, 1, res["point"][3:])
    DF = arb_mat(3, 3, [res["V"][i + 3, j] for i in range(3) for j in range(3)])
    mid = arb_mat(3, 3, [e.mid() for e in DF.entries()])
    Y = arb_mat(3, 3, [e.mid() for e in mid.inv().entries()])   # any exact matrix is allowed
    eye = arb_mat(3, 3, [arb(int(i == j)) for i in range(3) for j in range(3)])
    C = eye - Y * DF
    dev = arb_mat(3, 1, [ball(rb)] * 3)
    kd = C * dev - Y * F                                        # K(X) - x0
    inside = all(abs(kd[i, 0]) < r for i in range(3))
    disjoint = any(abs(kd[i, 0]) > r for i in range(3))         # then X holds no zero
    Fbox = res["box"][3:]
    f_excludes = any((f > 0) or (f < 0) for f in Fbox)
    qh = res["box"][:3]
    moved = any(not qh[i].overlaps(X0[i] + ball(rb)) for i in range(3))
    up = lambda a: a.abs_upper().str(6, radius=False)
    det = DF.det()
    s = res["min_S"]
    return dict(
        verdict="CONTAINED" if inside else ("NO_ZERO_IN_BOX" if disjoint or f_excludes else "INCONCLUSIVE"),
        krawczyk_contained_in_interior=bool(inside),
        krawczyk_disjoint_from_box=bool(disjoint),
        F_of_box_excludes_zero=bool(f_excludes),
        K_minus_x0_abs_upper=[up(kd[i, 0]) for i in range(3)],
        contraction_norm_upper=up(max((sum((abs(C[i, j]) for j in range(3)), arb(0)) for i in range(3)),
                                      key=lambda a: float(a.abs_upper()))),
        F_x0=[f.str(8) for f in F.entries()],
        F_x0_radius=[float(f.rad()) for f in F.entries()],
        DF=[[DF[i, j].str(25) for j in range(3)] for i in range(3)],
        DF_max_radius=max(float(e.rad()) for e in DF.entries()),
        det_DF=det.str(20), det_DF_nonzero=bool((det > 0) or (det < 0)),
        min_S_lower={k: s[j].str(25, radius=False) for j, k in enumerate(["x2+y2", "x2+z2", "y2+z2"])},
        min_S_lower_positive=all(bool(v > 0) for v in s),
        min_distance_lower=[(2 * v.sqrt()).lower().str(15, radius=False) for v in s],
        xyz_nonzero_on_box=all(bool(abs(X0[i]) > r) for i in range(3)),
        velocity_nonzero_inside_half_period=mon.velocity_ok, velocity_bad_steps=mon.bad_steps[:20],
        position_at_h_disjoint_from_X=bool(moved),
        position_at_h=[q.str(30) for q in qh],
        steps=res["steps"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", default="1e-60")
    ap.add_argument("--dps", type=int, default=90)
    ap.add_argument("--order", type=int, default=90)
    ap.add_argument("--theta", type=float, default=0.13)
    ap.add_argument("--shift", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ctx.dps = a.dps
    with open(os.path.join(HERE, "refined_point.json")) as f:
        ref = json.load(f)
    r = pow10(a.radius)
    x0 = [dec_to_fmpq(s) + a.shift * r for s in ref["x0"]]
    p, q = ref["half_period"].split("/")
    H = fmpq(int(p), int(q))
    t0 = time.time()
    head = dict(settings=vars(a), half_period=ref["half_period"], center=[str(v) for v in x0],
                center_decimal=ref["x0"] if a.shift == 0 else None)
    try:
        out = krawczyk(x0, r, H, a.order, a.theta, progress=True)
    except EnclosureError as e:
        out = dict(verdict="INCONCLUSIVE", error=str(e))
    out = {**head, **out, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(HERE, a.out), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    return 0 if out["verdict"] == "CONTAINED" else 1


if __name__ == "__main__":
    sys.exit(main())
