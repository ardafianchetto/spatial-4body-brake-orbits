"""Step 1, NON-rigorous: Newton refinement of the start point for a fixed rational h."""
import json
import os
import sys
import time

from flint import arb, arb_mat, ctx, fmpq

from rigorous_taylor import D2, integrate

HERE = os.path.dirname(os.path.abspath(__file__))
HALF_PERIOD = fmpq(16663330920358630335, 10**18)  # T/2, all 20 digits of the table
START = ["2.4700331072357360392", "2.4535515928432466701", "1.3465014916585088526"]
DIGITS = 90


def main():
    """Two Newton steps at 45 digits (point + derivative), then chord steps with that
    derivative at 115 digits (point only). The stopping test is the size of dx."""
    t0 = time.time()
    x = [arb(s).mid() for s in START]
    hist = []
    J = None
    for it in range(9):
        full = it < 2
        ctx.dps = 45 if full else 115
        r = integrate(D2, x + [arb(0)] * 3, HALF_PERIOD, 45 if full else 110, 0.13,
                      rigorous=False, variational=full)
        F = r["point"][3:]
        if full:
            J = arb_mat(3, 3, [r["V"][i + 3, j] for i in range(3) for j in range(3)])
        dx = J.solve(arb_mat(3, 1, F))
        x = [(x[i] - dx[i, 0]).mid() for i in range(3)]
        nf = max(abs(float(f)) for f in F)
        nd = max(abs(float(dx[i, 0])) for i in range(3))
        hist.append(dict(iteration=it, kind="newton" if full else "chord", F_inf=nf, dx_inf=nd,
                         steps=r["steps"]))
        print(f"it {it} |F|={nf:.3e} |dx|={nd:.3e} steps={r['steps']} {time.time()-t0:.1f}s", flush=True)
        if nd < 1e-92:
            break
    Jinv = J.inv()
    norm = lambda M: max(sum(abs(float(M[i, j])) for j in range(3)) for i in range(3))
    import mpmath
    sv = mpmath.svd_r(mpmath.matrix([[float(J[i, j]) for j in range(3)] for i in range(3)]), compute_uv=False)
    q = [(v * arb(10) ** DIGITS + arb(0.5)).floor().unique_fmpz() for v in x]
    dec = [str(int(n) // 10**DIGITS) + "." + str(int(n) % 10**DIGITS).zfill(DIGITS) for n in q]
    out = dict(status="numerical, not rigorous", half_period=str(HALF_PERIOD), x0=dec, history=hist,
               det_DF=float(J.det()), cond_inf=norm(J) * norm(Jinv), singular_values=[float(s) for s in sv],
               DF=[[float(J[i, j]) for j in range(3)] for i in range(3)],
               position_at_h=[r["point"][i].str(40, radius=False) for i in range(3)],
               min_S=[float(s) for s in r["min_S"]], seconds=time.time() - t0)
    with open(os.path.join(HERE, "refined_point.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    sys.exit(main())
