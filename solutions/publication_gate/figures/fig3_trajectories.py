"""fig3_trajectories.json: the half period [0, T/2] of the three D2 orbits of figure 3, in units of R = sum m_i m_j / |E|.

Integrated with the unchanged 50-digit integrator of verifier/verify_hp.py from the 32-digit initial conditions of the
judged files. Nodes: every accepted step plus 600 equally spaced times; the curve is a cubic Hermite spline through
positions and velocities. The second half retraces the same path backwards, because the orbit is at rest at T/2.
Run with the project venv (mpmath, scipy).
"""
import sys

sys.dont_write_bytecode = True
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "verifier"))
import mpmath as mp
import numpy as np
import verify_hp as hp

MERGE = ROOT / "solutions" / "catalog_merge"
GRID = 600


def trajectory(entry):
    orbit = json.loads((ROOT / entry["file"]).read_text(encoding="utf-8-sig"))
    m, x0, T = hp.parse_hp(orbit)
    v0 = [mp.mpf(0)] * 12
    R = mp.fsum(m[i] * m[j] for i, j in hp.PAIRS) / abs(hp.energy(m, x0, v0))
    V = mp.sqrt(abs(hp.energy(m, x0, v0)) / mp.fsum(m))
    nodes = [(mp.mpf(0), x0, v0, hp.accelerations(x0, m))]
    states = hp.integrate(m, x0, v0, [T / 2 * k / GRID for k in range(1, GRID + 1)], lambda *n: nodes.append(n))
    t, position, _ = hp.curves(nodes)
    s = hp.substeps(t)
    x = position(s) / float(R)
    d = hp.pair_minimum(x)
    return {"name": entry["name"], "file": entry["file"], "R": float(R), "d_min_norm_curve": float(d.min()), "d_min_norm_judge": entry["d_min_norm"],
            "brake_err_T_half": float(hp.max_norm(states[-1][1]) / V), "nodes": len(nodes),
            "t_over_T": (s / float(T)).tolist(), "positions_over_R": x.reshape(-1, 4, 3).tolist()}


if __name__ == "__main__":
    main_ = {o["name"]: o for o in json.loads((MERGE / "manifest_main.json").read_text(encoding="utf-8"))["orbits"]}
    entries = [main_["d2_m1_T49.56357649_d0.00012"], main_["d2_m1_T43.32138176_d0.00023"],
               json.loads((MERGE / "addendum" / "subthreshold_close_approach.json").read_text(encoding="utf-8"))["orbit"]]
    with ProcessPoolExecutor(3) as pool:
        out = list(pool.map(trajectory, entries))
    (HERE / "fig3_trajectories.json").write_text(json.dumps(out) + "\n", encoding="utf-8")
    for o in out:
        print(o["name"], len(o["t_over_T"]), "points,", o["nodes"], f"nodes, |v(T/2)|/V {o['brake_err_T_half']:.1e}, d_min curve {o['d_min_norm_curve']:.6e} judge {o['d_min_norm_judge']:.6e}")
