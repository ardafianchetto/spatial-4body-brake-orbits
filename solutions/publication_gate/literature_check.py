"""Numerical part of the literature gate. Writes literature_check.json.

1. Moore & Nauenberg (arXiv:math/0511219), four equal masses, D2: the only published 3D periodic orbit found in the same
   symmetry class with printed initial data. Is it a brake orbit? What is its T*?
2. N.-C. Chen (arXiv:1311.4209): brake orbits of the tetrahedral (D2d) and of the 3-pyramidal (C3v) subproblem.
   Does any catalogued brake shape lie in one of these subspaces?
"""
import sys

sys.dont_write_bytecode = True
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "solutions" / "catalog_merge"), str(ROOT / "verifier")]
import audit_dedup as ad
import common

SIGNS = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
I, J = np.triu_indices(4, 1)


def rhs(t, y, m):
    r = y[:12].reshape(4, 3)
    a = np.zeros((4, 3))
    for i, j in zip(I, J):
        d = r[j] - r[i]
        f = m * d / np.linalg.norm(d) ** 3
        a[i] += f
        a[j] -= f
    return np.r_[y[12:], a.ravel()]


def full(p):
    """Printed form: x = (0, -a, a), v = (b, -c, -c); the other bodies by the D2 rotations; mass m, period 2 pi."""
    a, b, c, m = p
    return np.r_[(SIGNS * [0, -a, a]).ravel(), (SIGNS * [b, -c, -c]).ravel()], m


def moore_nauenberg():
    def closure(p):
        y, m = full(p)
        s = solve_ivp(rhs, (0, 2 * np.pi), y, args=(m,), method="DOP853", rtol=1e-12, atol=1e-13)
        return s.y[:, -1] - y

    printed = [0.69548, 0.87546, 0.31950]
    # The paper does not print the mass; r'' = -r-like scaling fixes it. Start from a scan.
    m0 = min(np.linspace(0.05, 3, 60), key=lambda m: np.linalg.norm(closure([*printed, m])))
    fit = least_squares(closure, [*printed, m0], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    y, m = full(fit.x)
    s = solve_ivp(rhs, (0, 2 * np.pi), y, args=(m,), method="DOP853", rtol=1e-12, atol=1e-13, dense_output=True)
    Y = s.sol(np.linspace(0, 2 * np.pi, 20001))
    speed = np.sqrt((Y[12:] ** 2).reshape(4, 3, -1).sum(axis=1))
    r = Y[:12].reshape(4, 3, -1)
    v2 = (y[12:] ** 2).sum()
    U = sum(1 / np.linalg.norm(y[3 * i:3 * i + 3] - y[3 * j:3 * j + 3]) for i, j in zip(I, J))
    E = 0.5 * m * v2 - m * m * U
    T_inv = 2 * np.pi * abs(E) ** 1.5 / (np.sqrt(4 * m) * 6 * m * m)
    dmin = min(np.linalg.norm(r[i] - r[j], axis=0).min() for i, j in zip(I, J))
    return {"printed_a_b_c": printed, "fitted_a_b_c_mass": fit.x.tolist(), "closure_norm": float(np.linalg.norm(fit.fun)),
            "T_inv": T_inv, "T_star_unit_masses": 12 * T_inv, "min_speed_over_rms": float(speed.min() / np.sqrt((speed ** 2).mean())),
            "d_min_over_R": float(dmin / (6 * m * m / abs(E))), "is_brake_orbit": bool(speed.max(axis=0).min() < 1e-6)}


def c3v_and_d2d(masses, x):
    """Smallest residual of an improper S4 / a threefold rotation among the self-maps of a brake shape."""
    best = {"S4": np.inf, "C3": np.inf}
    for res, perm, Q in common.operations(masses, x, x):
        for cycle, key, det in ((4, "S4", -1), (3, "C3", 1)):
            p, k = list(perm), 1
            q = p
            while q != [0, 1, 2, 3] and k < 13:
                q, k = [p[i] for i in q], k + 1
            if k == cycle and np.sign(np.linalg.det(Q)) == det:
                best[key] = min(best[key], res)
    return best


if __name__ == "__main__":
    mn = moore_nauenberg()
    print(json.dumps(mn, indent=1))
    reg = {r["name"]: r for r in common.read(ROOT / "solutions/catalog_merge/data/registry.json")}
    names = [o["name"] for o in common.read(ROOT / "solutions/catalog_merge/manifest_main.json")["orbits"]] + [common.SUB]
    rows = []
    for n in names:
        r = reg[n]
        ends = [c3v_and_d2d(r["orbit"]["masses"], e) for e in r["ends"]]
        rows.append({"name": n, "T_star": r["report"]["T_star"], "T_inv": r["report"]["T_inv"],
                     "S4_residual": min(e["S4"] for e in ends), "C3_residual": min(e["C3"] for e in ends)})
    s4, c3 = min(rows, key=lambda r: r["S4_residual"]), min(rows, key=lambda r: r["C3_residual"])
    near = min(rows, key=lambda r: abs(r["T_inv"] / mn["T_inv"] - 1))
    out = {"moore_nauenberg_m1": mn, "nearest_T_inv_in_catalogue": near, "orbits": rows,
           "closest_to_tetrahedral_subproblem": s4, "closest_to_pyramidal_subproblem": c3}
    (HERE / "literature_check.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    print("closest to D2d:", s4, "\nclosest to C3v:", c3, "\nnearest T_inv:", near)
