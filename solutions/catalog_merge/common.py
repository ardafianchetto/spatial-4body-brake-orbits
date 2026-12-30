"""Shared helpers of the merge and symmetry audit. Reads the repository, writes only below this folder."""
import sys

sys.dont_write_bytecode = True
import itertools
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCAN = ROOT / "solutions" / "d2_scan_1024"
sys.path[:0] = [str(ROOT / "verifier"), str(SCAN)]
import audit_dedup as ad
import catalog

SUB = "d2_m1_T54.83913358_d0.00006"
T32 = "c2_m1_T32.89681623_d0.00254"
SYM_TOL = 1e-6  # |R Q - R_perm|_F of shapes with |R|_F = 1; the gap to the next residual is reported


def read(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def write(name, data):
    p = HERE / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(catalog.dumps(json.loads(json.dumps(data, default=float))) + "\n", encoding="utf-8")


def operations(masses, x, y):
    """[(residual, permutation, Q)] for all 24 mass-preserving permutations: y[perm] = x Q as weighted shapes."""
    m = np.asarray(masses, float) / np.sum(masses)
    A, B = ad.normalized_shape(m, x), ad.normalized_shape(m, y)
    out = []
    for p in itertools.permutations(range(4)):
        p = list(p)
        if np.abs(m[p] - m).max() > 1e-12:
            continue
        U, _, Vt = np.linalg.svd(A.T @ B[p])
        Q = U @ Vt
        out.append((float(np.linalg.norm(A @ Q - B[p])), p, Q))
    return sorted(out, key=lambda o: o[0])


def order_of(Q):
    P = np.eye(3)
    for k in range(1, 13):
        P = P @ Q
        if np.abs(P - np.eye(3)).max() < 1e-4:
            return k
    return 0


def point_group(Qs):
    """Schoenflies symbol of a small list of orthogonal matrices (a closed group), abelian or not."""
    n, proper = len(Qs), sum(np.linalg.det(Q) > 0 for Q in Qs)
    orders = sorted(order_of(Q) for Q in Qs)
    inv = any(np.abs(Q + np.eye(3)).max() < 1e-4 for Q in Qs)
    abelian = all(np.abs(a @ b - b @ a).max() < 1e-4 for a in Qs for b in Qs)
    closed = all(min(np.abs(a @ b - c).max() for c in Qs) < 1e-4 for a in Qs for b in Qs)
    top = max(orders)
    if not closed:
        name = "NOT CLOSED"
    elif n == 1:
        name = "C1"
    elif n == 2:
        name = "C2" if proper == 2 else "Ci" if inv else "Cs"
    elif n == 3:
        name = "C3"
    elif n == 4:
        name = (("C4" if top == 4 else "D2") if proper == 4 else
                "S4" if top == 4 else "C2h" if inv else "C2v")
    elif n == 6:
        name = "D3" if proper == 6 else "C3v" if not inv else "S6"
    elif n == 8:
        name = (("D4" if not abelian else "C4xZ2") if proper == 8 else
                "D2h" if inv and top == 2 else "D2d" if not abelian and any(
                    order_of(Q) == 4 and np.linalg.det(Q) < 0 for Q in Qs) else
                "C4v" if not abelian else "C4h")
    else:
        name = f"order {n}"
    return name, abelian


def symmetry(masses, x0, x1):
    """Spatial group of the orbit and its extension by the T/2 shift, from both brake shapes."""
    s0, s1, half = operations(masses, x0, x0), operations(masses, x1, x1), operations(masses, x0, x1)
    good = [o for o in s0 if o[0] < SYM_TOL]
    good1 = [o for o in s1 if o[0] < SYM_TOL]
    shift = [o for o in half if o[0] < SYM_TOL]
    H = [o[2] for o in good]
    G, abelian = point_group(H + [o[2] for o in shift]) if shift else (point_group(H)[0], point_group(H)[1])
    bad = [o[0] for o in s0 + s1 if o[0] >= SYM_TOL]
    return {"spatial": point_group(H)[0], "order": len(H), "spatial_at_half": point_group([o[2] for o in good1])[0],
            "half_shift": bool(shift), "space_time": G if shift else None, "space_time_abelian": abelian if shift else None,
            "shift_orders": sorted(order_of(o[2]) for o in shift),
            "shift_det": sorted({round(float(np.linalg.det(o[2]))) for o in shift}),
            "largest_accepted": max(o[0] for o in good + good1 + shift),
            "smallest_rejected": min(bad, default=None), "half_distance": half[0][0],
            "H": [[o[1], o[2].tolist()] for o in good], "g": [[o[1], o[2].tolist()] for o in shift]}
