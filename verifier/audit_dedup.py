"""Duplicate audit of brake orbits under S4 x O(3) x {t = 0, t = T/2}.

CLI:  python verifier/audit_dedup.py <certified.json | orbit_hp.json ...> [--out DIR]

A brake configuration determines its orbit completely, so two orbits are the same (or one covers
the other k times) exactly if one of their brake shapes agrees. Every shape is centred, weighted
R_i = sqrt(m_i) r_i and scaled to |R|_F = 1. The distance is min |R1 Q - R2|_F over all orthogonal
Q (reflections included, SVD Procrustes), all permutations that preserve the mass ratios and both
brake points of either orbit. No period filter is applied. Orbits whose masses differ by more than
a permutation and a common factor cannot be compared; such pairs are counted, not hidden.
Exit: 0 = all orbits distinct, 1 = duplicates or multiple covers found, 2 = unusable input.
"""
import argparse
import itertools
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

import catalog
import verify as vf
import verify_hp as hp

SAME_SHAPE = 1e-5
MULTIPLES, RATIO_TOL = (2, 3, 4), 1e-3
PERMUTATIONS = np.array(list(itertools.permutations(range(4))))


def normalized_shape(m, x):
    m, r = np.asarray(m, float), np.asarray(x, float).reshape(4, 3)
    R = np.sqrt(m)[:, None] * (r - m @ r / m.sum())
    return R / np.linalg.norm(R)


def shape_distance(m1, x1, m2, x2):
    """min |R1 Q - R2|_F; inf if no permutation maps the masses onto each other."""
    a, b = (np.asarray(m, float) / np.sum(m) for m in (m1, m2))
    allowed = PERMUTATIONS[np.abs(b[PERMUTATIONS] - a).max(axis=1) < 1e-14]
    if not len(allowed):
        return np.inf
    R1, R2 = normalized_shape(m1, x1), normalized_shape(m2, x2)[allowed]
    U, _, Vt = np.linalg.svd(R1.T @ R2)
    # The residual itself, not sqrt(2 - 2 sum s): that would stop at sqrt(eps).
    return float(np.linalg.norm(R1 @ (U @ Vt) - R2, axis=(1, 2)).min())


def orbit_distance(a, b):
    """(distance, brake point of a, brake point of b), brake points 0 = t 0 and 1 = t T/2."""
    ma, mb = a["orbit"]["masses"], b["orbit"]["masses"]
    return min((shape_distance(ma, a["ends"][i], mb, b["ends"][j]), i, j) for i in (0, 1) for j in (0, 1))


def record_of(orbit, name=None):
    """Audit record of an orbit with *_hp fields; the brake point at T/2 is integrated in 50 digits."""
    m, x, T = hp.parse_hp(orbit)
    (x_half, v_half), = hp.integrate(m, x, [mp.mpf(0)] * 12, [T / 2], lambda *_: None)
    E = hp.energy(m, x, [mp.mpf(0)] * 12)
    V = mp.sqrt(abs(E) / mp.fsum(m))
    if hp.max_norm(v_half) / V >= hp.BRAKE_TOL:
        raise ValueError("no brake point at T/2")
    masses = [float(c) for c in m]
    return {"name": name or str(orbit.get("name", "")),
            "report": {"T_inv": vf.invariant_period(np.array(masses), float(E), float(T))},
            "orbit": {"G": 1.0, "masses": masses, "T": float(T), "velocities": np.zeros((4, 3)).tolist()},
            "ends": [np.array([float(c) for c in y]).reshape(4, 3).tolist() for y in (x, x_half)]}


def audit(records):
    """Distance matrix and everything that would reduce the number of orbits."""
    n = len(records)
    T = [r["report"]["T_inv"] for r in records]
    names = [r["name"] for r in records]
    matrix = np.zeros((n, n))
    same, ratios, distinct = [], [], []
    for i in range(n):
        for j in range(i):
            d, ei, ej = orbit_distance(records[i], records[j])
            matrix[i, j] = matrix[j, i] = d
            ratio = max(T[i], T[j]) / min(T[i], T[j])
            pair = {"a": names[j], "b": names[i], "distance": d if np.isfinite(d) else None,
                    "brake_points": [("0", "T/2")[ej], ("0", "T/2")[ei]], "T_inv_ratio": ratio,
                    "T_inv_diff": abs(T[i] - T[j])}
            if d < SAME_SHAPE:
                # Only an integer ratio is possible here; anything else would be a contradiction.
                k = round(ratio)
                pair["kind"] = ("inconsistent period" if abs(ratio - k) > RATIO_TOL
                                else "duplicate" if k == 1 else f"{k}-fold cover")
                same.append(pair)
            elif np.isfinite(d):
                distinct.append(pair)
            if min(abs(ratio - k) for k in MULTIPLES) < RATIO_TOL:
                ratios.append(pair)
    removed = {p["b"] if T[names.index(p["b"])] >= T[names.index(p["a"])] else p["a"] for p in same}
    own = [shape_distance(r["orbit"]["masses"], r["ends"][0], r["orbit"]["masses"], r["ends"][1]) for r in records]
    return {"orbits": n, "pairs": n * (n - 1) // 2, "comparable_pairs": len(same) + len(distinct),
            "unique": n - len(removed), "removed": sorted(removed), "shape_matches": same,
            "integer_period_ratios": ratios, "T_inv_range": [min(T), max(T)],
            "closest_distinct": sorted(distinct, key=lambda p: p["distance"])[:5],
            "equal_brake_shapes": [names[i] for i in range(n) if own[i] < SAME_SHAPE],
            "names": names, "matrix": [[x if np.isfinite(x) else None for x in row] for row in matrix.tolist()]}


def load(paths):
    records = []
    for path in paths:
        data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        records += data if isinstance(data, list) else [record_of(data, Path(path).stem)]
    return records


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("sources", nargs="+", type=Path)
    ap.add_argument("--out", type=Path, help="directory of dedup.json (default: next to the first source)")
    args = ap.parse_args(argv)
    try:
        result = audit(load(args.sources))
    except (OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    out = args.out or args.sources[0].parent
    (out / "dedup.json").write_text(catalog.dumps(result) + "\n", encoding="utf-8")
    for key in ("orbits", "pairs", "comparable_pairs", "unique", "removed", "T_inv_range", "equal_brake_shapes"):
        print(f"{key:>20} : {result[key]}")
    for key in ("shape_matches", "integer_period_ratios", "closest_distinct"):
        print(f"{key:>20} : {len(result[key])}")
        for p in result[key]:
            print(f"{'':>23}{p['a']} [{p['brake_points'][0]}] ~ {p['b']} [{p['brake_points'][1]}]"
                  f"  d = {p['distance']}  T_inv ratio = {p['T_inv_ratio']:.9f}  {p.get('kind', '')}")
    return 1 if result["removed"] else 0


if __name__ == "__main__":
    sys.exit(main())
