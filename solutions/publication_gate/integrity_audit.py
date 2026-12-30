"""Audit of the 68 + 1 orbits before the paper: primitive, distinct under O(3) x S_4, three-dimensional, chiral or not.

CLI:  python integrity_audit.py [--workers 10]      (about 2 min; exit 1 = something found)
Writes catalog_integrity_audit.json, chirality_audit.json and macros_chirality.tex next to this file.

Every orbit is integrated again from its 32-digit data over [0, T/2] with the unchanged 50-digit integrator of
verifier/verify_hp.py. Lengths are in units of R = sum m_i m_j / |E|, speeds in units of V = sqrt(|E| / M).
primitive  |v| (norm of the 12 velocities) has no zero between its first and its last maximum in (0, T/2). A hidden
           shorter period T/k would put a rest point there. The trivial zeros at 0 and T/2 are thereby left out.
distinct   smallest |R1 Q - R2|_F of the mass-weighted shapes with |R|_F = 1, over all mass-preserving permutations and the
           four combinations of brake points, separately for det Q = +1 and det Q = -1.
3D         s(t) = sigma3 / sigma1 of the 4 x 3 matrix of positions about the centre of mass at one instant; coplanar
           instants are the sign changes of the signed volume of the tetrahedron.
chirality  (a) symmetry group: every g = (Q, perm) that maps x(0) to x(0) or to x(T/2), Q by Procrustes, then confirmed on
               the whole orbit, g x(t) = x(t) or g x(t) = x(T/2 - t) at 15 inner times; achiral if one has det Q = -1.
           (b) no rotation is computed: the six mutual distances of x(0), x(T/2) agree after a permutation while the signed
               volume changes its sign.
"""
import sys

sys.dont_write_bytecode = True
import argparse
import itertools
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "verifier"), str(HERE.parent / "catalog_merge")]
import mpmath as mp
import numpy as np
import verify as vf
import verify_hp as hp
from common import SYM_TOL, order_of, point_group

SAME_SHAPE = 1e-5          # as in verifier/audit_dedup.py
STOPS = 16                 # inner times k T/32, k = 1 .. 15, hit exactly by the integrator
IMPROPER = ("Cs", "Ci", "C2v", "C2h", "S4", "D2d", "D2h", "C4v", "C4h", "C3v", "S6")
ACHIRAL_ORDER = ("C2v", "C2h", "S4", "D2d")


def read(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def perms(ma, mb):
    a, b = np.asarray(ma) / np.sum(ma), np.asarray(mb) / np.sum(mb)
    return [list(p) for p in itertools.permutations(range(4)) if np.abs(b[list(p)] - a).max() < 1e-12]


def shape(m, x):
    """Mass-weighted, centred, norm 1."""
    m, r = np.asarray(m), np.asarray(x).reshape(4, 3)
    s = np.sqrt(m)[:, None] * (r - m @ r / m.sum())
    return s / np.linalg.norm(s)


def best(A, B, det):
    """(residual, Q) of min |A Q - B| over orthogonal Q with the given determinant."""
    U, _, Vt = np.linalg.svd(A.T @ B)
    Q = U @ np.diag([1, 1, det * np.sign(np.linalg.det(U @ Vt))]) @ Vt
    return float(np.linalg.norm(A @ Q - B)), Q


def volume(r):
    """Signed volume of the tetrahedron, positions (..., 4, 3)."""
    a, b, c = (r[..., k, :] - r[..., 0, :] for k in (1, 2, 3))
    return (a * np.cross(b, c)).sum(axis=-1) / 6


def distances(x):
    r = np.asarray(x).reshape(4, 3)
    return np.linalg.norm(r[:, None] - r[None], axis=2)


def one(o):
    m, x0, T = hp.parse_hp(read(ROOT / o["file"]))
    v0 = [mp.mpf(0)] * 12
    E = abs(hp.energy(m, x0, v0))
    R, V = float(mp.fsum(m[i] * m[j] for i, j in hp.PAIRS) / E), float(mp.sqrt(E / mp.fsum(m)))
    nodes = [(mp.mpf(0), x0, v0, hp.accelerations(x0, m))]
    states = hp.integrate(m, x0, v0, [T / 2 * k / STOPS for k in range(1, STOPS + 1)], lambda *n: nodes.append(n))
    masses = np.array([float(c) for c in m])
    at = np.array([[float(c) for c in x] for x in [x0, *(s[0] for s in states)]]).reshape(-1, 4, 3) / R  # t = k T/32
    ends = at[0], at[-1]

    # primitive: inner minima of the speed
    t, position, velocity = hp.curves(nodes)
    s = np.unique(np.concatenate([hp.substeps(t), np.linspace(0, t[-1], 20001)]))
    s = s[np.append(True, np.diff(s) > 1e-12 * t[-1])]  # both sets hold the times k T/32, up to one ulp apart: such twins give false minima
    speed = lambda u: np.linalg.norm(velocity(u), axis=-1) / V
    f = speed(s)
    top = vf.interior_minima(-f)
    inner = [i for i in vf.interior_minima(f) if top[0] < i < top[-1]]
    low = [(vf.refine_minimum(speed, s, i), s[i]) for i in inner]
    slow = min(low, default=None)

    # three-dimensional: one tetrahedron per instant
    r = position(s).reshape(-1, 4, 3) / R
    c = r - np.einsum("i,nik->nk", masses / masses.sum(), r)[:, None]
    sig = np.linalg.svd(c, compute_uv=False)
    flat, vol = sig[:, 2] / sig[:, 0], volume(r)
    k = int(np.argmax(flat))
    size = np.abs(vol).max()
    solid = np.nonzero(np.abs(vol) > 1e-14 * size)[0]  # a self-dual orbit can be coplanar exactly at the sample t = T/4
    cross = np.nonzero(vol[solid[:-1]] * vol[solid[1:]] < 0)[0]
    # a coplanar instant without a change of sign: a deep minimum of |V| between samples of equal sign
    touch = [i for i in vf.interior_minima(np.abs(vol)) if abs(vol[i]) < 1e-6 * size
             and vol[solid[solid < i][-1]] * vol[solid[solid > i][0]] > 0]

    # chirality (a): symmetries by Procrustes, confirmed along the orbit
    A = [shape(masses, x) for x in at]
    ops, rejected, worst = {0: [], 1: []}, [], 0.0
    for shift in (0, 1):
        for p in perms(masses, masses):
            for det in (1, -1):
                d, Q = best(A[0], A[-1 if shift else 0][p], det)
                if d >= SYM_TOL:
                    rejected.append(d)
                    continue
                along = max(float(np.linalg.norm(at[j] @ Q - at[STOPS - j if shift else j][p])) for j in range(STOPS + 1))
                worst = max(worst, d, along)
                ops[shift].append({"perm": p, "det": det, "order": order_of(Q), "residual": d, "residual_along_orbit": along, "Q": Q})
    spatial = point_group([g["Q"] for g in ops[0]])[0]
    full = point_group([g["Q"] for g in ops[0] + ops[1]])[0]
    improper = [g for g in ops[0] + ops[1] if g["det"] < 0]

    # chirality (b): distances and the sign of the volume only
    mirror, gap = [], np.inf
    for i, j in ((0, 0), (0, 1), (1, 1)):
        for p in perms(masses, masses):
            d = float(np.abs(distances(ends[i]) - distances(ends[j])[np.ix_(p, p)]).max())
            turned = float(volume(ends[i]) * volume(ends[j][p]))
            if turned < 0:
                if d < SYM_TOL:
                    mirror.append({"brake_points": [("0", "T/2")[i], ("0", "T/2")[j]], "perm": p, "max_distance_error": d})
                else:
                    gap = min(gap, d)
    return {"name": o["name"], "masses": masses.tolist(), "T": float(T), "R": R, "shapes": [A[0].tolist(), A[-1].tolist()],
            "brake_err": float(hp.max_norm(states[-1][1]) / V),
            "interior_speed_minima": len(low), "min_interior_speed_over_V": slow and float(slow[0]), "at_t_over_T": slow and float(slow[1] / t[-1] / 2),
            "max_speed_over_V": float(f.max()),
            "max_sigma3_over_sigma1": float(flat[k]), "at_t_over_T_3d": float(s[k] / t[-1] / 2), "sigma3_over_sigma1_t0": float(flat[0]), "sigma3_over_sigma1_half": float(flat[-1]),
            "max_abs_volume_over_R3": float(size), "coplanar_crossings_half_period": len(cross), "coplanar_touches_half_period": len(touch),
            "touches": [{"t_over_T": float(s[i] / t[-1] / 2), "sigma2_over_sigma1": float(sig[i, 1] / sig[i, 0]), "volume_over_max": float(abs(vol[i]) / size)} for i in touch],
            "spatial_group": spatial, "space_time_group": full if ops[1] else None, "group_matches_manifest": spatial == o["spatial_group"] and (full if ops[1] else None) == o["space_time_group"],
            "operations": [{**{k_: v for k_, v in g.items() if k_ != "Q"}, "half_shift": bool(q)} for q in (0, 1) for g in ops[q]],
            "largest_accepted_residual": worst, "smallest_rejected_residual": min(rejected),
            "achiral_a": bool(improper), "achiral_a_by_group_name": full in IMPROPER, "achiral_b": bool(mirror), "mirror_matches_b": mirror,
            "smallest_rejected_mirror_distance_b": gap}


def pairwise(rows):
    """Closest pairs and duplicates, det +1 and det -1 apart."""
    same, near, n = [], {1: [], -1: []}, 0
    for a, b in itertools.combinations(rows, 2):
        ps = perms(a["masses"], b["masses"])
        n += bool(ps)
        if not ps:
            continue
        for det in (1, -1):
            d, i, j = min((best(np.array(a["shapes"][i]), np.array(b["shapes"][j])[p], det)[0], i, j) for i in (0, 1) for j in (0, 1) for p in ps)
            entry = {"a": a["name"], "b": b["name"], "distance": d, "brake_points": [("0", "T/2")[i], ("0", "T/2")[j]], "det": det}
            near[det].append(entry)
            if d < SAME_SHAPE:
                same.append(entry)
    closest = {f"det {d:+d}": sorted(v, key=lambda e: e["distance"])[:5] for d, v in near.items()}
    return {"pairs": len(rows) * (len(rows) - 1) // 2, "pairs_with_equal_mass_ratios": n, "limit": SAME_SHAPE, "duplicates": same, "closest_distinct": closest}


def macros(audit, chirality):
    """Text of macros_chirality.tex; preflight.py renders it again from the two JSON files and compares."""
    s, c = audit["summary"], chirality["summary"]
    sci = lambda x: r"\ensuremath{%s\times 10^{%d}}" % (lambda a, b: (a, int(b)))(*f"{x:.1e}".split("e"))
    values = {"NAudited": s["orbits"], "NPrimitive": s["primitive"], "NDistinct": s["distinct"], "NSpatialOrbits": s["three_dimensional"], "NEversion": s["with_coplanar_crossing"],
              "MinInteriorSpeed": f"{s['smallest_interior_speed']:.4f}", "MinMaxFlatness": f"{s['smallest_max_sigma3_over_sigma1']:.4f}", "MaxMaxFlatness": f"{s['largest_max_sigma3_over_sigma1']:.4f}",
              "MinCrossings": s["coplanar_crossings_range"][0], "MaxCrossings": s["coplanar_crossings_range"][1],
              "ClosestProper": sci(s["closest_distance_det+1"]), "ClosestImproper": sci(s["closest_distance_det-1"]), "NPairsAudited": s["pairs"],
              "NChiral": c["main"]["chiral"], "NAchiral": c["main"]["achiral"], "NChiralAll": c["all"]["chiral"], "NAchiralAll": c["all"]["achiral"],
              "ChiralAccepted": sci(c["largest_accepted_residual"]), "ChiralRejected": sci(c["smallest_rejected_improper_residual"]), "NCatalogueOriented": c["main"]["orbits_up_to_rotations_only"]}
    values |= {"NAchiral" + {"C2v": "CTwov", "C2h": "CTwoh", "S4": "SFour", "D2d": "DTwod"}[g]: c["main"]["achiral_groups"].get(g, 0) for g in ACHIRAL_ORDER}
    return "% GENERATED by solutions/publication_gate/integrity_audit.py. Do not edit.\n" + "".join(rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in values.items())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=10)
    start, args = time.perf_counter(), ap.parse_args()
    main_ = read(HERE.parent / "catalog_merge" / "manifest_main.json")["orbits"]
    sub = read(HERE.parent / "catalog_merge" / "addendum" / "subthreshold_close_approach.json")["orbit"]
    with ProcessPoolExecutor(args.workers) as pool:
        got = {r["name"]: r for r in pool.map(one, sorted([*main_, sub], key=lambda o: o["d_min_norm"]))}
    rows = [got[o["name"]] for o in [*main_, sub]]
    pairs = pairwise(rows)
    in_main = {o["name"] for o in main_}

    primitive = [r["min_interior_speed_over_V"] is None or r["min_interior_speed_over_V"] > hp.STOP_TOL for r in rows]
    spatial = [r["max_sigma3_over_sigma1"] > hp.PLANAR_TOL and r["max_abs_volume_over_R3"] > hp.VOLUME_TOL for r in rows]
    slow = min((r for r in rows if r["min_interior_speed_over_V"] is not None), key=lambda r: r["min_interior_speed_over_V"])
    twins = {e["b"] for e in pairs["duplicates"]}
    flat = sorted(rows, key=lambda r: r["max_sigma3_over_sigma1"])
    count = [r["coplanar_crossings_half_period"] for r in rows]
    summary = {"orbits": len(rows), "primitive": sum(primitive), "distinct": len(rows) - len(twins), "three_dimensional": sum(spatial),
               "smallest_interior_speed": slow["min_interior_speed_over_V"], "smallest_interior_speed_orbit": slow["name"], "speed_limit": hp.STOP_TOL,
               "orbits_with_one_speed_maximum": sum(r["min_interior_speed_over_V"] is None for r in rows),
               "smallest_max_sigma3_over_sigma1": flat[0]["max_sigma3_over_sigma1"], "smallest_max_sigma3_over_sigma1_orbit": flat[0]["name"], "largest_max_sigma3_over_sigma1": flat[-1]["max_sigma3_over_sigma1"],
               "with_coplanar_crossing": sum(c > 0 for c in count), "coplanar_crossings_range": [min(count), max(count)], "coplanar_touches": sum(r["coplanar_touches_half_period"] for r in rows),
               "pairs": pairs["pairs"], "closest_distance_det+1": pairs["closest_distinct"]["det +1"][0]["distance"], "closest_distance_det-1": pairs["closest_distinct"]["det -1"][0]["distance"],
               "groups_match_manifest": sum(r["group_matches_manifest"] for r in rows), "largest_brake_err": max(r["brake_err"] for r in rows)}
    summary["clean"] = summary["primitive"] == summary["distinct"] == summary["three_dimensional"] == summary["groups_match_manifest"] == len(rows)
    keys = ("name", "min_interior_speed_over_V", "at_t_over_T", "interior_speed_minima", "max_speed_over_V", "max_sigma3_over_sigma1", "at_t_over_T_3d", "sigma3_over_sigma1_t0",
            "sigma3_over_sigma1_half", "max_abs_volume_over_R3", "coplanar_crossings_half_period", "coplanar_touches_half_period", "touches", "brake_err")
    audit = {"units": "lengths R = sum m_i m_j / |E|, speeds V = sqrt(|E| / sum m_i)", "summary": summary, "uniqueness": pairs, "orbits": [{k: r[k] for k in keys} for r in rows]}

    def tally(sel):
        a = [r for r in sel if r["achiral_a"]]
        groups = {}
        for r in a:
            g = r["space_time_group"] or r["spatial_group"]
            groups[g] = groups.get(g, 0) + 1
        return {"chiral": len(sel) - len(a), "achiral": len(a), "achiral_groups": groups, "orbits_up_to_rotations_only": 2 * len(sel) - len(a)}

    clash = [r["name"] for r in rows if not r["achiral_a"] == r["achiral_b"] == r["achiral_a_by_group_name"]]
    accepted = [g for r in rows for g in r["operations"]]
    chirality = {"methods": {"a": "det Q = -1 element of the space-time symmetry group, confirmed at 17 times", "b": "mutual distances and sign of the volume of x(0), x(T/2)"},
                 "limit": SYM_TOL,
                 "summary": {"disagreements": clash, "main": tally([r for r in rows if r["name"] in in_main]), "all": tally(rows),
                             "largest_accepted_residual": max(max(g["residual"], g["residual_along_orbit"]) for g in accepted),
                             "largest_accepted_distance_error_b": max((q["max_distance_error"] for r in rows for q in r["mirror_matches_b"]), default=None),
                             "smallest_rejected_improper_residual": min(r["smallest_rejected_mirror_distance_b"] for r in rows if not r["achiral_b"]),
                             "smallest_rejected_procrustes_residual": min(r["smallest_rejected_residual"] for r in rows)},
                 "orbits": [{k: r[k] for k in ("name", "spatial_group", "space_time_group", "achiral_a", "achiral_a_by_group_name", "achiral_b", "largest_accepted_residual", "smallest_rejected_residual",
                                               "smallest_rejected_mirror_distance_b", "operations", "mirror_matches_b")} for r in rows]}
    for name, data in (("catalog_integrity_audit.json", audit), ("chirality_audit.json", chirality)):
        (HERE / name).write_text(json.dumps(data, indent=1, allow_nan=True) + "\n", encoding="utf-8")
    (HERE / "macros_chirality.tex").write_text(macros(audit, chirality), encoding="utf-8", newline="\n")
    print(json.dumps(summary, indent=1))
    print(json.dumps(pairs["closest_distinct"], indent=1)[:1800])
    print(json.dumps(chirality["summary"], indent=1))
    print("achiral:", [(r["name"], r["space_time_group"]) for r in rows if r["achiral_a"]])
    print(f"{time.perf_counter() - start:.0f} s")
    return 0 if summary["clean"] and not clash else 1


if __name__ == "__main__":
    sys.exit(main())
