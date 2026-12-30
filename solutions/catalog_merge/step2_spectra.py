"""Space-time groups, complex multipliers and their split over the irreps of the spatial group.

A symmetry (perm, Q) of the brake shape acts on phase space by an orthogonal symplectic matrix S that commutes with M.
M_10 is block diagonal over the irreps of the spatial group H; the multipliers of every block are computed separately.
"""
from common import *
import collections
import time
from concurrent.futures import ProcessPoolExecutor

import mpmath as mp
import stability_hp as shp

SAME_EIG = 1e-8   # relative difference of two multipliers that count as one of multiplicity 2
IMAG = 1e-8       # |Im| / |lambda| above this: not real


def monodromy_file(r):
    n, c = r["name"], r["collection"]
    if c == "certified":
        return ROOT / f"solutions/certified/monodromy/{n}.json"
    if c == "asymmetric_extreme":
        return ROOT / f"solutions/asymmetric_extreme/monodromy/{n}.json"
    if c == "d2_scan_1024":
        return SCAN / "monodromy" / f"{n}.json"
    if c == "sub_threshold":
        return SCAN / "rescue_T54" / "monodromy" / f"{n}.json"
    return HERE / "data" / "monodromy" / f"{n}.json"


def classify(eig):
    """Reciprocal pairs -> types, multiplicity-2 coincidences and Krein quartets."""
    pairs, pairing = shp.reciprocal_pairs(eig)
    reps = []
    for a, b in pairs:
        if abs(abs(a) - 1) < 1e-10:
            z = a if a.imag >= 0 else mp.conj(a)
            reps.append(("real" if abs(z.imag) < IMAG else "elliptic", z))
        else:
            reps.append(("real", a) if abs(a.imag) < IMAG * abs(a) else ("complex", a))
    near = sorted((float(abs(x[1] - y[1]) / abs(x[1])), i, j) for i, x in enumerate(reps) for j, y in enumerate(reps[:i]))
    doubles = [{"kind": reps[i][0], "value": [mp.nstr(reps[i][1].real, 20), mp.nstr(reps[i][1].imag, 20)], "split": d} for d, i, j in near if d < SAME_EIG]
    cx = [z for t, z in reps if t == "complex"]
    return {"pairs": [{"type": t, "modulus": float(abs(z)), "angle_deg": float(mp.degrees(mp.arg(z))), "lambda": [mp.nstr(z.real, 25), mp.nstr(z.imag, 25)]}
                      for t, z in reps],
            "stable_pairs": sum(t == "elliptic" for t, _ in reps), "quartets": len(cx) // 2, "n_doubles": len(doubles), "doubles": doubles,
            "next_split": min((d for d, *_ in near if d >= SAME_EIG), default=None), "pairing_error": pairing,
            "max_mod": float(abs(pairs[0][0])),
            "real_imag_ratio": float(max((abs(z.imag) / abs(z) for t, z in reps if t == "real"), default=0)),
            "complex_imag_ratio": float(min((abs(z.imag) / abs(z) for z in cx), default=0)) if cx else None}


def exact_rotation(m, x, perm):
    """Q with x[perm[i]] = x[i] Q, solved in 50 digits (positions span 3 dimensions)."""
    M = mp.fsum(m)
    com = [mp.fsum(m[i] * x[3 * i + k] for i in range(4)) / M for k in range(3)]
    X = mp.matrix([[x[3 * i + k] - com[k] for k in range(3)] for i in range(4)])
    Y = mp.matrix([[X[perm[i], k] for k in range(3)] for i in range(4)])
    Q = mp.inverse(X.T * X) * (X.T * Y)
    return Q, float(mp.mnorm(X * Q - Y, mp.inf) + mp.mnorm(Q.T * Q - mp.eye(3), mp.inf))


def action(Q, perm):
    S = mp.zeros(24)
    for i in range(4):
        for a in range(3):
            for b in range(3):
                S[3 * perm[i] + b, 3 * i + a] = S[12 + 3 * perm[i] + b, 12 + 3 * i + a] = Q[a, b]
    return S


def job(args):
    r, half = args
    t = time.perf_counter()
    f = monodromy_file(r)
    if half:
        f = f.with_name(f.stem + "_half.json")
    if r["collection"] == "stability_hunt" and not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        shp.compute_monodromy(ROOT / r["file"], f, half)
    data = read(f)
    m = [mp.mpf(s) for s in data["masses_hp"]]
    x = [mp.mpf(s) for row in data["positions_hp"] for s in row]
    M = shp.canonical(mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]]), m)
    N = shp.symmetry_basis(m, x)
    trivial = mp.matrix(24, 14)
    trivial[:, 0:7], trivial[:, 7:14] = N, shp.J24 * N
    Q = mp.qr(trivial, mode="full")[0][:, 14:24]
    M10, J10 = Q.T * M * Q, Q.T * shp.J24 * Q
    out = {"name": r["name"], "half": half, "symp_M10": shp.symplectic_error(M10, J10)[0], "symp_M": shp.symplectic_error(M, shp.J24)[0],
           **classify(list(mp.eig(M10, left=False, right=False)))}
    if half:
        return out
    sym = symmetry(r["orbit"]["masses"], *r["ends"])
    # irreps: the monodromy file may be in another frame than r["ends"], so the operations are found again there
    fx = np.array([float(c) for c in x]).reshape(4, 3)
    ops = [(p, exact_rotation(m, x, p)) for d, p, _ in operations([float(c) for c in m], fx, fx) if d < SYM_TOL]
    assert len(ops) == sym["order"]
    S = [Q.T * action(q, p) * Q for p, (q, _) in ops]
    out["op_error"] = max(e for _, (_, e) in ops)
    size = mp.mnorm(M10, mp.inf)
    out["commutator"] = float(max(mp.mnorm(s * M10 - M10 * s, mp.inf) for s in S) / size)
    Qf = [np.array(q.tolist(), float) for _, (q, _) in ops]
    axis = [None if np.allclose(q, np.eye(3), atol=1e-4) else np.linalg.eigh((q + q.T) / 2)[1][:, -1] for q in Qf]
    g = np.array(sym["g"][0][1]) if sym["half_shift"] else None
    chars = {1: [("all", [1])], 2: [("even", [1, 1]), ("odd", [1, -1])],
             4: [("A", [1, 1, 1, 1]), ("B1", [1, 1, -1, -1]), ("B2", [1, -1, 1, -1]), ("B3", [1, -1, -1, 1])]}[len(ops)]
    e = next(i for i, a in enumerate(axis) if a is None)
    idx = [e] + [i for i in range(len(ops)) if i != e]
    blocks = []
    for name, chi in chars:
        P = mp.zeros(10)
        for c, i in zip(chi, idx):
            P += c * S[i] / len(ops)
        val, vec = mp.eigsy((P + P.T) / 2)
        cols = [k for k in range(10) if val[k] > 0.5]
        V = mp.matrix(10, len(cols))
        for a, k in enumerate(cols):
            V[:, a] = vec[:, k]
        ev = list(mp.eig(V.T * M10 * V, left=False, right=False)) if cols else []
        blocks.append({"irrep": name, "dim": len(cols), **({k: v for k, v in classify(ev).items() if k in ("pairs", "stable_pairs", "quartets", "n_doubles")} if ev else {})})
    out.update(symmetry={k: v for k, v in sym.items()}, blocks=blocks, wall_s=time.perf_counter() - t)
    return out


def main():
    t0 = time.perf_counter()
    reg = read(HERE / "data/registry.json")
    jobs = [(r, False) for r in reg] + [(r, True) for r in reg]
    with ProcessPoolExecutor(10) as pool:
        res = list(pool.map(job, jobs))
    main_, half = {r["name"]: r for r in res if not r["half"]}, {r["name"]: r for r in res if r["half"]}
    bad = []
    for n, a in main_.items():
        b = half[n]
        a["half_check"] = {"same_counts": all(a[k] == b[k] for k in ("stable_pairs", "quartets", "n_doubles")),
                           "max_mod_rel_diff": abs(a["max_mod"] / b["max_mod"] - 1), "symp_M10_half": b["symp_M10"]}
        inside = sorted(p["modulus"] for q in a["blocks"] for p in q.get("pairs", []))
        a["blocks_match"] = float(np.abs(np.array(inside) / sorted(p["modulus"] for p in a["pairs"]) - 1).max()) if len(inside) == 5 else None
        if not a["half_check"]["same_counts"]:
            bad.append(n)
    write("data/spectra.json", main_)
    L = list(main_.values())
    print(f"{len(L)} orbits, {time.perf_counter() - t0:.0f} s; types differ between 0 and T/2: {bad}")
    print("largest op_error", max(a["op_error"] for a in L), "commutator", max((a["commutator"], a["name"]) for a in L), "blocks_match", max((a["blocks_match"] if a["blocks_match"] is not None else 9, a["name"]) for a in L))
    print("doubles: largest split", max((d["split"] for a in L for d in a["doubles"]), default=0), "| next split", min((a["next_split"], a["name"]) for a in L))
    print("real |Im|/|l| max", max(a["real_imag_ratio"] for a in L), "| complex min", min((a["complex_imag_ratio"], a["name"]) for a in L if a["complex_imag_ratio"]))
    print("half max_mod diff", max((a["half_check"]["max_mod_rel_diff"], a["name"]) for a in L))
    print("symmetry accepted max", max(a["symmetry"]["largest_accepted"] for a in L), "rejected min", min((a["symmetry"]["smallest_rejected"], a["name"]) for a in L if a["symmetry"]["smallest_rejected"]),
          "half_distance rejected min", min((a["symmetry"]["half_distance"], a["name"]) for a in L if not a["symmetry"]["half_shift"]))
    for a in L:
        s = a["symmetry"]
        if s["half_shift"] or s["spatial"] == "D2" or a["quartets"] or a["n_doubles"]:
            print(a["name"], s["spatial"], "->", s["space_time"], s["shift_orders"], s["shift_det"], "|", f"{a['stable_pairs']}/5 Q{a['quartets']} D{a['n_doubles']} |",
                  "; ".join(f"{b['irrep']}[{b['dim']}] " + ",".join(f"{p['type'][0]}{p['modulus']:.6g}@{p['angle_deg']:.3f}" for p in b.get("pairs", [])) for b in a["blocks"]))


if __name__ == "__main__":
    main()
