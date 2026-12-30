"""Second audit: scale invariance, a second monodromy engine, conservation laws, closest pair.

CLI:  python verifier/audit_v2.py [scale] [monodromy] [conservation] [half] [pair] [--workers 10]
      (no name = all parts; writes one JSON file per part to solutions/audit_v2/)

scale         T_inv under r -> a r, m -> b m on a re-integrated orbit, and T_star / T_inv in every data file
monodromy     M_10 of three orbits by central differences of the 55-digit Stoermer-GBS flow of verify_hp.py,
              against monodromy_dd.exe (Taylor series of the variational equations, double-double)
conservation  largest |dE / E0|, |L|, |COM| over all nodes of [0, T], 58 orbits
half          the 10 multipliers from t = 0 and from t = T/2 as complex numbers, 58 orbits
pair          the two closest distinct orbits of the catalogue side by side
Reads solutions/certified and solutions/asymmetric_extreme; changes nothing there. Exit 1 = a limit is missed.
"""
import argparse
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mpmath as mp
import numpy as np

import audit_dedup
import catalog
import stability_hp as shp
import verify as vf
import verify_hp as hp

ROOT = shp.ROOT
SETS = [ROOT / "solutions" / "certified", ROOT / "solutions" / "asymmetric_extreme"]
OUT = ROOT / "solutions" / "audit_v2"
B41, KREIN = "asym_m005_s2p5", "c2_m1_T43.39610660_d0.04693"
CROSS = ("c2_m1_004", B41, KREIN)
UNPOLISHED = ("c2_m1_T52.11948913_d0.00220", "asym_T55_s2p5")
CLOSEST = ("c2_m1_T35.17851931_d0.00850", "c2_m1_T35.19181920_d0.02996")
DELTA = "1e-20"
EIG_TOL, SCALE_TOL, FILE_TOL = 1e-12, 1e-28, 1e-14


def precision(digits):
    """Sets the working precision, also of the extrapolation weights that verify_hp made at import."""
    mp.mp.dps = digits
    hp.WEIGHTS = [[mp.mpf((n - k) ** 2) / (n ** 2 - (n - k) ** 2) for k in range(1, n)]
                  for n in range(1, hp.STAGES + 1)]


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def catalogue():
    """{name: (directory, certified record, stability record)} of all 58 orbits."""
    found = {}
    for base in SETS:
        spectra = {r["name"]: r for r in load(base / "stability_hp.json")["orbits"]}
        for r in load(base / "certified.json"):
            found[r["name"]] = (base, r, spectra[r["name"]])
    return found


def orbit_of(base, name):
    return hp.parse_hp(load(base / "orbits" / f"{name}.json"))


def complex_multipliers(record):
    return [mp.mpc(*z) for z in record["multipliers"]]


def spectrum_difference(a, b):
    """Largest |x - y| / |x| over the nearest-neighbour matching of two spectra. Sees angles, not only moduli."""
    rest, worst = list(b), mp.mpf(0)
    for x in sorted(a, key=abs):
        y = min(rest, key=lambda c: abs(c - x))
        rest.remove(y)
        worst = max(worst, abs(x - y) / abs(x))
    return float(worst)


# ---------------------------------------------------------------- scale

def scales_mp(m, x):
    E = hp.energy(m, x, [mp.mpf(0)] * 12)
    return E, mp.fsum(m[i] * m[j] for i, j in hp.PAIRS) / abs(E), mp.sqrt(abs(E) / mp.fsum(m))


def scaled_orbit(job):
    """Pool worker: the judge's report of the orbit under r -> a r, m -> b m, T -> a^(3/2) b^(-1/2) T."""
    base, name, a, b = job
    precision(50)
    m, x, T = orbit_of(base, name)
    a, b = mp.mpf(a), mp.mpf(b)
    m, x, T = [b * c for c in m], [a * c for c in x], mp.sqrt(a ** 3 / b) * T
    rows = [x[3 * i:3 * i + 3] for i in range(4)]
    report = hp.verify_orbit_hp({
        "name": f"{name} a={mp.nstr(a, 3)} b={mp.nstr(b, 3)}", "G": 1.0, "masses": [float(c) for c in m], "T": float(T),
        "positions": [[float(c) for c in r] for r in rows], "velocities": [[0, 0, 0]] * 4,
        "masses_hp": [mp.nstr(c, 50) for c in m], "T_hp": mp.nstr(T, 50),
        "positions_hp": [[mp.nstr(c, 50) for c in r] for r in rows]})[0]
    E, R, V = scales_mp(m, x)
    return report, mp.nstr(T * V / R, 45), mp.nstr(T * abs(E) ** mp.mpf(1.5), 45)


def walk(node, masses, seen):
    """Checks every T_star and T_inv that stands next to T and energy; masses may stand in a parent."""
    if isinstance(node, list):
        for child in node:
            walk(child, masses, seen)
    elif isinstance(node, dict):
        masses = node.get("masses") or (node.get("orbit") or {}).get("masses") or masses
        T, E = node.get("T"), node.get("energy")
        if isinstance(T, (int, float)) and isinstance(E, (int, float)):
            if "T_star" in node:
                seen["T_star"].append(abs(node["T_star"] / (T * abs(E) ** 1.5) - 1))
            if "T_inv" in node and masses:
                seen["T_inv"].append(abs(node["T_inv"] / vf.invariant_period(np.array(masses, float), E, T) - 1))
            elif "T_inv" in node:
                seen["unresolved"].append(node.get("name"))
        for child in node.values():
            if isinstance(child, (dict, list)):
                walk(child, masses, seen)


def markdown_columns(path, reports):
    """Compares the T* and T_inv columns of a Markdown file with the certified values, to the printed digits."""
    checked, wrong, header = 0, [], []
    for line in path.read_text(encoding="utf-8").splitlines():
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", line)[1:-1]]
        if not cells:
            header = []
        elif not header:
            header = cells
        elif len(cells) == len(header) and cells[0] in reports:
            for title, key in (("T*", "T_star"), ("T_inv", "T_inv")):
                if title in header:
                    text = cells[header.index(title)]
                    digits = len(text.partition(".")[2])
                    checked += 1
                    if abs(float(text) - reports[cells[0]][key]) > 0.51 * 10.0 ** -digits:
                        wrong.append((path.name, cells[0], title, text))
    return checked, wrong


def part_scale(pool, found):
    base = found[B41][0]
    jobs = [(str(base), B41, a, b) for a, b in (("1", "1"), ("2.7", "1"), ("1", "3.5"), ("2.7", "3.5"))]
    results = list(pool.map(scaled_orbit, [(Path(p), *rest) for p, *rest in jobs]))
    T_inv, T_star = ([mp.mpf(r[k]) for r in results] for k in (1, 2))
    runs = [{"a": float(j[2]), "b": float(j[3]), "valid": r[0]["VALID_3D_BRAKE_HP"], "T": r[0]["T"], "energy": r[0]["energy"],
             "closure_hp": max(r[0]["closure_pos_err_hp"], r[0]["closure_vel_err_hp"]), "T_inv": float(i),
             "T_inv_rel_change": float(abs(i / T_inv[0] - 1)), "T_star_ratio": float(s / T_star[0]),
             "T_star_ratio_minus_b^2.5": float(s / T_star[0] - mp.mpf(j[3]) ** mp.mpf(2.5))}
            for j, r, i, s in zip(jobs, results, T_inv, T_star)]
    seen, files = {"T_star": [], "T_inv": [], "unresolved": []}, 0
    for path in [*(ROOT / "solutions").rglob("*.json"), *(ROOT / "catalog").rglob("*.json")]:
        if OUT not in path.parents and "monodromy" not in path.parts:
            walk(load(path), None, seen)
            files += 1
    rows = []
    csvs = [p for p in (ROOT / "solutions").rglob("*.csv")]
    for path in csvs:
        d = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
        rows += list(np.abs(d["T_star"] / (2 * d["T_half"] * np.abs(d["energy"]) ** 1.5) - 1))
    reports = {n: r["report"] for n, (_, r, _) in found.items()}
    names = [abs(float(re.search(r"_T([\d.]+)_d", n)[1]) - r["T_star"]) for n, r in reports.items() if "_T" in n and "_d" in n]
    tables = {str(p.relative_to(ROOT)): markdown_columns(p, reports)
              for p in [*ROOT.glob("*.md"), *(ROOT / "solutions").rglob("*.md"), *(ROOT / "catalog").rglob("*.md")]}
    result = {"orbit": B41, "runs": runs, "json_files": files, "T_star_values": len(seen["T_star"]),
              "T_star_worst_rel": float(max(seen["T_star"])), "T_inv_values": len(seen["T_inv"]),
              "T_inv_worst_rel": float(max(seen["T_inv"])), "T_inv_without_masses": len(seen["unresolved"]),
              "csv_files": len(csvs), "csv_rows": len(rows), "csv_worst_rel": float(max(rows)),
              "orbit_names": len(names), "name_against_T_star": float(max(names)),
              "markdown_cells": {k: v[0] for k, v in tables.items() if v[0]}, "markdown_wrong": [w for v in tables.values() for w in v[1]]}
    good = (all(r["valid"] and r["T_inv_rel_change"] < SCALE_TOL for r in runs) and not result["markdown_wrong"]
            and max(result["T_star_worst_rel"], result["T_inv_worst_rel"], result["csv_worst_rel"]) < FILE_TOL
            and not seen["unresolved"] and result["name_against_T_star"] < 1e-8)
    return result, good


# ---------------------------------------------------------------- monodromy

def quotient(m, x):
    """The 24x10 basis Q of stability_hp.reduce_10, in (q, p = m v)."""
    N = shp.symmetry_basis(m, x)
    trivial = mp.matrix(24, 14)
    trivial[:, 0:7], trivial[:, 7:14] = N, shp.J24 * N
    return mp.qr(trivial, mode="full")[0][:, 14:24]


def perturbed_flow(job):
    """Pool worker: canonical state at T of the orbit started at z0 + sign * DELTA * (column of Q)."""
    base, name, column, sign = job
    precision(55)
    m, x, T = orbit_of(base, name)
    Q, step = quotient(m, x), sign * mp.mpf(DELTA)
    x0 = [x[k] + step * Q[k, column] for k in range(12)]
    v0 = [step * Q[12 + k, column] / m[k // 3] for k in range(12)]
    (r, v), = hp.integrate(m, x0, v0, [T], lambda *_: None)
    return [mp.nstr(c, 55) for c in r + [m[k // 3] * v[k] for k in range(12)]]


def compare_engines(name, base, stored, columns):
    m, x, _ = orbit_of(base, name)
    Q = quotient(m, x)
    J10 = Q.T * shp.J24 * Q
    MQ = mp.matrix(24, 10)
    for c in range(10):
        plus, minus = ([mp.mpf(s) for s in columns[c, sign]] for sign in (1, -1))
        for k in range(24):
            MQ[k, c] = (plus[k] - minus[k]) / (2 * mp.mpf(DELTA))
    M10 = Q.T * MQ
    data = load(base / "monodromy" / f"{name}.json")
    M_dd = shp.canonical(mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]]), m)
    reference = Q.T * M_dd * Q
    eig, old = list(mp.eig(M10, left=False, right=False)), complex_multipliers(stored)
    pairs, pairing = shp.reciprocal_pairs(eig)
    kinds = shp.st.symplectic_spectrum([complex(z) for z in eig])
    return {"name": name, "M10_rel_diff": float(shp.norm_inf(M10 - reference) / shp.norm_inf(reference)),
            "eigenvalue_rel_diff": spectrum_difference(old, eig), "rel_symp_err_M10_mpmath": shp.symplectic_error(M10, J10)[0],
            "pairing_error_mpmath": pairing, "same_type": all(kinds[k] == stored[k] for k in shp.COUNTS),
            **{k: kinds[k] for k in shp.COUNTS},
            "pairs_mpmath": [[mp.nstr(z.real, 20), mp.nstr(z.imag, 20)] for z, _ in pairs],
            "pairs_dd": [[mp.nstr(z.real, 20), mp.nstr(z.imag, 20)] for z in old[::2]]}


def part_monodromy(pool, found):
    keys = [(n, c, s) for n in CROSS for c in range(10) for s in (1, -1)]
    flows = dict(zip(keys, pool.map(perturbed_flow, [(found[n][0], n, c, s) for n, c, s in keys])))
    precision(55)
    rows = [compare_engines(n, found[n][0], found[n][2], {(c, s): flows[n, c, s] for c in range(10) for s in (1, -1)})
            for n in CROSS]
    good = all(r["eigenvalue_rel_diff"] < EIG_TOL and r["M10_rel_diff"] < EIG_TOL and r["same_type"] for r in rows)
    return {"digits": 55, "delta": DELTA, "orbits": rows}, good


# ---------------------------------------------------------------- conservation, half period, closest pair

def conserved(job):
    """Pool worker: largest |dE/E0|, |L| and |COM| over all accepted nodes of [0, T]."""
    base, name = job
    precision(50)
    m, x, T = orbit_of(base, name)
    E0, R, V = scales_mp(m, x)
    M, worst = mp.fsum(m), {"dE": mp.mpf(0), "L": mp.mpf(0), "COM": mp.mpf(0)}

    def norm(c):
        return mp.sqrt(mp.fsum(e * e for e in c))

    def on_step(_t, r, v, _a):
        L = [mp.fsum(m[i] * (r[3 * i + (k + 1) % 3] * v[3 * i + (k + 2) % 3] - r[3 * i + (k + 2) % 3] * v[3 * i + (k + 1) % 3])
                     for i in range(4)) for k in range(3)]
        com = [mp.fsum(m[i] * r[3 * i + k] for i in range(4)) / M for k in range(3)]
        for key, value in (("dE", abs(hp.energy(m, r, v) / E0 - 1)), ("L", norm(L)), ("COM", norm(com))):
            worst[key] = max(worst[key], value)

    rest = [mp.mpf(0)] * 12
    on_step(0, x, rest, None)
    hp.integrate(m, x, rest, [T / 2, T], on_step)
    return {"name": name, "energy_rel_drift": float(worst["dE"]), "L": float(worst["L"]), "COM": float(worst["COM"]),
            "L_scaled": float(worst["L"] / (M * R * V)), "COM_scaled": float(worst["COM"] / R)}


def part_conservation(pool, found):
    slowest_first = sorted(found, key=lambda n: -found[n][1]["report"]["gbs_steps"])
    rows = list(pool.map(conserved, [(found[n][0], n) for n in slowest_first]))
    keys = ("energy_rel_drift", "L", "COM", "L_scaled", "COM_scaled")
    worst = {k: {"value": max(r[k] for r in rows), "orbit": max(rows, key=lambda r: r[k])["name"]} for k in keys}
    repeat = max(abs(r["energy_rel_drift"] - found[r["name"]][1]["report"]["energy_rel_drift_hp"]) for r in rows)
    good = worst["energy_rel_drift"]["value"] < hp.ENERGY_TOL and max(worst["L"]["value"], worst["COM"]["value"]) < hp.COM_TOL
    return {"orbits": len(rows), "worst": worst, "energy_drift_against_certified": repeat, "rows": rows}, good


def half_spectrum(job):
    """Pool worker: report from T/2 out of the stored monodromy matrix."""
    precision(50)
    return shp.analyze_monodromy(load(job[0] / "monodromy" / f"{job[1]}_half.json"))


def part_half(pool, found):
    rows = []
    for name, half in zip(found, pool.map(half_spectrum, [(found[n][0], n) for n in found])):
        full = found[name][2]
        rows.append({"name": name, "start": half["start"], "eigenvalue_rel_diff": spectrum_difference(complex_multipliers(full), complex_multipliers(half)),
                     "moduli_rel_diff": shp.relative_difference(full, half),
                     "same_type": all(full[k] == half[k] for k in shp.COUNTS), "warning": half["spectrum_warning"],
                     "rel_symp_err_half": half["rel_symp_err"]})
    raw = sorted(r["name"] for r in rows if r["start"] == "T/2, not polished")
    good = raw == sorted(UNPOLISHED) and all(r["eigenvalue_rel_diff"] < EIG_TOL and r["same_type"] and not r["warning"] for r in rows)
    return {"orbits": len(rows), "not_polished": [r for r in rows if r["name"] in raw],
            "worst": max(rows, key=lambda r: r["eigenvalue_rel_diff"]), "rows": rows}, good


def part_pair(_pool, found):
    sides = []
    for name in CLOSEST:
        _, record, spectrum = found[name]
        rep = record["report"]
        sides.append({"name": name, **{k: rep[k] for k in ("T_inv", "T_star", "d_min_norm", "planar_ratio", "max_tetra_volume_norm", "gbs_steps")},
                      "closure_hp": max(rep["closure_pos_err_hp"], rep["closure_vel_err_hp"]),
                      **{k: spectrum[k] for k in (*shp.COUNTS, "max_floquet_mod", "pair_moduli")},
                      "outer_multipliers": spectrum["multipliers"][::2],
                      "min_distance_of_multipliers_to_1": float(min(abs(z - 1) for z in complex_multipliers(spectrum)))})
    a, b = (found[n][1] for n in CLOSEST)
    shape = [[audit_dedup.shape_distance(a["orbit"]["masses"], p, b["orbit"]["masses"], q) for q in b["ends"]] for p in a["ends"]]
    result = {"orbits": sides, "shape_distance_by_brake_points": shape,
              "T_inv_rel_diff": sides[1]["T_inv"] / sides[0]["T_inv"] - 1,
              "spectrum_rel_diff": spectrum_difference(*(complex_multipliers(found[n][2]) for n in CLOSEST))}
    return result, min(s["min_distance_of_multipliers_to_1"] for s in sides) > 1e-3 and np.min(shape) > 1e-3


PARTS = {"scale": part_scale, "monodromy": part_monodromy, "conservation": part_conservation, "half": part_half, "pair": part_pair}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("parts", nargs="*", metavar="part", help=", ".join(PARTS))
    ap.add_argument("--workers", type=int, default=10)
    args = ap.parse_args(argv)
    if set(args.parts) - set(PARTS):
        ap.error(f"unknown part, choose from {', '.join(PARTS)}")
    found, failed = catalogue(), []
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for name in args.parts or PARTS:
            result, good = PARTS[name](pool, found)
            (OUT / f"{name}.json").write_text(catalog.dumps({"passed": bool(good), **result}) + "\n", encoding="utf-8")
            print(f"== {name}: {'PASS' if good else 'FAIL'}")
            print(catalog.dumps({k: v for k, v in result.items() if k != "rows"}), flush=True)
            failed += [] if good else [name]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
