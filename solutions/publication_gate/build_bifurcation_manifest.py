"""manifest_bifurcation.json: the six judged representatives of the mass bifurcation (masses 1, 1, m, m).

Same orbit schema as catalog_merge/manifest_main.json plus "bifurcation" (parent, direction, m, route) and
"gbs24" (24x24 GBS cross-check). They are points of continuous mass families and are NOT part of the 68.
Judge values come from the stored verify_hp.py reports, spectra from monodromy_dd.exe run now; preflight.py --extra
computes both again from the orbit files. Critical masses come from data/critical.json.
"""
import sys

sys.dont_write_bytecode = True
import hashlib
import json
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "solutions" / "catalog_merge"))
from common import read, symmetry
import step2_spectra as s2
import stability_hp as shp
import mpmath as mp

BIF = ROOT / "solutions" / "d2_mass_bifurcation"
PARENT = {"T49": "d2_m1_T49.56357649_d0.00012", "T43": "d2_m1_T43.32138176_d0.00023"}
STANDARD = ("T49_dir1_m1.1", "T49_dir2_m1.005", "T43_dir2_m1.15", "T43_dir1_m1.335")
DIRECT = {"T49_dir1_m1.01": "T49_dir1_up_direct", "T49_dir2_m1.01": "T49_dir2_up_direct"}
ROUTES = {"standard": "polish_dd.exe (brake error < 1e-26), then verify_hp.py",
          "direct": "polish_dd.exe stops above its own limit 1e-26 (round-off floor of a close encounter); the double-double "
                    "branch point was given to verify_hp.py as it is. The judge and its limits are the same."}


def spectrum(path):
    with tempfile.TemporaryDirectory() as tmp:
        data = shp.compute_monodromy(path, Path(tmp) / "M.json")
    m = [mp.mpf(s) for s in data["masses_hp"]]
    x = [mp.mpf(s) for row in data["positions_hp"] for s in row]
    M = shp.canonical(mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]]), m)
    M10, J10, *_ = shp.reduce_10(M, m, x)
    return {**s2.classify(list(mp.eig(M10, left=False, right=False))), "dd_symp_err_M10": shp.symplectic_error(M10, J10)[0]}


def main():
    verified, direct, gbs = (read(BIF / "data" / f) for f in ("verified.json", "judged_direct.json", "cross_check.json"))
    names = [*STANDARD, *DIRECT]
    files = {n: BIF / "verified" / "orbits" / f"{n}.json" for n in STANDARD} | {n: BIF / "points" / f"{f}.json" for n, f in DIRECT.items()}
    with ProcessPoolExecutor(6) as pool:
        spectra = dict(zip(names, pool.map(spectrum, [str(files[n]) for n in names])))
    orbits = []
    for n in names:
        rec = verified[n] if n in STANDARD else direct[n + "_direct"]
        orbit, p, s = read(files[n]), rec["report"], spectra[n]
        y = symmetry(orbit["masses"], *rec["ends"])
        c = gbs[n if n in STANDARD else n + "_direct"]
        orbits.append({
            "name": n, "collection": "d2_mass_bifurcation", "file": files[n].relative_to(ROOT).as_posix(),
            "sha256": hashlib.sha256(files[n].read_bytes()).hexdigest(), "masses": orbit["masses"], "masses_hp": orbit["masses_hp"],
            "equal_masses": False, "judge": p["status"], **{k: p[k] for k in ("T", "T_star", "T_inv", "d_min_norm", "planar_ratio")},
            "spatial_group": y["spatial"], "half_shift_symmetry": y["half_shift"], "space_time_group": y["space_time"],
            "half_shift_orders": y["shift_orders"], "stable_pairs": s["stable_pairs"], "krein_quartets": s["quartets"],
            "multiplicity_2": s["n_doubles"], "max_mod": s["max_mod"],
            "pairs": [{k: q[k] for k in ("type", "modulus", "angle_deg")} for q in s["pairs"]],
            "bifurcation": {"parent": PARENT[n[:3]], "direction": int(n[7]), "m": float(n.split("_m")[1])},
            "route": "standard" if n in STANDARD else "direct", "polisher_brake_err": orbit["hp_brake_err"],
            "judge_report": {k: p[k] for k in ("closure_pos_err_hp", "closure_vel_err_hp", "brake_err_hp", "energy_rel_drift_hp", "com_err_hp")},
            "gbs24": {"confirmed": c["confirmed"], "rel_diff": c["max_rel_diff"], "symp_err": c["rel_symp_err"], "symp_err_M10": c["rel_symp_err_M10"],
                      "delta": c["delta"], "stable_pairs": c["n_elliptic_pairs"], "elliptic_angles_deg": c["elliptic_angles_deg"]},
            "dd_symp_err_M10": s["dd_symp_err_M10"]})
    critical = [{"name": c["name"], "m": c["mu"], "kind": c.get("kind", "fold" if "fold" in c["name"] else "minimum of max_mod"),
                 "block": c.get("block"), "uncertainty": c.get("last_step", c.get("fit_difference"))}
                for c in read(BIF / "data" / "critical.json") if "mirror" not in c["name"]]
    out = {"date": "2026-12-30", "judge": "verifier/verify_hp.py, unchanged, DMIN_TOL 1e-4", "count": len(orbits),
           "in_main_catalogue": False, "note": "Points of mass families, not independent orbits; never add them to the 68.",
           "routes": ROUTES, "orbits": orbits, "critical_masses": critical}
    (HERE / "manifest_bifurcation.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    for o in orbits:
        g = o["gbs24"]
        print(f"{o['name']:16s} {o['route']:8s} {o['judge']} {o['spatial_group']}->{o['space_time_group']} {o['stable_pairs']}/5 Q{o['krein_quartets']} "
              f"max_mod {o['max_mod']:.6f} polish {o['polisher_brake_err']:.1e} | GBS {g['confirmed']} rel {g['rel_diff']:.1e} symp {g['symp_err']:.1e} "
              f"M10 {g['symp_err_M10']:.1e} | dd M10 {o['dd_symp_err_M10']:.1e}")
    for c in critical:
        print(f"{c['name']:28s} {c['m']:.12f} {c['kind']} {c['uncertainty']}")


if __name__ == "__main__":
    main()
