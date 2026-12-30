"""Manifest, extended registry, sub-threshold addendum and cross tables from step 1 and step 2."""
from common import *
import collections

reg, spec, dd = read(HERE / "data/registry.json"), read(HERE / "data/spectra.json"), read(HERE / "data/dedup.json")
old = {b["file"]: b for b in read(HERE / "data/file_symmetry.json")}
rows = []
for r in reg:
    s, p, y = spec[r["name"]], r["report"], spec[r["name"]]["symmetry"]
    masses = r["orbit"]["masses"]
    e = {"name": r["name"], "collection": r["collection"], "file": r["file"], "sha256": r["sha256"], "masses": masses, "equal_masses": len(set(masses)) == 1,
         "judge": p["status"], "T": p["T"], "T_star": p["T_star"], "T_inv": p["T_inv"], "d_min_norm": p["d_min_norm"], "planar_ratio": p["planar_ratio"],
         "spatial_group": y["spatial"], "half_shift_symmetry": y["half_shift"], "space_time_group": y["space_time"], "half_shift_orders": y["shift_orders"],
         "stable_pairs": s["stable_pairs"], "krein_quartets": s["quartets"], "multiplicity_2": s["n_doubles"], "max_mod": s["max_mod"],
         "pairs": [{k: q[k] for k in ("type", "modulus", "angle_deg")} for q in s["pairs"]]}
    if r["name"] == T32:
        e["note"] = "Full D2 symmetry, not only C2 as the name suggests. Found again by the 1024^2 D2 scan as d2_m1_T32.89681623_d0.00254; counted once."
    if r["name"].startswith("d2_m1_T49.5635"):
        e["note"] = "'in pilot = no' in SCAN_REPORT.md means 'not VERIFIED in the pilot'. All three pilot grids found it; polish_dd.exe stopped at 1.45e-26 (limit 1e-26)."
    # the doubled irreps must be odd under g^2, g a half-shift element of order 4
    if 4 in y["shift_orders"]:
        g = next((pm, np.array(Q)) for pm, Q in y["g"] if order_of(np.array(Q)) == 4)
        g2 = g[1] @ g[1]
        k = min(range(len(y["H"])), key=lambda i: np.abs(np.array(y["H"][i][1]) - g2).max())
        e["g_squared_in_H"] = bool(np.abs(np.array(y["H"][k][1]) - g2).max() < 1e-6)
    rows.append(e)
core = [e for e in rows if e["collection"] in ("certified", "d2_scan_1024")]
ext = [e for e in rows if e["collection"] != "sub_threshold"]
sub = next(e for e in rows if e["collection"] == "sub_threshold")
assert len({e["name"] for e in ext}) == len(ext) and all(e["judge"] == "VALID_3D_BRAKE_HP" and e["d_min_norm"] > 1e-4 for e in ext)
assert all(spec[e["name"]]["n_doubles"] == (1 if 4 in e["half_shift_orders"] else 0) for e in rows), "double <=> order-4 half shift broken"
assert all(e["g_squared_in_H"] for e in rows if "g_squared_in_H" in e)
head = {"date": "2026-12-30", "judge": "verifier/verify_hp.py, unchanged, DMIN_TOL 1e-4", "same_orbit": "Procrustes shape distance < 1e-5 at any pair of brake points"}
write("manifest_main.json", {**head, "count": len(core), "composition": dict(collections.Counter(e["collection"] for e in core)),
                             "count_note": "The 627 of the SHA-256 baseline are files, not orbits. The certified catalogue had 55 orbits.", "orbits": core})
write("registry_extended.json", {**head, "count": len(ext), "composition": dict(collections.Counter(e["collection"] for e in ext)),
                                 "note": "manifest_main plus judged orbits that earlier reports deliberately kept outside the catalogue. Many are points of the same mass families.", "orbits": ext})
rec = read(SCAN / "rescue_T54" / "record.json")
write("addendum/subthreshold_close_approach.json", {
    "title": "Verified Sub-Threshold Close-Approach Addendum (d_min < 1e-4)", "in_main_catalogue": False,
    "judge_verdict": "INVALID: d_min_norm is not > 1e-4; every other condition of verify_hp.py holds", "orbit": sub, "report_50_digit": rec["report"],
    "brake_err_dd": next(a["brake_err_dd"] for a in rec["attempts"] if a["error"] is None), "complex_pairs": spec[SUB]["pairs"], "irrep_blocks": spec[SUB]["blocks"],
    "cross_check_24x24_GBS": rec["cross_check"],
    "symplectic_errors": {"dd_M_t0": rec["spectrum"]["rel_symp_err"], "dd_M10_t0": rec["spectrum"]["rel_symp_err_M10"], "dd_M_half": rec["spectrum_half"]["rel_symp_err"],
                          "GBS_M": rec["cross_check"]["rel_symp_err"], "GBS_M10": rec["cross_check"]["rel_symp_err_M10"], "limit": 1e-24},
    "evidence": "solutions/d2_scan_1024/rescue_T54/"})


def table(rows):
    out = ["| group | orbits | 0/5 | 1/5 | 2/5 | 3/5 | 4/5 | 5/5 | Krein quartet | multiplicity-2 |", "|" + "---|" * 10]
    for label, sel in rows:
        n = len(sel)
        c = collections.Counter(e["stable_pairs"] for e in sel)
        pc = lambda k: f"{k}/{n} ({100 * k / n:.1f}%)" if n else "-"
        out.append(f"| {label} | {n} | " + " | ".join(str(c[k]) for k in range(6)) + f" | {pc(sum(e['krein_quartets'] > 0 for e in sel))} | {pc(sum(e['multiplicity_2'] > 0 for e in sel))} |")
    return "\n".join(out)


def cross(sel):
    R = []
    for lab, S in (("all masses", sel), ("m = 1", [e for e in sel if e["equal_masses"]]), ("m != 1", [e for e in sel if not e["equal_masses"]])):
        R += [(f"**{lab}**", S), (f"{lab}, 0<->T/2 YES", [e for e in S if e["half_shift_symmetry"]]), (f"{lab}, 0<->T/2 NO", [e for e in S if not e["half_shift_symmetry"]])]
    return table(R)


def by_class(sel):
    keys = sorted({(e["spatial_group"], e["space_time_group"] or "") for e in sel})
    R = []
    for H in ("C1", "C2", "D2"):
        S = [e for e in sel if e["spatial_group"] == H]
        R.append((f"**{H}**", S))
        R += [(f"{H}, {'no half shift' if not g else 'half shift, group ' + g}", [e for e in S if (e["space_time_group"] or "") == g]) for h, g in keys if h == H]
    return table(R)


text = "## MAIN\n\n" + cross(core) + "\n\n" + by_class(core) + "\n\n## EXTENDED\n\n" + cross(ext) + "\n\n" + by_class(ext) + "\n\n## T54\n\n" + table([("T54.84", [sub])])
(HERE / "data/tables.md").write_text(text + "\n", encoding="utf-8", newline="\n")
print(text)
print(collections.Counter(e["spatial_group"] for e in rows))
print("core not C2:", [(e["name"], e["spatial_group"]) for e in core if e["spatial_group"] == "C1"])
print("quartets core:", [(e["name"], e["space_time_group"]) for e in core if e["krein_quartets"]])
print("best", sorted([(-e["stable_pairs"], round(e["max_mod"], 3), e["name"]) for e in core])[:6])
for n in ("d2_m1_T49.56357649_d0.00012", "d2_m1_T43.32138176_d0.00023", "d2_m1_T33.32666184_d0.00894", "d2_m1_T33.69275709_d0.00229", SUB):
    s = spec[n]
    print(n, s["symmetry"]["space_time"], s["symmetry"]["largest_accepted"], s["symp_M10"])
    for q in s["blocks"]:
        print("  ", q["irrep"], [(x["type"], x["modulus"], x["angle_deg"], x["lambda"]) for x in q["pairs"]])
    print("   doubles", s["doubles"])
