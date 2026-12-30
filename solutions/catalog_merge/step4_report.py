"""CATALOG_MERGE_AND_SYMMETRY_AUDIT.md and the addendum text; ends with an independent check of the files on disk."""
from common import *
import hashlib
from scipy.stats import fisher_exact
import followup_d2 as fu

T = (HERE / "data/tables.md").read_text(encoding="utf-8")
main_t, ext_t, t54 = (T.split(f"## {k}\n\n")[1].split("\n\n## ")[0].strip() for k in ("MAIN", "EXTENDED", "T54"))
man, ext, spec, dd = read(HERE / "manifest_main.json"), read(HERE / "registry_extended.json"), read(HERE / "data/spectra.json"), read(HERE / "data/dedup.json")
core = man["orbits"]
half = [e for e in core if e["half_shift_symmetry"]]
no = [e for e in core if not e["half_shift_symmetry"]]
p = lambda f: fisher_exact([[sum(map(f, half)), len(half) - sum(map(f, half))], [sum(map(f, no)), len(no) - sum(map(f, no))]])[1]
p_ell, p_q = p(lambda e: e["stable_pairs"] > 0), p(lambda e: e["krein_quartets"] > 0)
i = fu.integrity()
assert not any(i[k]["changed"] for k in ("445", "575", "baseline"))

names = ["d2_m1_T49.56357649_d0.00012", "d2_m1_T43.32138176_d0.00023", "d2_m1_T33.32666184_d0.00894", "d2_m1_T33.69275709_d0.00229", SUB]
KIND = {"complex": "Krein quartet", "elliptic": "elliptic", "real": "real"}
five = ["| orbit | group | irrep | multiplier (one of each reciprocal pair) | modulus | argument (deg) | class |", "|" + "---|" * 7]
for n in names:
    s = spec[n]
    count = [q["pairs"][0]["modulus"] for q in s["blocks"] if q["irrep"] != "A"]
    ang = [q["pairs"][0]["angle_deg"] for q in s["blocks"] if q["irrep"] != "A"]
    for q in s["blocks"]:
        for x in q["pairs"]:
            twin = q["irrep"] != "A" and sum(abs(x["modulus"] / a - 1) < 1e-8 and abs(x["angle_deg"] - b) < 1e-6 for a, b in zip(count, ang)) == 2
            kind = "(a) Krein quartet" if x["type"] == "complex" else f"(b) symmetry doublet, {x['type']}" if twin else f"simple, {x['type']}"
            im = float(x["lambda"][1]) if x["type"] != "real" else 0.0
            five.append(f"| {n} | {s['symmetry']['space_time']} | {q['irrep']} | {float(x['lambda'][0]):.10g}{f' {im:+.10g}i' if im else ''} | {x['modulus']:.10g} | {x['angle_deg'] if x['type'] != 'real' else abs(round(x['angle_deg'])):.6g} | {kind} |")
hs = ["| orbit | spatial group | with the T/2 shift | orders of the T/2 elements | stable_pairs | quartet | doublet |", "|" + "---|" * 7]
for e in [*half, next(r for r in [read(HERE / "addendum/subthreshold_close_approach.json")["orbit"]])]:
    d = spec[e["name"]]["doubles"]
    v = "-" if not d else f"{float(d[0]['value'][0]):.8g}" if d[0]["kind"] == "real" else f"elliptic, {np.degrees(np.angle(complex(*map(float, d[0]['value'])))):.3f} deg"
    hs.append(f"| {e['name']}{' (addendum)' if e['name'] == SUB else ''} | {e['spatial_group']} | {e['space_time_group']} | {', '.join(map(str, e['half_shift_orders']))} | {e['stable_pairs']}/5 | {e['krein_quartets'] or '-'} | {v} |")
cmp_ = ["| orbit | files that hold the same orbit | largest distance there | nearest other orbit | distance |", "|" + "---|" * 5]
for r in dd["new_against_all"]:
    dirs = sorted({"/".join(Path(s["file"]).parts[1:3]) for s in r["same"]})
    cmp_.append(f"| {r['name']} | {len(r['same'])} {'(' + ', '.join(dirs) + ')' if dirs else ''} | {max((s['distance'] for s in r['same']), default=0):.1e} | {Path(r['nearest_other']['file']).stem} | {r['nearest_other']['distance']:.4f} |")

md = f"""# Catalogue merge and symmetry audit

Date: 2026-12-30. Judge: `verify_hp.py`, unchanged (`DMIN_TOL = 1e-4`). Everything new is in `solutions/catalog_merge/`.

**Result: the merged catalogue has {len(core)} orbits, not 640. The number 627 counts files of the SHA-256 baseline, not orbits.**

## 1. Merge

### What the numbers mean
| set | count |
|---|---|
| files in the baseline (JSON, CSV, code, logs, HTML, exe) | {dd['baseline_files']} |
| of these, files that store an orbit | {dd['orbit_files_hp']} with 32 digits + {dd['orbit_files_64bit']} with 64 bit |
| certified catalogue before the merge (`solutions/certified`) | 55 orbits |
| new `VALID_3D_BRAKE_HP` D2 orbits | 13 |
| **main catalogue, `manifest_main.json`** | **{len(core)} = 55 + 13** |
| judged orbits that earlier reports kept outside the catalogue (3 asymmetric, 36 distinct of the 50 stability-hunt representatives) | 39 |
| **all distinct judged orbits, `registry_extended.json`** | **{ext['count']}** |

Many of the 39 are points of the same mass families, so {ext['count']} is not a number of independent orbits.

### Two-ended comparison
The 14 orbits and T54.84 were compared with all {dd['orbit_files_hp'] + dd['orbit_files_64bit']} orbit files (S4 x O(3), limit 1e-5). 32-digit files: all four combinations of t = 0 and T/2. 64-bit files: their start against both ends of the new orbit. That is complete, because a brake shape fixes its orbit.

{chr(10).join(cmp_)}

- T32.8968 is the only orbit that was already in the catalogue. No T/2-shifted duplicate exists. No file has the same T_inv (1e-6) with another shape.
- Five of the 13 (T33.02, T33.41, T33.55, T43.32, T49.56) are already present in the 627 files as pilot output. They are new to the catalogue, but 627 + 13 would have counted them twice.
- The 50 stability-hunt representatives contain 14 repeats: 13 of catalogued orbits, and `A_T55_h34_return2` = `A_T55_h34_return1`.
- 64-bit continuation end points without a judged version ({len(dd['files64_outside_registry'])} files) are not claimed as orbits.

### Notes on single orbits
- `c2_m1_T32.89681623_d0.00254`: true spatial group **D2**. Marked in the manifest, counted once.
- `d2_m1_T49.56357649_d0.00012`: "in pilot = no" in `SCAN_REPORT.md` means "not VERIFIED in the pilot". All three pilot grids found it; `polish_dd.exe` stopped at 1.45e-26 there (limit 1e-26).
- `d2_m1_T54.83913358_d0.00006`: only in `addendum/`, not in any count of the main or extended set.

## 2. Hidden D2 symmetry

All {dd['orbit_files_hp'] + dd['orbit_files_64bit']} orbit files, 24 permutations each, limit 1e-6 on shapes with norm 1. Largest accepted residual 1.9e-14, smallest rejected 2.6e-3: nothing lies near the limit.

**Complete list of hidden D2 orbits: `c2_m1_T32.89681623_d0.00254`, and no other.** It is stored in three files (`raw_m1`, `polished_m1`, `certified/orbits`). The other 26 D2 files are the D2 pilot. No file has more than 4 spatial symmetries. The groups at t = 0 and T/2 agree in all 32-digit files.

Spatial groups in the main catalogue: C2 51, D2 14, C1 3 (`bridge_m004_s0_1`, `asym_m004`, `asym_m005`).

## 3. Repeated multipliers

### The five D2 orbits with shape == half
M_10 was split over the irreps of D2: A has dimension 4, B1, B2, B3 have dimension 2 each.

{chr(10).join(five)}

- **Both kinds occur, even in one orbit.** The 192.93 of T49.56 and the 94.03 of T43.32 are true Krein quartets: one conjugate pair with equal modulus, both in the A block. All other repeats are symmetry doublets.
- A quartet needs a 4-dimensional block, so in a D2 orbit it can only sit in A. B1, B2, B3 give one real or elliptic pair each.
- The doublets split by at most 8.3e-20; the closest pair of different multipliers in all 108 orbits is 5.3e-3 apart.
- Counting: the 3/5 of T49.56 and of T54.84 are two elliptic angles each, one of them double.

### Space-time group
With r(t + T/2) = g r(t), g maps the shape at t = 0 to the one at T/2.

**None of the five is D2 x Z2. All five are non-abelian of order 8: D2d (T33.33, T43.32, T54.84) or D4 (T33.69, T49.56).** The T/2 elements have orders 2, 2, 4, 4. Time reversal adds a further factor Z2 (order 16). g exchanges two of the three D2 axes, hence two of the B irreps: this is the 2-dimensional irrep E, and it forces the doublet.

### All orbits with the 0 <-> T/2 symmetry
{chr(10).join(hs)}

**Rule, without exception in all 108 orbits: a doublet exists exactly if a T/2 element g has order 4.** Then g^2 is a C2 rotation and the multipliers in the block odd under g^2 are double. T/2 elements of order 2 (C2v, C2h, D2, Cs) give no doublet. This extends the known fact for `c2_m1_004` and `005` to `c2_m1_T36.53709162_d0.05213` and to the D2 orbits. The doublets of the C2 orbits come from the abelian groups C4 and S4, so a non-abelian group is sufficient, not necessary.

### Cross tables, main catalogue ({len(core)})
{main_t}

T54.84, separate:

{t54}

### Cross tables, extended registry ({ext['count']})
{ext_t}

### How to read them
- The doublet column is exact structure: 7 of 13 with the symmetry, 0 of 55 without.
- Elliptic pairs: 5 of 13 with the symmetry against 13 of 55 without, Fisher p = {p_ell:.2f}. **This is not evidence that the symmetry favours stability.**
- Quartets: 3 of 13 against 1 of 55, p = {p_q:.3f}. Suggestive only: 4 cases, and several questions were tested on the same data.
- m != 1 has 2 orbits in the main catalogue. The extended rows are samples along mass families, chosen partly because of their spectrum. Their percentages are not frequencies.
- All 10 D2 orbits without the T/2 symmetry have 0/5.

## 4. Checks
- SHA-256: 445/445, 575/575, 627/627 unchanged. `SCAN_REPORT.md` was not edited.
- Spectra from t = 0 and T/2 give the same types in all 108 orbits.
- The split over irreps reproduces the full spectrum in all 108 orbits; largest commutator of a symmetry with M_10: 2.4e-20 relative.
- `solutions/certified/` and the other baseline files still describe 55 orbits, because they are frozen.

## Files
`manifest_main.json`, `registry_extended.json`, `addendum/`, `data/` (distances, groups, multipliers with 25 digits), `step1_dedup.py` to `step4_report.py`.
"""
(HERE / "CATALOG_MERGE_AND_SYMMETRY_AUDIT.md").write_text(md, encoding="utf-8", newline="\n")
a = read(HERE / "addendum/subthreshold_close_approach.json")
r, g, s = a["report_50_digit"], a["cross_check_24x24_GBS"], a["symplectic_errors"]
(HERE / "addendum/SUBTHRESHOLD_ADDENDUM.md").write_text(f"""# Verified Sub-Threshold Close-Approach Addendum (d_min < 1e-4)

**Not part of the main catalogue. `verify_hp.py` returns INVALID, only because d_min_norm is not > 1e-4.** "Verified" means: all its other conditions hold.

| `{SUB}` | value | limit |
|---|---|---|
| T* / T_inv | {r['T_star']:.10f} / {r['T_inv']:.10f} | |
| **d_min_norm** | **{r['d_min_norm']:.6e}** | **> 1e-4: FAILS** |
| closure_pos_err_hp | {r['closure_pos_err_hp']:.2e} | < 1e-20 |
| closure_vel_err_hp | {r['closure_vel_err_hp']:.2e} | < 1e-20 |
| brake_err_hp | {r['brake_err_hp']:.2e} | < 1e-22 |
| energy_rel_drift_hp | {r['energy_rel_drift_hp']:.2e} | < 1e-24 |
| com_err_hp | {r['com_err_hp']:.2e} | < 1e-29 |
| 3D / primitive | {r['is_3d_spatial']} / {r['primitive_period']} | |

Spatial group D2, with the T/2 shift D2d. stable_pairs 3/5, max_mod {g['pair_moduli'][0]:.10g}.
Pairs: real {g['pair_moduli'][0]:.8g} and {g['pair_moduli'][1]:.8g}; elliptic 64.784860 deg (symmetry doublet) and 92.580937 deg.

Symplectic precision (relative, limit 1e-24):

| source | M | M_10 |
|---|---|---|
| double-double Taylor, t = 0 | {s['dd_M_t0']:.1e} (above) | {s['dd_M10_t0']:.1e} (above) |
| double-double Taylor, T/2 | {s['dd_M_half']:.1e} (above) | |
| 24x24 GBS differences, 50 digits | {s['GBS_M']:.1e} | {s['GBS_M10']:.1e} |

The dd run loses digits in the close encounter and carries a warning. The GBS run has none and gives the same pair types and the same moduli to double precision (rel. diff {g['max_rel_diff']:.1e}).

Evidence: `solutions/d2_scan_1024/rescue_T54/` (`RESCUE_REPORT.md`, `record.json`).
""", encoding="utf-8", newline="\n")

# independent check from the files on disk
for doc in (man, ext):
    assert len({e["name"] for e in doc["orbits"]}) == doc["count"] == len(doc["orbits"]) and SUB not in {e["name"] for e in doc["orbits"]}
    for e in doc["orbits"]:
        assert hashlib.sha256((ROOT / e["file"]).read_bytes()).hexdigest() == e["sha256"]
regs = [r for r in read(HERE / "data/registry.json") if r["name"] in {e["name"] for e in core}]
au = ad.audit(regs)
print("audit_dedup on the main manifest:", au["orbits"], "orbits, unique", au["unique"], "| closest distinct", au["closest_distinct"][0]["a"], au["closest_distinct"][0]["b"], au["closest_distinct"][0]["distance"])
au = ad.audit(read(HERE / "data/registry.json")[:-1])
print("extended:", au["orbits"], "unique", au["unique"], "| closest", au["closest_distinct"][0]["distance"])
j = fu.integrity()
print({k: (j[k]["files"], len(j[k]["changed"])) for k in ("445", "575", "baseline")}, "outside:", [f for f in j["new_files_outside"] if "catalog_merge" not in f], f"p {p_ell:.3f} {p_q:.3f}")
write("data/integrity.json", {k: j[k] for k in ("445", "575", "baseline")})
