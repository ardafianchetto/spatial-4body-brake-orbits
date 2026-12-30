"""Pre-publication gate: one source (manifest_main.json) for every number in the paper.

CLI:  python preflight.py [--workers 10] [--paper MAIN.tex | DIR] [--extra [MANIFEST]]
Exit: 0 = everything passed, 1 = at least one check failed. Writes PREFLIGHT.json and tables/*.tex.

Nothing is taken from an older report. From the orbit files on disk it computes again:
  files      68 + 1 files present, SHA-256 as in the manifest, no name twice; frozen baseline files unchanged
  judge      verify_hp.py (unchanged) on every orbit; T, T*, T_inv, d_min_norm, planar_ratio as in the manifest;
             the addendum orbit fails because of d_min_norm and nothing else
  dedup      no two orbits are the same under S4 x O(3) x {0, T/2}
  spectra    monodromy_dd.exe from t = 0 and T/2: pair types and max_mod as in the manifest
  gbs24      which D2 orbits have an independent 24x24 GBS cross-check
  latex      tables/*.tex are generated from the manifest; the .tex files of integrity_audit.py and paper_facts.py are
             rendered again from their JSON files and compared
  paper      paper_lint.py: the paper \\input's generated files only, has no number typed by hand with two or more decimals,
             no loose reference, citation or macro, and no source that LITERATURE_GATE.md does not hold
  selftest   every check above must fail on a deliberately damaged manifest
  frozen     the 445, 575 and 627 files of the SHA-256 baselines are unchanged
--extra adds the mass-bifurcation manifest (default manifest_bifurcation.json) to all checks, never to the count of
68, and checks its route and 24x24 GBS metadata against the stored evidence ("extra").
"""
import sys

sys.dont_write_bytecode = True
import argparse
import copy
import hashlib
import json
import math
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import audit_dedup as ad
import integrity_audit
import paper_facts
import paper_lint
import stability_hp as shp
import verify_hp as hp
from rescue_hp import judge

MERGE, SCAN = ROOT / "solutions" / "catalog_merge", ROOT / "solutions" / "d2_scan_1024"
BIF = ROOT / "solutions" / "d2_mass_bifurcation"
POLISH_TOL = 1e-26  # acceptance limit of polish_dd.exe
EXPECTED = 68
REL_TOL, MOD_TOL = 1e-12, 1e-6
FIELDS = ("T", "T_star", "T_inv", "d_min_norm", "planar_ratio")
LIMITS = {"closure_pos_err_hp": hp.POS_TOL, "closure_vel_err_hp": hp.VEL_TOL, "brake_err_hp": hp.BRAKE_TOL,
          "energy_rel_drift_hp": hp.ENERGY_TOL, "com_err_hp": hp.COM_TOL}


def read(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---------------------------------------------------------------- checks: (manifest orbits, addendum, results) -> problems

def check_files(main, sub, res, extra=()):
    out = [] if len(main) == EXPECTED else [f"{len(main)} orbits in the main manifest, expected {EXPECTED}"]
    names = [o["name"] for o in [*main, *sub, *extra]]
    out += [f"name twice: {n}" for n in sorted({n for n in names if names.count(n) > 1})]
    for o in [*main, *sub, *extra]:
        p = ROOT / o["file"]
        if not p.is_file():
            out.append(f"{o['name']}: file missing")
        elif sha(p) != o["sha256"]:
            out.append(f"{o['name']}: SHA-256 differs")
    return out


def check_judge(main, sub, res):
    out = []
    for o in main + sub:
        r = res["judge"][o["name"]]
        if "error" in r:
            out.append(f"{o['name']}: {r['error']}")
            continue
        p = r["report"]
        if o in main and not (p["VALID_3D_BRAKE_HP"] and o["judge"] == "VALID_3D_BRAKE_HP"):
            out.append(f"{o['name']}: judge says {p['status']}, manifest {o['judge']}")
        if o in sub:
            others = all(p[k] < v for k, v in LIMITS.items()) and p["is_3d_spatial"] and p["primitive_period"]
            if p["VALID_3D_BRAKE_HP"] or p["d_min_norm"] > hp.DMIN_TOL or not others or o["judge"] != "INVALID":
                out.append(f"{o['name']}: addendum orbit must fail by d_min_norm only")
        out += [f"{o['name']}: {k} {o[k]!r} in the manifest, {p[k]!r} computed" for k in FIELDS
                if not math.isclose(o[k], p[k], rel_tol=REL_TOL)]
    return out


def check_dedup(main, sub, res):
    recs = [{**res["judge"][o["name"]], "name": o["name"]} for o in main + sub if "ends" in res["judge"][o["name"]]]
    best = {}
    out = []
    for i, a in enumerate(recs):
        for b in recs[:i]:
            key = frozenset((id(a["ends"]), id(b["ends"])))
            d = res["distance"].get(key)
            if d is None:
                d = res["distance"][key] = ad.orbit_distance(a, b)[0] if len(key) == 2 else 0.0
            if d < ad.SAME_SHAPE:
                out.append(f"same orbit: {b['name']} and {a['name']} ({d:.1e})")
            elif d < best.get("d", 9):
                best = {"d": d, "pair": [b["name"], a["name"]]}
    res["closest_distinct"] = best
    return out


def check_spectra(main, sub, res):
    out = []
    for o in main + sub:
        for half in (False, True):
            s = res["spectra"][o["name"], half]
            where = f"{o['name']} from {'T/2' if half else 't=0'}"
            if "error" in s:
                out.append(f"{where}: {s['error']}")
                continue
            if (s["n_elliptic_pairs"], s["n_loxodromic_quartets"]) != (o["stable_pairs"], o["krein_quartets"]):
                out.append(f"{where}: {s['n_elliptic_pairs']}/5 and {s['n_loxodromic_quartets']} quartets, manifest "
                           f"{o['stable_pairs']}/5 and {o['krein_quartets']}")
            if not math.isclose(s["max_floquet_mod"], o["max_mod"], rel_tol=MOD_TOL):
                out.append(f"{where}: max_mod {s['max_floquet_mod']!r}, manifest {o['max_mod']!r}")
            if sum(p["type"] == "elliptic" for p in o["pairs"]) != o["stable_pairs"]:
                out.append(f"{o['name']}: pairs and stable_pairs of the manifest disagree")
    return out


def check_extra(manifest):
    """Route and GBS metadata of the bifurcation manifest against the stored evidence."""
    out, evidence = [], read(BIF / "data" / "cross_check.json")
    if manifest["count"] != len(manifest["orbits"]) or manifest["in_main_catalogue"]:
        out.append("count or in_main_catalogue wrong")
    for o in manifest["orbits"]:
        n, g, b = o["name"], o["gbs24"], o["bifurcation"]
        polished = read(ROOT / o["file"])["hp_brake_err"]
        if polished != o["polisher_brake_err"] or o["route"] != ("standard" if polished < POLISH_TOL else "direct"):
            out.append(f"{n}: route {o['route']} does not fit the polisher error {polished:.1e}")
        c = evidence.get(n + "_direct" * (o["route"] == "direct"))
        stored = c and [c["confirmed"], c["max_rel_diff"], c["rel_symp_err"], c["rel_symp_err_M10"], c["n_elliptic_pairs"]]
        if stored != [g[k] for k in ("confirmed", "rel_diff", "symp_err", "symp_err_M10", "stable_pairs")] or not g["confirmed"]:
            out.append(f"{n}: 24x24 GBS metadata differ from cross_check.json or are not confirmed")
        if g["stable_pairs"] != o["stable_pairs"] or max(g["symp_err"], g["symp_err_M10"]) > shp.SYMP_TOL:
            out.append(f"{n}: GBS spectrum contradicts the manifest or is not symplectic")
        if any(abs(a - e) > 1e-14 for a, e in zip(o["masses"], [1, 1, b["m"], b["m"]])):
            out.append(f"{n}: masses are not (1, 1, m, m)")
    known = {c["name"]: c["mu"] for c in read(BIF / "data" / "critical.json")}
    out += [f"critical mass {c['name']} differs from critical.json" for c in manifest["critical_masses"] if known.get(c["name"]) != c["m"]]
    return out


def check_frozen():
    """(problems, {baseline: files unchanged})."""
    base = read(SCAN / "sha256_baseline.json")
    sets = {"445": read(ROOT / "solutions" / "stability_hunt" / "sha256_before.json"),
            "575": {k: base["files"][k] for k in base["before_d2"]}, "627": base["files"]}
    now = {k: sha(ROOT / k) if (ROOT / k).is_file() else None for k in set().union(*sets.values())}
    bad = sorted({f"{k} (baseline {label})" for label, files in sets.items() for k, v in files.items() if now[k] != v})
    counts = {label: sum(now[k] == v for k, v in files.items()) for label, files in sets.items()}
    bad += [f"baseline {label}: {len(files)} entries" for label, files in sets.items() if len(files) != int(label)]
    return bad, counts


def gbs_coverage(main, sub):
    """{D2 orbit: confirmed by the 24x24 GBS differences} from the stored evidence."""
    rest = read(HERE / "crosscheck_rest.json") if (HERE / "crosscheck_rest.json").exists() else {}
    recs = {}
    for p in (SCAN / "records").glob("*.json"):
        r = read(p)
        alias = (r.get("dedup") or {}).get("same_as_known") or r["name"]
        c = r.get("cross_check") or rest.get(r["name"])
        recs[alias] = bool(c and c["confirmed"])
    for o in sub:  # the addendum orbit has its own evidence file
        c = read(MERGE / "addendum" / "subthreshold_close_approach.json").get("cross_check_24x24_GBS")
        recs[o["name"]] = bool(c and c["confirmed"])
    return {o["name"]: recs.get(o["name"], False) for o in main + sub if o["spatial_group"] == "D2"}


# ---------------------------------------------------------------- LaTeX

HEAD = "% GENERATED by solutions/publication_gate/preflight.py from manifest_main.json. Do not edit.\n"


def tt(name):
    return r"\texttt{" + name.replace("_", r"\_") + "}"


def sci(x, digits=4):
    if 1e-2 <= x < 1e5:
        return f"{x:#.{digits}g}".rstrip(".") if x < 1e4 else f"{x:.0f}"  # "#" keeps trailing zeros: 0.0300
    mantissa, exponent = f"{x:.{digits - 1}e}".split("e")
    return rf"${mantissa}\times 10^{{{int(exponent)}}}$"


GROUP = {None: "--", "C1": "$C_1$", "C2": "$C_2$", "D2": "$D_2$", "C4": "$C_4$", "D4": "$D_4$", "S4": "$S_4$",
         "C2v": "$C_{2v}$", "C2h": "$C_{2h}$", "D2d": "$D_{2d}$", "Cs": "$C_s$"}


def orbit_table(orbits, long):
    env = "longtable" if long else "tabular"
    head = (r"orbit & $T^*$ & $T_{\rm inv}$ & spatial & with $T/2$ & $d_{\min}/R$ & elliptic & quartets & $\max|\lambda|$ \\")
    lines = [rf"\begin{{{env}}}{{lrrccrccr}}"]
    if long:  # the caption belongs inside longtable, which steps the table counter itself
        lines += [r"\caption{The \NOrbits{} orbits of the catalogue.}\label{tab:catalogue}\\", r"\hline", head, r"\hline", r"\endfirsthead",
                  r"\multicolumn{9}{l}{Table \thetable, continued}\\", r"\hline", head, r"\hline", r"\endhead", r"\hline", r"\endfoot"]
    else:
        lines += [r"\hline", head, r"\hline"]
    for o in sorted(orbits, key=lambda o: o["T_inv"]):
        lines.append(f"{tt(o['name'])} & {o['T_star']:.8f} & {o['T_inv']:.10f} & {GROUP[o['spatial_group']]} & "
                     f"{GROUP[o['space_time_group']]} & {sci(o['d_min_norm'], 3)} & {o['stable_pairs']}/5 & "
                     rf"{o['krein_quartets']} & {sci(o['max_mod'])} \\")
    return HEAD + "\n".join(lines + ([] if long else [r"\hline"]) + [rf"\end{{{env}}}"]) + "\n"


def summary_table(orbits):
    lines = [r"\begin{tabular}{lrrrrrrr}", r"\hline",
             r"spatial group & orbits & 0/5 & 1/5 & 2/5 & 3/5 & 4/5 & 5/5 \\", r"\hline"]
    for label, sel in [(GROUP[g], [o for o in orbits if o["spatial_group"] == g]) for g in ("C1", "C2", "D2")] + [("all", orbits)]:
        counts = [sum(o["stable_pairs"] == k for o in sel) for k in range(6)]
        lines.append(f"{label} & {len(sel)} & " + " & ".join(map(str, counts)) + r" \\")
    return HEAD + "\n".join(lines + [r"\hline", r"\end{tabular}"]) + "\n"


def macros(main, sub, gbs):
    d2 = [o for o in main if o["spatial_group"] == "D2"]
    equal = [o for o in main if o["equal_masses"]]
    values = {"NOrbits": len(main), "NAddendum": len(sub), "NEqualMass": len(equal), "NUnequalMass": len(main) - len(equal),
              "NCertified": sum(o["collection"] == "certified" for o in main),
              "NDtwo": len(d2), "NDtwoNew": sum(o["collection"] == "d2_scan_1024" for o in main),
              "NDtwoGBS": sum(gbs[o["name"]] for o in d2),
              "NFullyElliptic": sum(o["stable_pairs"] == 5 for o in main),
              "MaxEllipticPairs": max(o["stable_pairs"] for o in main),
              "TstarMin": f"{min(o['T_star'] for o in equal):.4f}", "TstarMax": f"{max(o['T_star'] for o in equal):.4f}",
              "MinMaxMod": f"{min(o['max_mod'] for o in main):.4f}"}
    return HEAD + "".join(rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in values.items())


def bifurcation_table(orbits):
    lines = [r"\begin{tabular}{lccrcccrlcc}", r"\hline",
             r"orbit & dir. & $m$ & $T_{\rm inv}$ & with $T/2$ & $d_{\min}/R$ & elliptic & $\max|\lambda|$ & elliptic angles (deg) & route & GBS symp.\ err. \\", r"\hline"]
    for o in orbits:
        angles = ", ".join(f"{a:.3f}" for a in sorted((abs(p["angle_deg"]) for p in o["pairs"] if p["type"] == "elliptic"), reverse=True))
        parent = "$T^*49.56$" if o["bifurcation"]["parent"].startswith("d2_m1_T49") else "$T^*43.32$"
        lines.append(f"{parent} & {o['bifurcation']['direction']} & {o['bifurcation']['m']:g} & {o['T_inv']:.8f} & {GROUP[o['space_time_group']]} & "
                     f"{sci(o['d_min_norm'], 4)} & {o['stable_pairs']}/5 & {o['max_mod']:.3f} & {angles} & {o['route']} & {sci(o['gbs24']['symp_err_M10'], 2)} \\\\")
    return HEAD.replace("manifest_main", "manifest_bifurcation") + "\n".join(lines + [r"\hline", r"\end{tabular}"]) + "\n"


# name in critical.json: (macro, parent, direction, event)
CRITICAL = {"T49_dir1_plus1_odd": ("DfourOnePlusOdd", "T^*49.56", 1, r"C$_2$-odd pair passes $+1$: 3/5 $\to$ 2/5"),
            "T49_dir1_plus1_odd_down": ("DfourOnePlusOddMirror", "T^*49.56", 1, r"same event at $1/m$, $m=1.1270773899$"),
            "T49_dir1_plus1_even": ("DfourOnePlusEven", "T^*49.56", 1, r"C$_2$-even pair passes $+1$: 2/5 $\to$ 1/5"),
            "T49_dir1_quartet_to_real": ("DfourOneQuartetReal", "T^*49.56", 1, "Krein quartet becomes two real pairs"),
            "T49_dir2_krein": ("DfourTwoKrein", "T^*49.56", 2, r"Krein collision at $71.3^\circ$: 3/5 $\to$ 1/5"),
            "T49_dir2_krein_down": ("DfourTwoKreinMirror", "T^*49.56", 2, r"same event at $1/m$, $m=1.0199245960$"),
            "T43_dir1_quartet_to_real": ("DtwodOneQuartetReal", "T^*43.32", 1, "quartet born from the doublet becomes real"),
            "T43_dir1_plus1_in": ("DtwodOnePlusIn", "T^*43.32", 1, r"pair enters the unit circle at $+1$: 0/5 $\to$ 1/5"),
            "T43_dir1_plus1_out": ("DtwodOnePlusOut", "T^*43.32", 1, r"pair leaves the unit circle at $+1$: 1/5 $\to$ 0/5"),
            "T43_dir1_min_max_mod": ("DtwodOneMinMod", "T^*43.32", 1, r"smallest $\max|\lambda|$ of the branch"),
            "T43_dir1_fold": ("DtwodOneFold", "T^*43.32", 1, "fold of the branch in $m$"),
            "T43_dir2_minus1": ("DtwodTwoMinus", "T^*43.32", 2, r"C$_2$-even pair passes $-1$ (period doubling): 0/5 $\to$ 1/5")}


def digits(c):
    """Decimals of a critical mass that its own uncertainty supports, at most 10 (8 for the fitted fold, 6 for the flat minimum)."""
    return 6 if c["uncertainty"] is None else 8 if c["uncertainty"] > 5e-10 else 9 if c["uncertainty"] > 5e-11 else 10


def critical_table(critical):
    head = HEAD.replace("manifest_main", "manifest_bifurcation")
    lines = [r"\begin{tabular}{lcrl}", r"\hline", r"orbit & dir. & critical $m$ & event \\", r"\hline"]
    for c in sorted(critical, key=lambda c: (list(CRITICAL).index(c["name"]) // 6, CRITICAL[c["name"]][2], c["m"])):
        _, parent, direction, event = CRITICAL[c["name"]]
        lines.append(f"${parent}$ & {direction} & {c['m']:.{digits(c)}f} & {event} \\\\")
    return head + "\n".join(lines + [r"\hline", r"\end{tabular}"]) + "\n"


def bifurcation_macros(manifest):
    o = manifest["orbits"]
    values = {"NBif": len(o), "NBifStandard": sum(x["route"] == "standard" for x in o), "NBifDirect": sum(x["route"] == "direct" for x in o),
              "NBifGBS": sum(x["gbs24"]["confirmed"] for x in o), "NBifThreeOfFive": sum(x["stable_pairs"] == 3 for x in o),
              "MaxBifElliptic": max(x["stable_pairs"] for x in o)}
    values |= {"mCrit" + CRITICAL[c["name"]][0]: f"{c['m']:.{digits(c)}f}" for c in manifest["critical_masses"]}
    return HEAD.replace("manifest_main", "manifest_bifurcation") + "".join(rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in values.items())


def latex(main, sub, manifest, gbs):
    out = {"macros.tex": macros(main, sub, gbs), "summary.tex": summary_table(main),
           "main_catalogue.tex": orbit_table(main, True),
           "d2_catalogue.tex": orbit_table([o for o in main if o["spatial_group"] == "D2"], False),
           "addendum.tex": orbit_table(sub, False)}
    if manifest:
        out |= {"bifurcation.tex": bifurcation_table(manifest["orbits"]), "critical_masses.tex": critical_table(manifest["critical_masses"]),
                "macros_bifurcation.tex": bifurcation_macros(manifest)}
    return out


def rendered():
    """(problems, {name: text}) of the .tex files that integrity_audit.py and paper_facts.py wrote."""
    audit, chirality = read(HERE / "catalog_integrity_audit.json"), read(HERE / "chirality_audit.json")
    texts = {"macros_chirality.tex": integrity_audit.macros(audit, chirality), **paper_facts.render(read(HERE / "paper_facts.json"))}
    out = [f"{name}: differs from the JSON files" for name, text in texts.items() if (HERE / name).read_text(encoding="utf-8") != text]
    if not audit["summary"]["clean"] or audit["summary"]["orbits"] != EXPECTED + 1 or chirality["summary"]["disagreements"]:
        out.append("integrity_audit.py found a problem")
    return out, texts


# ---------------------------------------------------------------- self test

def selftest(main, sub, res, manifest=None):
    """Damage the manifest in one place each; the named check must object."""
    def damage(edit):
        m, s = copy.deepcopy(main), copy.deepcopy(sub)
        edit(m, s)
        return m, s

    def twin(m, s):
        res["judge"]["twin"] = res["judge"][m[0]["name"]]
        m.append({**m[0], "name": "twin"})

    cases = {"orbit dropped": (check_files, lambda m, s: m.pop()), "SHA-256": (check_files, lambda m, s: m[3].update(sha256="0" * 64)),
             "file missing": (check_files, lambda m, s: m[3].update(file="nowhere.json")),
             "T* digit": (check_judge, lambda m, s: m[5].update(T_star=m[5]["T_star"] * (1 + 1e-9))),
             "addendum in main": (check_judge, lambda m, s: m.append(s.pop())),
             "duplicate": (check_dedup, twin),
             "stable_pairs": (check_spectra, lambda m, s: m[7].update(stable_pairs=m[7]["stable_pairs"] + 1)),
             "max_mod": (check_spectra, lambda m, s: m[7].update(max_mod=m[7]["max_mod"] * 1.001))}
    out = [f"not detected: {label}" for label, (check, edit) in cases.items() if not check(*damage(edit), res)]
    if manifest:
        edits = {"route": lambda x: x["orbits"][0].update(route="direct"), "GBS value": lambda x: x["orbits"][1]["gbs24"].update(symp_err=1e-30),
                 "mass": lambda x: x["orbits"][2]["bifurcation"].update(m=1.16), "critical mass": lambda x: x["critical_masses"][0].update(m=1.127)}
        for label, edit in edits.items():
            x = copy.deepcopy(manifest)
            edit(x)
            if not check_extra(x):
                out.append(f"not detected: {label}")
        broken = copy.deepcopy(manifest["orbits"])
        broken[0]["sha256"] = "0" * 64
        if not check_files(main, sub, res, broken):
            out.append("not detected: SHA-256 of an extra orbit")
    return out


# ---------------------------------------------------------------- driver

def work(job):
    kind, name, half, path, tmp = job
    return kind, name, half, judge(path) if kind == "judge" else shp.run((path, f"{tmp}/{name}{'_half' * half}.json", half))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--paper", type=Path)
    ap.add_argument("--extra", type=Path, nargs="?", const=HERE / "manifest_bifurcation.json")
    args = ap.parse_args(argv)
    start = time.perf_counter()
    orbits = read(MERGE / "manifest_main.json")["orbits"]
    sub = [read(MERGE / "addendum" / "subthreshold_close_approach.json")["orbit"]]
    manifest = read(args.extra) if args.extra else None
    extra = manifest["orbits"] if manifest else []
    everything = [o for o in orbits + extra + sub if (ROOT / o["file"]).is_file()]
    res = {"judge": {}, "spectra": {}, "distance": {}}
    with tempfile.TemporaryDirectory() as tmp, ProcessPoolExecutor(args.workers) as pool:
        # long orbits first, so that no worker is left with a long one at the end
        jobs = [("judge", o["name"], False, str(ROOT / o["file"]), tmp) for o in sorted(everything, key=lambda o: o["d_min_norm"])]
        jobs += [("spectra", o["name"], h, str(ROOT / o["file"]), tmp) for o in everything for h in (False, True)]
        for kind, name, half, r in pool.map(work, jobs):
            res[kind][name if kind == "judge" else (name, half)] = r
    checks = {"files": check_files(orbits, sub, res, extra)}
    if checks["files"]:
        checks["note"] = ["other checks skipped: fix the files first"]
    else:
        checks["judge"] = check_judge(orbits, sub, res) + (check_judge(extra, [], res) if extra else [])
        checks["dedup"] = check_dedup(orbits + extra, sub, res)
        closest = res["closest_distinct"]
        checks["spectra"] = check_spectra(orbits + extra, sub, res)
        if manifest:
            checks["extra"] = check_extra(manifest)
        checks["selftest"] = selftest(orbits, sub, res, manifest)
    checks["frozen"], frozen = check_frozen()
    gbs = gbs_coverage(orbits, sub)
    checks["gbs24"] = [f"no confirmed 24x24 cross-check: {n}" for n, ok in gbs.items() if not ok]
    tables = latex(orbits, sub, manifest, gbs)
    (HERE / "tables").mkdir(exist_ok=True)
    for name, text in tables.items():
        (HERE / "tables" / name).write_text(text, encoding="utf-8", newline="\n")
    checks["rendered"], more = rendered()
    if args.paper:
        paper = args.paper / "main.tex" if args.paper.is_dir() else args.paper
        checks["paper"] = paper_lint.check(paper, {**tables, **more}) or paper_lint.selftest(paper, {**tables, **more})
    ok = not any(checks.values())
    result = {"passed": ok, "date": time.strftime("%Y-%m-%d %H:%M"), "orbits": len(orbits), "addendum": len(sub), "extra": len(extra),
              "frozen_unchanged": frozen, "manifest_sha256": sha(MERGE / "manifest_main.json"),
              "extra_manifest_sha256": sha(args.extra) if args.extra else None, "paper_checked": bool(args.paper),
              "problems": checks, "closest_distinct_pair": closest if "dedup" in checks else None, "gbs24_confirmed": gbs,
              "wall_s": time.perf_counter() - start}
    (HERE / "PREFLIGHT.json").write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    for name, problems in checks.items():
        print(f"{'PASS' if not problems else 'FAIL'}  {name}")
        for p in problems[:20]:
            print("      ", p)
    print("      SHA-256 unchanged: " + ", ".join(f"{n}/{label}" for label, n in frozen.items()))
    if not args.paper:
        print("----  paper: not checked (no --paper given)")
    print(f"{'PREFLIGHT PASSED' if ok else 'PREFLIGHT FAILED'}: {len(orbits)} + {len(sub)} orbits"
          f"{f' + {len(extra)} extra' if extra else ''}, {result['wall_s']:.0f} s")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
