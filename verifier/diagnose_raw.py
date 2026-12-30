"""X-ray of raw search hits: which verify.py rule rejects each file, and by how much.

CLI:  python verifier/diagnose_raw.py [raw_dir] [--extra-dir solutions] [--workers 8] [--probe]

Diagnosis only: verify.py stays the sole authority and its thresholds are read, not repeated.
--probe also runs build/search_c2.exe for a few seconds on windows that end before T* = 32.
"""
import argparse
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import catalog
import verify as vf

ROOT = Path(__file__).resolve().parents[1]
SEARCH_SRC = ROOT / "src" / "search_c2.cpp"
SEARCH_EXE = ROOT / "build" / "search_c2.exe"
NEAR_MISS = (vf.POS_TOL, 1e-6)  # closure_err band of "good orbit, amplified round-off"


# ---------------------------------------------------------------- rules

def failed_rules(rep):
    """Names of all VALID_3D_BRAKE conditions that this verify.py report violates."""
    if "pos_closure_norm" not in rep:
        return ["integration"]
    # Written as 'not (x < tol)' so that a NaN counts as a failure, as in verify.py.
    checks = {
        "closure_err": rep["pos_closure_norm"] < vf.POS_TOL and rep["vel_closure_norm"] < vf.VEL_TOL,
        "energy_drift": rep["energy_drift"] < vf.ENERGY_TOL,
        "d_min": rep["d_min_norm"] > vf.DMIN_TOL,
        "v0": rep["initial_speed_norm"] < vf.V0_TOL,
        "brake_err": rep["brake_error_norm"] < vf.BRAKE_TOL,
        "not_primitive": rep["primitive_period"],
        "planar": rep["is_3d_spatial"],
    }
    failed = [name for name, ok in checks.items() if not ok]
    assert bool(failed) != rep["VALID_3D_BRAKE"], "rule list is out of step with verify.py"
    return failed


def analyze_extra(path):
    """verify_file plus the Floquet spectrum, whether or not the judge accepts the orbit."""
    result = catalog.verify_file(path)
    if "error" not in result:
        orbit = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        result["stability"] = catalog.analyze(orbit)
    return result


# ---------------------------------------------------------------- reports

def print_rejections(results):
    unreadable = [r for r in results if "error" in r]
    checked = [(r, failed_rules(r["report"])) for r in results if "error" not in r]
    rejected = [(r, f) for r, f in checked if f]
    print(f"files={len(results)} valid={len(checked) - len(rejected)} "
          f"rejected={len(rejected)} unreadable={len(unreadable)}")
    if not rejected:
        return

    print("\nrejected files, by the exact set of violated rules")
    for rules, n in Counter(" + ".join(f) for _, f in rejected).most_common():
        print(f"  {n:3d}  {rules}")
    print("violations per rule (a file can violate several)")
    for rule, n in Counter(x for _, f in rejected for x in f).most_common():
        print(f"  {n:3d}  {rule}")

    measured = [(r, f) for r, f in rejected if f != ["integration"]]
    if not measured:
        return
    print("rejected files, distribution")
    for label, get in (("closure_err", catalog.closure_error),
                       ("brake_err", lambda rep: rep["brake_error_norm"]),
                       ("d_min_norm", lambda rep: rep["d_min_norm"])):
        x = np.array([get(r["report"]) for r, _ in measured])
        print(f"  {label:<12} min={x.min():.3e} median={np.median(x):.3e} max={x.max():.3e}")
    lo, hi = NEAR_MISS
    near = sum(f == ["closure_err"] and lo <= catalog.closure_error(r["report"]) <= hi for r, f in measured)
    print(f"  closure_err is the only violation and lies in [{lo:g}, {hi:g}]: {near}/{len(rejected)}")

    print("\n  closure_err  brake_err  d_min_norm  T*         violated rules")
    for r, f in sorted(measured, key=lambda rf: catalog.closure_error(rf[0]["report"])):
        rep = r["report"]
        print(f"  {catalog.closure_error(rep):.3e}    {rep['brake_error_norm']:.2e}   {rep['d_min_norm']:.5f}"
              f"     {rep['T_star']:.5f}   {' + '.join(f)}")


def print_extras(results):
    print("\nother orbits (continuation results)")
    for r in results:
        name = Path(r["source"]).stem
        if "error" in r:
            print(f"  {name}: unreadable: {r['error']}")
            continue
        rep, s = r["report"], r["stability"]
        failed = failed_rules(rep)
        print(f"  {name}: {rep['status']}" + (f", violates {' + '.join(failed)}" if failed else ""))
        if failed != ["integration"]:
            print(f"    T*={rep['T_star']:.8f} T_inv={rep['T_inv']:.8f} closure_err={catalog.closure_error(rep):.3e} "
                  f"brake_err={rep['brake_error_norm']:.2e} d_min_norm={rep['d_min_norm']:.5f}")
        print(f"    stable_pairs={catalog.stable_pairs(s)} pair_moduli=[{catalog.format_moduli(s)}] "
              f"angles_deg={[round(a, 3) for a in s['elliptic_angles_deg']]}")


def number(pattern, text):
    match = re.search(pattern, text)
    if not match:
        raise ValueError(f"{SEARCH_SRC.name} changed: no match for {pattern!r}")
    return [float(x) for x in match.groups()]


def print_period_window(results):
    src = SEARCH_SRC.read_text(encoding="utf-8")
    cap, = number(r"double tstar_max = ([\d.]+);", src)
    trigger, = number(r"double trigger = ([\d.]+);", src)
    rho0, = number(r"const double rho = ([\d.]+) \+", src)
    z0, dz = number(r"([\d.]+) \+ ([\d.]+) \* w, 0\.0\}", src)
    pts = []
    for r in results:
        if "report" in r and "T_star" in r["report"]:
            p = np.array(json.loads(Path(r["source"]).read_text(encoding="utf-8-sig"))["positions"])
            pts.append((r["report"]["T_star"], np.hypot(*p[2, :2]), abs(p[0, 2])))
    print(f"\nperiod window of {SEARCH_SRC.name} (defaults)")
    print(f"  tstar_max={cap:g} caps T_HALF |E|^1.5, so the scan covers full periods 0 < T* <= {2 * cap:g}; "
          f"refinement may reach {4 * cap:g}. There is no lower bound.")
    print(f"  seed box: rho in [{rho0:g}, 1] (m=1), z1 in [{z0:g}, {z0 + dz:g}]; trigger={trigger:g}")
    if pts:
        T, rho, z = np.array(pts).T
        print(f"  hits: T* in [{T.min():.4f}, {T.max():.4f}], rho in [{rho.min():.3f}, {rho.max():.3f}], "
              f"z1 in [{z.min():.3f}, {z.max():.3f}]")


def probe():
    """Short runs of the search engine; hits go to a temporary directory."""
    print("\nprobe: windows below T* = 32 against the default window")
    for cap, trigger, count in ((16, 0.25, 100000), (16, 1.0, 3000), (20, 0.25, 5000)):
        with tempfile.TemporaryDirectory() as tmp:
            text = subprocess.run([str(SEARCH_EXE), "--tstar-max", str(cap), "--trigger", str(trigger),
                                   "--count", str(count), "--out", tmp],
                                  capture_output=True, text=True, check=True).stdout
        found = [float(x) for x in re.findall(r"T\*=([\d.]+)", text)]
        n = {k: int(re.search(rf"{k}\s*[:=]\s*(\d+)", text).group(1)) for k in ("collision", "candidates")}
        print(f"  scan T* <= {2 * cap}, trigger {trigger:g}, {count} seeds: collision aborts {n['collision']}, "
              f"candidates {n['candidates']}, orbits {len(found)}"
              + (f", shortest T* = {min(found):.4f}" if found else ""))


# ---------------------------------------------------------------- CLI

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raw_dir", nargs="?", type=Path, default=ROOT / "solutions" / "raw_m1")
    ap.add_argument("--extra-dir", type=Path, default=ROOT / "solutions",
                    help="its non-search JSON files (asym_*, bridge_*, ...) are reported separately")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--probe", action="store_true", help="also run search_c2.exe on short windows")
    args = ap.parse_args(argv)
    raw = sorted(map(str, args.raw_dir.glob("*.json")))
    extras = sorted(str(p) for p in args.extra_dir.glob("*.json") if not p.name.startswith("c2_"))
    if not raw:
        print(f"ERROR: no JSON files in {args.raw_dir}", file=sys.stderr)
        return 2
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        extra_jobs = [pool.submit(analyze_extra, p) for p in extras]
        results = list(pool.map(catalog.verify_file, raw))
        extra_results = [job.result() for job in extra_jobs]
    print_rejections(results)
    print_extras(extra_results)
    print_period_window(results)
    if args.probe:
        probe()
    return 0


if __name__ == "__main__":
    sys.exit(main())
