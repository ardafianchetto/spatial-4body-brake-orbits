"""Recover raw search hits that verify.py rejects only because of 64-bit round-off.

CLI:  python verifier/rescue_hp.py [raw_dir] [--out solutions/polished_m1] [--known DIR_OR_FILE ...] [--all]

Every file that verify.py rejects is polished with build/polish_dd.exe, judged by verify_hp.py
and compared with the known orbits, which go through the same two programs. Results: the
polished JSON files, RESCUE.md and unique_orbits.json (input of survey_stability.py) in the
output directory. --all also takes the files that verify.py accepts.
"""
import argparse
import json
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

import catalog
import verify as vf
import verify_hp

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "build" / "polish_dd.exe"
# Both sides carry about 1e-15 of rounding (float fingerprints), distinct orbits differ far more.
SAME_T, SAME_FP = 1e-12, 1e-9


def polish(src, dst):
    """Returns (error text or None, brake_err_dd)."""
    dst.unlink(missing_ok=True)  # a failed run must not leave an older result behind
    run = subprocess.run([str(EXE), "--input", str(src), "--out", str(dst)], capture_output=True, text=True)
    match = re.search(r"brake_err_dd=(\S+)", run.stdout)
    error = None if run.returncode == 0 else (run.stderr or run.stdout).strip().splitlines()[-1]
    return error, float(match.group(1)) if match else None


def judge(path):
    """verify_hp report plus the endpoint fingerprints used for deduplication."""
    try:
        orbit = json.loads(Path(path).read_text(encoding="utf-8"))
        report, ends = verify_hp.verify_orbit_hp(orbit)
    except (OSError, ValueError) as exc:
        return {"error": str(exc)}
    m = np.array(orbit["masses"], float)
    R, _ = vf.scales(m, report["energy"])
    fp = [catalog.brake_fingerprint(m, np.r_[x, np.zeros(12)], R) for x in ends]
    return {"report": report, "masses": sorted(m.tolist()), "fp": fp,
            "orbit": {"G": 1.0, "masses": m.tolist(), "T": report["T"], "velocities": np.zeros((4, 3)).tolist()},
            "ends": [x.reshape(4, 3).tolist() for x in ends]}


def distance(a, b):
    """(relative T_star difference, fingerprint difference), the endpoints taken in either order."""
    Ta, Tb = a["report"]["T_star"], b["report"]["T_star"]
    fa, fb = np.array(a["fp"]), np.array(b["fp"])
    gap = min(np.abs(fa - fb).max(), np.abs(fa - fb[::-1]).max())
    return abs(Ta - Tb) / max(Ta, Tb), float(gap)


def same_orbit(a, b):
    dT, gap = distance(a, b)
    return a["masses"] == b["masses"] and dT < SAME_T and gap < SAME_FP


def table(rows):
    lines = ["| orbit | status | T* | d_min_norm | 64-bit closure | brake_err_dd | brake_err_hp | closure_pos_hp "
             "| closure_vel_hp | energy_drift_hp | wall_s | same as |", "|" + "---|" * 12]
    for r in rows:
        rep = r.get("report")
        if rep is None:
            lines.append(f"| {r['name']} | FAILED: {r['error']} |" + " |" * 10)
            continue
        lines.append(f"| {r['name']} | {rep['status']} | {rep['T_star']:.10f} | {rep['d_min_norm']:.5f} "
                     f"| {r['closure64']:.1e} | {r['brake_dd']:.1e} | {rep['brake_err_hp']:.1e} "
                     f"| {rep['closure_pos_err_hp']:.1e} | {rep['closure_vel_err_hp']:.1e} "
                     f"| {rep['energy_rel_drift_hp']:.1e} | {rep['wall_s']:.1f} | {r['same_as'] or ''} |")
    return "\n".join(lines)


def json_files(paths):
    return [f for p in paths for f in (sorted(p.glob("*.json")) if p.is_dir() else [p])]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raw_dir", nargs="?", type=Path, default=ROOT / "solutions" / "raw_m1")
    ap.add_argument("--out", type=Path, default=ROOT / "solutions" / "polished_m1")
    ap.add_argument("--known", type=Path, nargs="*", default=[ROOT / "catalog" / "m1" / "orbits"])
    ap.add_argument("--all", action="store_true", help="do not skip files that verify.py accepts")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)
    raw, known = json_files([args.raw_dir]), json_files(args.known)
    if not raw:
        print(f"ERROR: no JSON files in {args.raw_dir}", file=sys.stderr)
        return 2
    args.out.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp, ProcessPoolExecutor(args.workers) as pool, \
            ThreadPoolExecutor(args.workers) as threads:
        first = list(pool.map(catalog.verify_file, map(str, raw + known)))
        rows = []
        for i, (path, res) in enumerate(zip(raw + known, first)):
            is_known = i >= len(raw)
            if "error" in res or (res["report"]["VALID_3D_BRAKE"] and not is_known and not args.all):
                continue
            rows.append({"name": path.stem, "known": is_known, "src": path, "same_as": None,
                         "dst": (Path(tmp) if is_known else args.out) / path.name,
                         "closure64": catalog.closure_error(res["report"])})
        for r, (error, brake) in zip(rows, threads.map(lambda r: polish(r["src"], r["dst"]), rows)):
            r.update({"brake_dd": brake} if error is None else {"error": error})
        todo = [r for r in rows if "error" not in r]
        for r, res in zip(todo, pool.map(judge, [str(r["dst"]) for r in todo])):
            r.update(res)

    # Known orbits first, so that a rediscovery is marked as a duplicate of the known one.
    unique = []
    for r in sorted(rows, key=lambda r: not r["known"]):
        if "report" in r and r["report"]["VALID_3D_BRAKE_HP"]:
            twin = next((u for u in unique if same_orbit(u, r)), None)
            r["same_as"] = twin["name"] if twin else None
            if twin is None:
                unique.append(r)

    old, new = [r for r in rows if r["known"]], [r for r in rows if not r["known"]]
    valid = [r for r in new if "report" in r and r["report"]["VALID_3D_BRAKE_HP"]]
    fresh = [r for r in valid if r["same_as"] is None]
    known_unique = sum(r["known"] for r in unique)
    summary = [f"raw files {len(raw)}, polished {len(new)}, VALID_3D_BRAKE_HP {len(valid)}, "
               f"unique and new {len(fresh)}",
               f"known orbits {len(old)}, of these VALID_3D_BRAKE_HP and unique {known_unique}",
               f"unique verified orbits in total: {len(unique)}"]
    pairs = [(max(distance(a, b)), a["name"], b["name"]) for i, a in enumerate(unique) for b in unique[:i]]
    if pairs:
        gap, a, b = min(pairs)
        summary.append(f"closest pair of distinct orbits: {a} and {b}, difference {gap:.2e}")
    text = ("# High-precision rescue\n\n" + "\n".join(f"- {s}" for s in summary) + "\n\n## Rescued candidates\n\n"
            + table(new) + "\n\n## Known orbits\n\n" + table(old) + "\n")
    (args.out / "RESCUE.md").write_text(text, encoding="utf-8")
    records = [{"name": r["name"], "known": r["known"], "source": str(r["src"]), "report": r["report"],
                "orbit": r["orbit"], "ends": r["ends"]} for r in unique]
    (args.out / "unique_orbits.json").write_text(catalog.dumps(records) + "\n", encoding="utf-8")
    print(text)
    return 0 if len(valid) == len(new) else 1


if __name__ == "__main__":
    sys.exit(main())
