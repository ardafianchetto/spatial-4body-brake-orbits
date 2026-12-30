"""Polish and judge a set of orbits, one directory with every high-precision file.

CLI:  python verifier/certify_hp.py [sources ...] [--out solutions/certified] [--workers 8]

A source is an orbit JSON file or a unique_orbits.json written by rescue_hp.py. Every orbit goes
through build/polish_dd.exe and verify_hp.py, whatever verify.py says about it. Writes
<out>/orbits/<name>.json (32 digits) and <out>/certified.json, the input of audit_dedup.py and
stability_hp.py. Exit 1 if any orbit is not VALID_3D_BRAKE_HP; it is listed, never dropped.
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import catalog
from rescue_hp import ROOT, judge, polish

SOLUTIONS = ROOT / "solutions"
SOURCES = [SOLUTIONS / "polished_m1_trig1" / "unique_orbits.json",
           SOLUTIONS / "asym_m004_10_09_08_07.json", SOLUTIONS / "asym_m005_10_09_08_07.json"]


def collect(sources):
    """[(name, orbit file)], the records of a unique_orbits.json expanded."""
    found = []
    for path in sources:
        data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        if isinstance(data, list):
            found += [(r["name"], ROOT / r["source"].replace("\\", "/")) for r in data]
        else:
            found.append((Path(path).stem, Path(path)))
    found = [(name.removesuffix("_hp"), path) for name, path in found]
    if len({name for name, _ in found}) != len(found):
        raise ValueError("two sources have the same name")
    return found


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("sources", nargs="*", type=Path, default=SOURCES)
    ap.add_argument("--out", type=Path, default=SOLUTIONS / "certified")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)
    try:
        jobs = collect(args.sources)
    except (OSError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    orbits = args.out / "orbits"
    orbits.mkdir(parents=True, exist_ok=True)
    files = [orbits / f"{name}.json" for name, _ in jobs]
    with ThreadPoolExecutor(args.workers) as threads:
        polished = list(threads.map(lambda job, dst: polish(job[1], dst), jobs, files))
    records, failed = [], []
    with ProcessPoolExecutor(args.workers) as pool:
        good = [k for k, (error, _) in enumerate(polished) if error is None]
        judged = dict(zip(good, pool.map(judge, [str(files[k]) for k in good])))
    for k, ((name, source), (error, brake)) in enumerate(zip(jobs, polished)):
        result = judged.get(k, {"error": error})
        if "error" in result or not result["report"]["VALID_3D_BRAKE_HP"]:
            failed.append(name)
            print(f"NOT VALID {name}: {result.get('error') or result['report']}")
            continue
        records.append({"name": name, "source": str(source), "brake_err_dd": brake, "report": result["report"],
                        "orbit": result["orbit"], "ends": result["ends"]})
    (args.out / "certified.json").write_text(catalog.dumps(records) + "\n", encoding="utf-8")
    print(f"{len(jobs)} orbits, VALID_3D_BRAKE_HP {len(records)}, failed {len(failed)}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
