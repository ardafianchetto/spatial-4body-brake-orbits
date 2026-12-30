"""Floquet survey of the unique orbits written by rescue_hp.py.

CLI:  python verifier/survey_stability.py <unique_orbits.json> [--workers 8] [--top 10]

Every orbit is analysed twice with stability.py, starting at its two brake points (t = 0 and
t = T/2). Both monodromy matrices are similar, so their spectra must agree; the difference
measures the 64-bit error of the expanding multipliers. A pairing warning alone, marked (!),
concerns the smallest contracting multipliers, which drown in round-off when max_mod is large.
Writes STABILITY.md next to the input.
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import catalog

COUNTS = ("n_elliptic_pairs", "n_hyperbolic_pairs", "n_loxodromic_quartets")


def analyze(record):
    runs = [catalog.analyze(dict(record["orbit"], name=record["name"], positions=p)) for p in record["ends"]]
    a, b = runs
    moduli = [np.array(r["pair_moduli"]) for r in runs]
    same = all(a[k] == b[k] for k in COUNTS) and moduli[0].shape == moduli[1].shape
    return {"name": record["name"], "report": record["report"], "stability": a, "other_end": b,
            "end_diff": float(np.abs(moduli[0] / moduli[1] - 1).max()) if same else None}


def table(rows):
    lines = ["| orbit | T* | T_inv | d_min_norm | stable_pairs | quartets | max_mod | pair_moduli | angles_deg "
             "| class | ends differ by |", "|" + "---|" * 11]
    for r in rows:
        s, v = r["stability"], r["report"]
        diff = "TYPE MISMATCH" if r["end_diff"] is None else f"{r['end_diff']:.1e}"
        lines.append(f"| {r['name']} | {v['T_star']:.6f} | {v['T_inv']:.6f} | {v['d_min_norm']:.5f} "
                     f"| {catalog.stable_pairs(s)} | {s['n_loxodromic_quartets']} | {s['max_floquet_mod']:.6g} "
                     f"| {catalog.format_moduli(s)} | {', '.join(f'{x:.3f}' for x in s['elliptic_angles_deg'])} "
                     f"| {s['stability_class']} | {diff} |")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("unique", type=Path, help="unique_orbits.json")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--top", type=int, default=10)
    args = ap.parse_args(argv)
    try:
        records = json.loads(args.unique.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(analyze, records))
    rows.sort(key=lambda r: (-r["stability"]["n_elliptic_pairs"], r["stability"]["max_floquet_mod"]))
    counts = np.bincount([r["stability"]["n_elliptic_pairs"] for r in rows], minlength=6)
    doubtful = [r["name"] for r in rows if r["end_diff"] is None or r["end_diff"] > 1e-3]
    noisy = sum(any(r[k]["spectrum_warning"] for k in ("stability", "other_end")) for r in rows)
    head = [f"orbits: {len(rows)}",
            "elliptic pairs: " + ", ".join(f"{k}/5: {n}" for k, n in enumerate(counts)),
            f"orbits with a Krein quartet: {sum(r['stability']['n_loxodromic_quartets'] > 0 for r in rows)}",
            f"smallest max_mod: {min(r['stability']['max_floquet_mod'] for r in rows):.6g}",
            f"spectrum uncertain (the two ends differ in type or by more than 1e-3): {', '.join(doubtful) or 'none'}",
            f"largest difference between the ends: {max(r['end_diff'] or 0.0 for r in rows):.1e}",
            f"orbits with a spectrum_warning at one end or both: {noisy}"]
    text = "# Floquet survey\n\n" + "\n".join(f"- {h}" for h in head) + "\n\n"
    (args.unique.parent / "STABILITY.md").write_text(text + table(rows) + "\n", encoding="utf-8")
    print(text + table(rows[:args.top]))
    print(f"\nsmallest max_mod\n\n{table(sorted(rows, key=lambda r: r['stability']['max_floquet_mod'])[:args.top])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
