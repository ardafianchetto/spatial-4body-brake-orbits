"""24x24 GBS cross-check of the D2 orbits that followup_d2.py did not cross-check.

Uses cross_check() of solutions/d2_scan_1024/followup_d2.py unchanged (50-digit GBS central differences, no dd
Taylor code, no variational equations). Resumable: crosscheck_rest.json is rewritten after every orbit.
CLI:  python crosscheck_rest.py [--workers 6]
"""
import sys

sys.dont_write_bytecode = True
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCAN = HERE.parents[0] / "d2_scan_1024"
sys.path.insert(0, str(SCAN))
import followup_d2 as fu

OUT = HERE / "crosscheck_rest.json"

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    records = [fu.read(p) for p in sorted((SCAN / "records").glob("*.json"))]
    todo = [r for r in records if fu.valid(r) and "cross_check" not in r]
    done = fu.read(OUT) if OUT.exists() else {}
    fu.say(f"{len(todo)} orbits without a 24x24 cross-check, {len(done)} already done here")
    with ProcessPoolExecutor(args.workers) as pool:
        for r in sorted(todo, key=lambda r: r["spectrum"]["max_floquet_mod"]):
            if r["name"] in done:
                continue
            c = fu.cross_check(pool, SCAN / "polished" / f"{r['name']}.json", r["spectrum"])
            done[r["name"]] = c
            fu.write(OUT, done)
            fu.say(f"{r['name']}: {'CONFIRMED' if c['confirmed'] else 'NOT CONFIRMED'}, stable_pairs "
                   f"{c['n_elliptic_pairs']}/5, max_mod {max(c['pair_moduli']):.12g}, "
                   f"rel. diff {c.get('max_rel_diff', float('nan')):.1e}, symp {c['rel_symp_err']:.1e}, {c['wall_s']:.0f} s")
    fu.say(f"confirmed {sum(c['confirmed'] for c in done.values())}/{len(done)}")
