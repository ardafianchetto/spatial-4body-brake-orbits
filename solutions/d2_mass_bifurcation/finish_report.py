"""Fills the cross-check table of BIFURCATION_REPORT.md from data/cross_check.json."""
from analyse import *

if __name__ == "__main__":
    c = read(HERE / "data/cross_check.json")
    t = ["| orbit | stable pairs | elliptic angles (deg) | largest rel. difference of the moduli | symplectic error of M_10 (GBS) | confirmed |", "|---|---|---|---|---|---|"]
    for n, r in c.items():
        t.append(f"| {n} | {r['n_elliptic_pairs']}/5 | {', '.join(f'{a:.3f}' for a in sorted(r['elliptic_angles_deg']))} | {r['max_rel_diff']:.1e} | {r['rel_symp_err_M10']:.1e} | {'yes' if r['confirmed'] else 'NO'} |")
    p = HERE / "BIFURCATION_REPORT.md"
    s = p.read_text(encoding="utf-8")
    s = s.replace("@@CROSS@@", "\n".join(t))
    s = s.replace("@@COUNT@@", "Six judged orbits in total: four by the standard route, two by the direct route.")
    s = s.replace("- Five different orbits are `VALID_3D_BRAKE_HP` by the unchanged `verify_hp.py`, plus two more at m = 1.01 with a caveat (section 6).", "- Six orbits with m != 1 are `VALID_3D_BRAKE_HP` by the unchanged `verify_hp.py`; two of them (m = 1.01) with a caveat (section 6).")
    p.write_text(s, encoding="utf-8")
    print(len(c), all(r["confirmed"] for r in c.values()), "@@" in s)
    print("\n".join(t))
