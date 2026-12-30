"""Tables for the report from data/points_*.json. Writes data/branch_summary.json and branch_summary.csv."""
from analyse import *

if __name__ == "__main__":
    out, rows = {}, ["branch,point,mu,T_inv,d_min_norm,stable_pairs,quartets,max_mod,ln_max_mod_over_T_inv,pairs"]
    for b in [f"{k}_{s}" for k in ("T49_dir1", "T49_dir2", "T43_dir1", "T43_dir2") for s in ("up", "down")]:
        r = read(HERE / f"data/points_{b}.json")
        bad = [x["file"] for x in r if "error" in x]
        r = [x for x in r if "error" not in x]
        g = lambda x: float(np.log(x["max_mod"]) / x["T_inv"])
        runs = []
        for x in r:
            k = (x["stable_pairs"], x["quartets"])
            if not runs or runs[-1][0] != k:
                runs.append([k, x["mu"], x["mu"], 0])
            runs[-1][2] = x["mu"]
            runs[-1][3] += 1
        lo, gl = min(r, key=lambda x: x["max_mod"]), min(r, key=g)
        neg = sum(p["type"] == "real" and p["re"] < 0 for x in r for p in x["pairs"])
        out[b] = {"points": len(r), "errors": bad, "mu_end": r[-1]["mu"], "mu_max": max(x["mu"] for x in r), "d_min_norm": [min(x["d_min_norm"] for x in r), r[-1]["d_min_norm"]],
                  "best_stable_pairs": max(x["stable_pairs"] for x in r), "lowest_max_mod": [lo["max_mod"], lo["mu"]], "lowest_growth_inv": [g(gl), gl["mu"]], "growth_inv_m1": g(r[0]),
                  "negative_real_pairs": neg, "worst_c2_residual": max(x["c2_residual"] for x in r), "worst_symp_M10": max(x["symp_M10"] for x in r), "sequence": [[*k, a, z, n] for (k, a, z, n) in runs]}
        rows += [f"{b},{x['file'][:-5]},{x['mu']:.17g},{x['T_inv']:.17g},{x['d_min_norm']:.17g},{x['stable_pairs']},{x['quartets']},{x['max_mod']:.17g},{g(x):.17g},{brief(x).split('|', 1)[1].strip()}" for x in r]
        print(b, {k: v for k, v in out[b].items() if k != "sequence"})
        print("    ", " -> ".join(f"{s}/5 Q{q} [{a:.5f}..{z:.5f}] n={n}" for s, q, a, z, n in out[b]["sequence"]))
    (HERE / "data/branch_summary.json").write_text(catalog.dumps(out) + "\n", encoding="utf-8")
    (HERE / "branch_summary.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
