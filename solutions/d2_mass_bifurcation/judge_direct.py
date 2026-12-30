"""verify_hp.py (unchanged) applied directly to branch_dd points that polish_dd.exe does not accept (its floor is above 1e-26 there)."""
from analyse import *
from refine import at

if __name__ == "__main__":
    out = {}
    names = {"T49_dir1_m1.01_direct": ("T49_dir1_up", 1.01), "T49_dir2_m1.01_direct": ("T49_dir2_up", 1.01)}
    files = [at(b, mu, "direct") for b, mu in names.values()]
    with ProcessPoolExecutor(2) as pool:
        for n, f, res, sp in zip(names, files, pool.map(sh.judge, map(str, files)), pool.map(spectrum, map(str, files))):
            out[n] = {"file": f.name, "blocks": sp, **res}
            if "report" in res:
                mu = names[n][1]
                out[n]["symmetry"] = symmetry([1.0, 1.0, mu, mu], *[np.array(x, float) for x in res["ends"]])
                r = res["report"]
                print(n, r["status"], {k: r[k] for k in ("closure_pos_err_hp", "closure_vel_err_hp", "brake_err_hp", "energy_rel_drift_hp", "d_min_norm", "T_inv", "primitive_period")})
                print("  ", brief(sp), {k: out[n]["symmetry"][k] for k in ("spatial", "half_shift", "shift_orders", "shift_det", "half_distance", "smallest_rejected")})
            else:
                print(n, res)
    (HERE / "data/judged_direct.json").write_text(catalog.dumps(out) + "\n", encoding="utf-8")
