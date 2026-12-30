"""24x24 GBS cross-check (followup_d2.cross_check, unchanged) of every judged point; no dd Taylor code, no variational equations."""
import certify_points
from certify_points import *

if __name__ == "__main__":
    store = HERE / "data/cross_check.json"
    out = read(store) if store.exists() else {}
    todo = {n: HERE / f"verified/orbits/{n}.json" for n in ("T49_dir1_m1.1", "T49_dir2_m1.005", "T43_dir2_m1.15", "T43_dir1_m1.335")}
    todo |= {"T49_dir1_m1.01_direct": HERE / "points/T49_dir1_up_direct.json", "T49_dir2_m1.01_direct": HERE / "points/T49_dir2_up_direct.json"}
    with ProcessPoolExecutor(10) as pool:
        for n, path in todo.items():
            if n not in out:
                with tempfile.TemporaryDirectory() as tmp:
                    sp = shp.run((str(path), str(Path(tmp) / "M.json"), False))
                out[n] = fu.cross_check(pool, path, sp)
                store.write_text(catalog.dumps(out) + "\n", encoding="utf-8")
                print(n, {k: out[n].get(k) for k in ("confirmed", "max_rel_diff", "n_elliptic_pairs", "elliptic_angles_deg", "rel_symp_err_M10", "spectrum_warning", "wall_s")}, flush=True)
