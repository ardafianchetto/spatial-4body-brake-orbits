"""Points near m = 1 whose polish stops just above the 1e-26 acceptance of polish_dd.exe (unchanged): the same orbit is offered with
relabelled equal bodies and in other length units. Successful variants go through certify_points.py's checks. Appends to data/verified.json."""
import shutil

import certify_points as cp
from certify_points import *
from rescue_hp import polish

PERMS = ([0, 1, 2, 3], [1, 0, 2, 3], [0, 1, 3, 2], [1, 0, 3, 2])
SCALES = (0.8, 0.9, 1.0, 1.15, 1.3, 1.6)


def attempt(job):
    branch, mu, perm, c = job
    seed = read(HERE / f"points/{branch}_near{mu}.json")
    orbit = {"name": f"{branch[:-3]}_m{mu}", "G": 1.0, "masses": [1.0, 1.0, mu, mu], "T": seed["T"], "positions": np.array(seed["positions"])[perm].tolist(), "velocities": np.zeros((4, 3)).tolist()}
    tag = f"{branch}_{mu}_{''.join(map(str, perm))}_{c}"
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = Path(tmp) / f"{tag}.json", Path(tmp) / f"{tag}_out.json"
        src.write_text(catalog.dumps(scaled(orbit, c)), encoding="utf-8")
        error, err = polish(src, dst)
        if not error:
            (HERE / "verified/polish_retry").mkdir(parents=True, exist_ok=True)
            shutil.copy(dst, HERE / f"verified/polish_retry/{tag}.json")
    return job, error, err


def finish(job):
    (branch, mu, perm, c), tried = job
    name = f"{branch[:-3]}_m{mu}"
    path = HERE / "verified/orbits" / f"{name}.json"
    data = read(HERE / f"verified/polish_retry/{branch}_{mu}_{''.join(map(str, perm))}_{c}.json")
    path.write_text(catalog.dumps({**data, "name": name}) + "\n", encoding="utf-8")
    res = sh.judge(str(path))
    rec = {"name": name, "valid": "error" not in res and bool(res["report"]["VALID_3D_BRAKE_HP"]), "attempts": tried, "variant": {"perm": perm, "scale": c}, **res}
    if "error" not in res:
        mono = HERE / "verified/monodromy"
        rec["spectrum"] = shp.run((str(path), str(mono / f"{name}.json"), False))
        rec["spectrum_half"] = shp.run((str(path), str(mono / f"{name}_half.json"), True))
        rec["blocks"] = spectrum(path)
        rec["symmetry"] = symmetry([1.0, 1.0, mu, mu], *[np.array(x, float) for x in rec["ends"]])
    return name, rec


if __name__ == "__main__":
    # usage: retry_near_one.py [branch:mu ...]; only the first accepted mu of each branch is kept
    todo = [(a.split(":")[0], float(a.split(":")[1])) for a in sys.argv[1:]] or [("T49_dir1_up", 1.01), ("T49_dir1_up", 1.02), ("T49_dir2_up", 1.01)]
    for b, mu in todo:
        at(b, mu, f"near{mu}")
    jobs = [(b, mu, p, c) for b, mu in todo for p in PERMS for c in (SCALES if len(todo) < 4 else (0.9, 1.0))]
    store = HERE / "data/verified.json"
    with ProcessPoolExecutor(9) as pool:
        res = list(pool.map(attempt, jobs))
        good, out = [], {}
        for b, mu in todo:
            r = [x for x in res if x[0][:2] == (b, mu)]
            ok = [x for x in r if x[1] is None]
            errs = sorted(x[2] for x in r if x[2] is not None)
            print(b, mu, f"accepted {len(ok)}/{len(r)}; brake_err_dd {errs[0]:.2e} .. {errs[-1]:.2e}")
            if ok and b not in [g[0][0] for g in good]:
                best = min(ok, key=lambda x: x[2])
                good.append((best[0], {"variants": len(r), "accepted": len(ok), "brake_err_dd": best[2]}))
        for n, rec in pool.map(finish, good):
            out[n] = rec
            print(n, "VALID_HP" if rec["valid"] else "INVALID", rec["variant"])
            if "report" in rec:
                print("  ", {k: v for k, v in rec["report"].items() if not isinstance(v, (list, dict))})
                print("  ", brief(rec["blocks"]))
                print("  ", {k: rec["symmetry"][k] for k in ("spatial", "half_shift", "shift_orders", "shift_det", "half_distance", "smallest_rejected")})
                print("  ", [[rec[s].get(k) for k in (*shp.COUNTS, "max_floquet_mod", "spectrum_warning", "error")] for s in ("spectrum", "spectrum_half")])
    out = read(store) | out
    store.write_text(catalog.dumps(out) + "\n", encoding="utf-8")
