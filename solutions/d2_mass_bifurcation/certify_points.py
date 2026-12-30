"""Representatives: unchanged polish_dd.exe + verify_hp.py (stability_hunt.certify), 50-digit spectra from both brake points,
symmetry from both brake shapes, 24x24 GBS cross-check. usage: certify_points.py [--cross-check]"""
import sys
from concurrent.futures import ProcessPoolExecutor

from analyse import *
from refine import at

sys.path.insert(0, str(HERE.parent / "d2_scan_1024"))
import followup_d2 as fu

REPS = {"T49_dir1_m1.01": ("T49_dir1_up", 1.01), "T49_dir1_m1.1": ("T49_dir1_up", 1.1), "T49_dir2_m1.01": ("T49_dir2_up", 1.01),
        "T43_dir1_m1.335": ("T43_dir1_up", 1.335), "T43_dir2_m1.15": ("T43_dir2_up", 1.15)}


def scaled(orbit, c):
    """r -> c r, T -> c^1.5 T at the same masses: the same orbit in other units."""
    return {**orbit, "T": orbit["T"] * c**1.5, "positions": (c * np.array(orbit["positions"])).tolist()}


def rep(name):
    branch, mu = REPS[name]
    seed = read(at(branch, mu, "rep"))
    orbit = {"name": name, "G": 1.0, "masses": [1.0, 1.0, mu, mu], "T": seed["T"], "positions": seed["positions"], "velocities": np.zeros((4, 3)).tolist()}
    tried = []
    for c in (1.0, 1.1, 1.2, 1.35, 1.5):
        rec = sh.certify((name, scaled(orbit, c), str(HERE / "verified"), True))
        tried.append({"scale": c, "error": rec.get("error")})
        if "error" not in rec:
            break
    rec["attempts"] = tried
    if "error" in rec:
        return name, rec
    path = HERE / "verified/orbits" / f"{name}.json"
    (HERE / "verified/monodromy").mkdir(exist_ok=True)
    rec["spectrum"] = shp.run((str(path), str(HERE / "verified/monodromy" / f"{name}.json"), False))
    rec["spectrum_half"] = shp.run((str(path), str(HERE / "verified/monodromy" / f"{name}_half.json"), True))
    rec["blocks"] = spectrum(path)
    rec["symmetry"] = symmetry(orbit["masses"], *[np.array(x, float) for x in rec["ends"]])
    return name, rec


if __name__ == "__main__":
    store = HERE / "data/verified.json"
    with ProcessPoolExecutor(10) as pool:
        if "--cross-check" not in sys.argv:
            out = dict(pool.map(rep, REPS))
            store.write_text(catalog.dumps(out) + "\n", encoding="utf-8")
            for n, r in out.items():
                print(n, "VALID_HP" if r["valid"] else "INVALID", r["attempts"])
                if "error" not in r:
                    print("  ", {k: v for k, v in r["report"].items() if not isinstance(v, (list, dict))})
                    print("  ", brief(r["blocks"]))
                    print("  ", {k: r["symmetry"][k] for k in ("spatial", "half_shift", "shift_orders", "shift_det", "space_time", "half_distance", "largest_accepted", "smallest_rejected")})
                    print("  ", "T/2 types", r["half"], "| warnings", r["spectrum"].get("spectrum_warning"), r["spectrum_half"].get("spectrum_warning"), [r["spectrum"][k] for k in shp.COUNTS])
        else:
            out = read(store)
            for n in sorted(out, key=lambda n: -out[n]["blocks"]["stable_pairs"]):
                if "error" not in out[n] and "cross_check" not in out[n]:
                    out[n]["cross_check"] = fu.cross_check(pool, HERE / "verified/orbits" / f"{n}.json", out[n]["spectrum"])
                    store.write_text(catalog.dumps(out) + "\n", encoding="utf-8")
                    print(n, out[n]["cross_check"], flush=True)
