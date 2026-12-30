"""The three C2 axes of each D2 orbit: body pairs, irrep kept even, T/2 elements that survive masses (1, 1, m, m)."""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "catalog_merge"))
from common import *

HERE = Path(__file__).resolve().parent  # common.py has its own HERE

NAMES = {"T49": "d2_m1_T49.56357649_d0.00012", "T43": "d2_m1_T43.32138176_d0.00023"}


def analyse():
    spec, out = read(ROOT / "solutions/catalog_merge/data/spectra.json"), {}
    for key, n in NAMES.items():
        s = spec[n]["symmetry"]
        rec = read(SCAN / "records" / f"{n}.json")
        f = np.array(read(SCAN / "monodromy" / f"{n}.json")["positions_hp"], float)
        # same order of the operations as in step2_spectra.py
        ops = [(p, Q) for d, p, Q in operations([1] * 4, f, f) if d < SYM_TOL]
        rot = [(p, Q) for p, Q in ops if order_of(Q) == 2]
        g = [(p, np.array(Q)) for p, Q in s["g"]]
        g4 = next(p for p, Q in g if order_of(Q) == 4)
        g2 = [g4[g4[i]] for i in range(4)]
        axes = []
        for k, (p, _) in enumerate(rot, 1):
            pairs = [[0, p[0]], sorted(set(range(4)) - {0, p[0]})]
            block = {b["irrep"]: b["pairs"] for b in spec[n]["blocks"]}[f"B{k}"][0]
            keep = [(q, order_of(Q), round(float(np.linalg.det(Q)))) for q, Q in g if all({i in pairs[0]} == {q[i] in pairs[0]} for i in range(4))]
            axes.append({"axis": f"B{k}", "perm": p, "pairs": pairs, "seed_order": ",".join(str(i + 1) for q in pairs for i in q), "is_g_squared": p == g2,
                         "irrep_pair": block, "surviving_half_shifts": keep,
                         "swaps_pairs_spatially": [q for q, _ in ops if q[0] in pairs[1]], "swaps_pairs_with_half_shift": [q for q, _ in g if all(q[i] in pairs[1] for i in pairs[0])]})
        out[key] = {"name": n, "group": s["space_time"], "axes": axes}
    return out


if __name__ == "__main__":
    a = analyse()
    for k, v in a.items():
        print(k, v["group"])
        for x in v["axes"]:
            print("  ", x["axis"], "g^2" if x["is_g_squared"] else "   ", x["pairs"], x["seed_order"], x["irrep_pair"]["type"], round(x["irrep_pair"]["modulus"], 4), round(x["irrep_pair"]["angle_deg"], 3), "| surviving T/2:", x["surviving_half_shifts"], "| spatial swap", len(x["swaps_pairs_spatially"]))
    (HERE / "data/axes.json").write_text(json.dumps(a, indent=1, default=float) + "\n", encoding="utf-8")
