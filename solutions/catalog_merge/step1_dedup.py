"""Inventory of every orbit file in the 627-FILE baseline, two-ended comparison, unique judged registry."""
from common import *
import hashlib
from concurrent.futures import ProcessPoolExecutor


def half(path):
    try:
        return ad.record_of(read(ROOT / path), path)
    except ValueError as exc:
        return {"name": path, "error": str(exc)}


def main():
    base = read(SCAN / "sha256_baseline.json")["files"]
    hp, o64 = [], []
    for f in base:
        if f.endswith(".json"):
            d = read(ROOT / f)
            if isinstance(d, dict) and "positions" in d and "M" not in d:
                (hp if "positions_hp" in d else o64).append((f, d))
    print("baseline files", len(base), "| orbit files: hp", len(hp), "64-bit", len(o64))

    key = lambda d: hashlib.sha256(json.dumps([d["masses_hp"], d["positions_hp"], d["T_hp"]]).encode()).hexdigest()
    first = {}
    for f, d in hp:
        first.setdefault(key(d), f)
    with ProcessPoolExecutor(10) as pool:
        recs = {r["name"]: r for r in pool.map(half, first.values())}
    print("distinct hp start states", len(first), "without T/2 brake point:", [r for r in recs.values() if "error" in r])

    scan = read(SCAN / "results.json")["unique"]
    sub = read(SCAN / "rescue_T54" / "record.json")
    new = [*scan, sub]
    rows = []
    for r in new:
        m = r["orbit"]["masses"]
        hits, best = [], []
        for f, d in hp:
            o = recs[first[key(d)]]
            four = {f"{'0T'[i]}{'0T'[j]}": ad.shape_distance(m, r["ends"][i], o["orbit"]["masses"], o["ends"][j])
                    for i in (0, 1) for j in (0, 1)}
            best.append((min(four.values()), f, four, abs(o["report"]["T_inv"] / r["report"]["T_inv"] - 1)))
        for f, d in o64:  # a brake shape fixes the orbit: a stored start equals one of the two ends or it is another orbit
            four = {f"{'0T'[i]}0": ad.shape_distance(m, r["ends"][i], d["masses"], d["positions"]) for i in (0, 1)}
            best.append((min(four.values()), f, four, None))
        best.sort(key=lambda b: b[0])
        same = [b for b in best if b[0] < ad.SAME_SHAPE]
        other = next(b for b in best if b[0] >= ad.SAME_SHAPE)
        near_T = [b for b in best if b[3] is not None and b[3] < 1e-6 and b not in same]
        rows.append({"name": r["name"], "compared": sum(np.isfinite(b[0]) for b in best), "incomparable_masses": sum(not np.isfinite(b[0]) for b in best),
                     "same": [{"file": b[1], "distance": b[0], "ends": b[2], "dT_inv_rel": b[3]} for b in same],
                     "nearest_other": {"file": other[1], "distance": other[0]}, "same_T_other_shape": [b[1] for b in near_T]})
        print(r["name"], "| same:", len(same), sorted({str(Path(b[1]).parent) for b in same}), "max d", f"{max((b[0] for b in same), default=0):.1e}",
              "| nearest other", f"{other[0]:.4f}", other[1], "| same T other shape", len(near_T))

    # registry of judged orbits: certified first, then the new ones, then the judged orbits outside the catalogue
    reg = []

    def add(collection, r, path):
        twin = next(((ad.orbit_distance(r, o)[0], o["name"]) for o in reg if ad.orbit_distance(r, o)[0] < ad.SAME_SHAPE), None)
        if twin:
            dup.append({"collection": collection, "name": r["name"], "same_as": twin[1], "distance": twin[0]})
        else:
            reg.append({"name": r["name"], "collection": collection, "file": path, "sha256": hashlib.sha256((ROOT / path).read_bytes()).hexdigest(),
                        "report": r["report"], "orbit": r["orbit"], "ends": r["ends"]})

    dup = []
    for r in read(ROOT / "solutions/certified/certified.json"):
        add("certified", r, f"solutions/certified/orbits/{r['name']}.json")
    for r in scan:
        add("d2_scan_1024", r, f"solutions/d2_scan_1024/polished/{r['name']}.json")
    for r in read(ROOT / "solutions/asymmetric_extreme/certified.json"):
        add("asymmetric_extreme", r, f"solutions/asymmetric_extreme/orbits/{r['name']}.json")
    for b in sorted((ROOT / "solutions/stability_hunt/stage1_hierarchical/branches").glob("*.json")):
        for r in read(b).get("judged", []):
            assert r["valid"] and r["report"]["VALID_3D_BRAKE_HP"]
            add("stability_hunt", r, f"solutions/stability_hunt/stage1_hierarchical/orbits/{r['name']}.json")
    assert all(r["report"]["VALID_3D_BRAKE_HP"] for r in reg)
    import collections
    print("registry", len(reg), collections.Counter(r["collection"] for r in reg))
    for d in dup:
        print("  dup", d)
    # every hp file of the baseline must be in the registry or be reported
    miss = [(f, min((ad.orbit_distance(recs[k], o)[0], o["name"]) for o in reg)) for f in first.values() if (k := f)
            and min(ad.orbit_distance(recs[k], o)[0] for o in reg) >= ad.SAME_SHAPE]
    print("hp files outside the registry", miss)
    # 64-bit files: which are represented
    m64 = []
    for f, d in o64:
        q = min((ad.shape_distance(d["masses"], d["positions"], o["orbit"]["masses"], e), o["name"]) for o in reg for e in o["ends"])
        if q[0] >= ad.SAME_SHAPE:
            m64.append((f, q[0] if np.isfinite(q[0]) else None, d["masses"]))
    print("64-bit files outside the registry", len(m64)); [print("  ", x) for x in m64]
    write("data/dedup.json", {"baseline_files": len(base), "orbit_files_hp": len(hp), "orbit_files_64bit": len(o64), "distinct_hp_states": len(first),
                              "new_against_all": rows, "duplicates_in_collections": dup, "hp_outside": miss, "files64_outside_registry": m64})
    write("data/registry.json", reg + [{"name": SUB, "collection": "sub_threshold", "file": f"solutions/d2_scan_1024/rescue_T54/polished/{SUB}.json",
                                        "sha256": hashlib.sha256((SCAN / "rescue_T54/polished" / f"{SUB}.json").read_bytes()).hexdigest(),
                                        "report": sub["report"], "orbit": sub["orbit"], "ends": sub["ends"]}])
    # step 2: symmetry of every stored orbit file, both ends where known
    sym = []
    for f, d in hp:
        o = recs[first[key(d)]]
        s = symmetry(o["orbit"]["masses"], *o["ends"])
        sym.append((f, "hp", s))
    for f, d in o64:
        s = symmetry(d["masses"], d["positions"], d["positions"])
        sym.append((f, "64", s))
    print("all files:", collections.Counter((k, s["spatial"]) for _, k, s in sym))
    print("largest accepted hp/64", *(f"{max(s['largest_accepted'] for _, k, s in sym if k == q):.2e}" for q in ("hp", "64")),
          "smallest rejected", min((s["smallest_rejected"], f) for f, _, s in sym if s["smallest_rejected"] is not None))
    print("0 and T/2 groups differ:", [f for f, _, s in sym if s["spatial"] != s["spatial_at_half"]])
    for f, k, s in sym:
        if s["spatial"] not in ("C2", "C1"):
            print("  ", s["spatial"], f, f"{s['largest_accepted']:.1e} {s['smallest_rejected']:.4f}")
    write("data/file_symmetry.json", [{"file": f, "precision": k, **{q: s[q] for q in ("spatial", "spatial_at_half", "largest_accepted", "smallest_rejected")}} for f, k, s in sym])


if __name__ == "__main__":
    main()
