"""Checkpointed follow-up of a search_d2.exe scan: collect, polish, judge, dedup, spectrum, cross-check.

CLI:  python followup_d2.py collect | run [--workers 10] [--dir DIR]

collect  <dir>/raw/*.json + <dir>/scan.log -> <dir>/raw_candidates.json (below 1 s)
run      works from raw_candidates.json. Every candidate has its own file records/<name>.json, which is
         replaced after each finished step. After an interruption the same command goes on from there.
  1. polish_dd.exe: the hit as written, then other starts of the same orbit (ATTEMPTS)
  2. verify_hp.py (the judge)
  3. dedup under S4 x O(3) x {0, T/2} (audit_dedup.py): 55 certified orbits, A_T55_h34_return1, each other
  4. M_10 spectrum from both brake points (stability_hp.py) of every unique valid orbit
  5. full 24x24 cross-check with the 50-digit GBS integrator, if the spectrum has a warning,
     max_mod < 500 or stable_pairs >= 1
  6. T32.8968 captured or not, SHA-256 of all files that existed before the scan

No limit of polish_dd.exe or verify_hp.py is changed. Orbits that polish_dd.exe leaves between 1e-26 and
1e-22 go to near_misses.json and are NOT accepted. Everything is written below <dir>.
"""
import sys

sys.dont_write_bytecode = True  # verifier/__pycache__ stays as it is
import argparse
import hashlib
import json
import os
import re
import shutil
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import audit_dedup
import catalog
import stability as st
import stability_hp as shp
import verify_hp as hp
from rescue_hp import judge, polish

CERTIFIED = ROOT / "solutions" / "certified" / "certified.json"
STAGE1 = ROOT / "solutions" / "stability_hunt" / "stage1_hierarchical" / "orbits" / "A_T55_h34_return1.json"
PILOT = [ROOT / "solutions" / "d2_pilot" / d / "pipeline.json" for d in ("verified", "verified_relabel")]
SNAPSHOT_445 = ROOT / "solutions" / "stability_hunt" / "sha256_before.json"
BASELINE = HERE / "sha256_baseline.json"
KNOWN_D2 = "c2_m1_T32.89681623_d0.00254"

# polish_dd.exe puts r1 - r2 on the x axis with length 2 and r3 - r4 into the xy plane. For a D2 orbit the 24
# labelings give only 3 different computations, one per C2 axis (pairing); swaps inside or between the
# pairs are bit-identical. With the brake point at T/2 that makes 3 x 2 = 6 different attempts.
# Orbits with a close encounter end at a round-off floor of 1e-26 to 1e-25, so the last digits of the start
# decide whether the limit 1e-26 is reached. The exact rescaling r -> c r, T -> c^1.5 T is the same orbit with
# other last digits: 3 x 2 x 5 more attempts, only for near misses. The limit itself stays, and
# verify_hp.py judges the result independently.
LABELS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))
SCALES = (1.0, 1.1, 1.2, 1.3, 1.4, 1.5)
ATTEMPTS = [(brake, order, scale) for scale in SCALES for brake in ("0", "T/2") for order in LABELS]
NEAR_MISS = (1e-26, 1e-22)
CHECK_MOD, CHECK_PAIRS = 500.0, 1
AGREE = 1e-6          # relative difference of the pair moduli, dd Taylor against GBS differences
SIGNS = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])


# ---------------------------------------------------------------- files

def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write(path, data):
    """Atomic: an interruption leaves the old or the new file, never half of one."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(catalog.dumps(json.loads(json.dumps(data, default=float))) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def say(text):
    print(f"[{time.strftime('%H:%M:%S')}] {text}", flush=True)


def collect(base):
    files = sorted((base / "raw").glob("*.json"))
    log = base / "scan.log"
    raw = log.read_bytes() if log.exists() else b""
    text = raw.decode("utf-16" if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig", errors="replace")
    unique = re.search(r"^UNIQUE (\d+)", text, re.M)
    if not unique or int(unique.group(1)) != len(files) or len(re.findall(r"^ORBIT ", text, re.M)) != len(files):
        sys.exit(f"ERROR: scan.log does not report exactly the {len(files)} files in raw/: scan unfinished, or raw/ "
                 "holds files of an older run. Nothing written.")
    header = [line for line in text.splitlines() if line.startswith(("GRID", "SCAN", "REFINE", "UNIQUE"))]
    data = {"scan": header, "candidates": [{"name": f.stem, "orbit": read(f)} for f in files]}
    write(base / "raw_candidates.json", data)
    say(f"raw_candidates.json: {len(files)} unique 6D candidates")
    for line in header:
        print("   ", line)
    return read(base / "raw_candidates.json")  # as every later run sees it: 1.0 comes back as 1


# ---------------------------------------------------------------- steps 1 and 2

def start_of(orbit, brake, order, scale=1.0):
    """The same orbit started at brake point `brake`, bodies in the given order, lengths times `scale`."""
    x = np.array(orbit["positions"], float)
    if brake == "T/2":
        s = np.array(orbit["metadata"]["shape_half"], float)
        s /= np.linalg.norm(s)
        q = s * s
        U = (1.0 / np.sqrt(q.sum() - q)).sum()  # E = -1, the scale of search_d2.cpp
        x = SIGNS * (U * s)
    return {**orbit, "positions": (scale * x[list(order)]).tolist(), "T": orbit["T"] * scale ** 1.5}


def best_error(rec):
    return min((a["brake_err_dd"] for a in rec["attempts"] if a["brake_err_dd"] is not None), default=None)


def near_miss(rec):
    best = best_error(rec)
    return best is not None and NEAR_MISS[0] <= best <= NEAR_MISS[1]


def process(job):
    """Pool worker: polish and judge one candidate, resuming from its record."""
    base, name, orbit = Path(job[0]), job[1], job[2]
    path = base / "records" / f"{name}.json"
    digest = hashlib.sha256(json.dumps(orbit, sort_keys=True).encode()).hexdigest()
    rec = read(path) if path.exists() else {}
    if rec.get("raw_sha256") != digest:
        rec = {"name": name, "raw_sha256": digest, "raw": orbit["metadata"], "T_star_raw": orbit["T_star"],
               "attempts": []}
    final = base / "polished" / f"{name}.json"
    if "polish" not in rec:
        done = {(a["brake"], tuple(a["order"]), a["scale"]) for a in rec["attempts"]}
        for brake, order, scale in ATTEMPTS:
            if (brake, order, scale) in done:
                continue
            if scale != 1.0 and not near_miss(rec):
                break  # far from the limit or not integrable: other last digits cannot help
            tag = f"{'half' if brake == 'T/2' else 'zero'}_{''.join(map(str, order))}_{scale:.1f}"
            src, dst = base / "attempts" / tag / "in" / f"{name}.json", base / "attempts" / tag / f"{name}.json"
            t = time.perf_counter()
            if (brake, order, scale) == ATTEMPTS[0]:
                src = base / "raw" / f"{name}.json"  # byte for byte what search_d2.exe wrote
                dst.parent.mkdir(parents=True, exist_ok=True)
                if not src.exists():
                    write(src, orbit)
            else:
                write(src, start_of(orbit, brake, order, scale))
            error, brake_dd = polish(src, dst)
            rec["attempts"].append({"brake": brake, "order": list(order), "scale": scale, "brake_err_dd": brake_dd, "error": error,
                                    "wall_s": time.perf_counter() - t})
            if error is None:
                final.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(dst, final)
                rec["polish"] = "ok"
                write(path, rec)
                break
            write(path, rec)
        if "polish" not in rec:
            rec["best_brake_err_dd"] = best_error(rec)
            rec["polish"] = "near_miss" if near_miss(rec) else "failed"
            write(path, rec)
    if rec["polish"] == "ok" and "report" not in rec:
        t = time.perf_counter()
        result = judge(final)
        if "error" in result:
            rec["judge_error"] = result["error"]
        else:
            rec.pop("judge_error", None)
            rec.update({k: result[k] for k in ("report", "orbit", "ends")})
        rec["judge_wall_s"] = time.perf_counter() - t
        write(path, rec)
    return rec


def valid(rec):
    return bool(rec.get("report", {}).get("VALID_3D_BRAKE_HP"))


# ---------------------------------------------------------------- step 4

def spectra(job):
    base, name = Path(job[0]), job[1]
    t = time.perf_counter()
    orbit = str(base / "polished" / f"{name}.json")
    (base / "monodromy").mkdir(exist_ok=True)
    out = {"spectrum": shp.run((orbit, str(base / "monodromy" / f"{name}.json"), False)),
           "spectrum_half": shp.run((orbit, str(base / "monodromy" / f"{name}_half.json"), True))}
    return name, {**out, "spectrum_wall_s": time.perf_counter() - t}


def reasons(rec):
    """Why the orbit needs the independent cross-check."""
    a, b = rec["spectrum"], rec["spectrum_half"]
    out = []
    for label, s in (("t=0", a), ("T/2", b)):
        if "error" in s or s.get("spectrum_warning"):
            out.append(f"{label}: {s.get('error') or s['spectrum_warning']}")
    ok = [s for s in (a, b) if "error" not in s]
    if any(s["max_floquet_mod"] < CHECK_MOD for s in ok):
        out.append(f"max_mod < {CHECK_MOD:g}")
    if any(s["n_elliptic_pairs"] >= CHECK_PAIRS for s in ok):
        out.append(f"stable_pairs >= {CHECK_PAIRS}")
    if len(ok) == 2 and any(a[k] != b[k] for k in shp.COUNTS):
        out.append("types differ between t=0 and T/2")
    return out


# ---------------------------------------------------------------- step 5

def shifted_end(job):
    """End state after one period, component k of the start state shifted by sign * delta."""
    path, k, sign, delta = job
    m, x, T = hp.parse_hp(read(path))
    y = x + [mp.mpf(0)] * 12
    y[k] += sign * mp.mpf(delta)
    (a, b), = hp.integrate(m, y[:12], y[12:], [T], lambda *_: None)
    return [mp.nstr(c, 50) for c in a + b]


def cross_check(pool, path, spectrum):
    """Central differences of verify_hp.py's integrator: no dd Taylor code, no variational equations."""
    t = time.perf_counter()
    # Truncation grows like |M|^3 delta^2, integration noise falls like 1/delta.
    size = spectrum.get("M_norm") or 1e9
    delta = f"{min(1e-15, 5e-9 / size):.3e}"
    ends = list(pool.map(shifted_end, [(str(path), k, s, delta) for k in range(24) for s in (1, -1)]))
    ends = [[mp.mpf(c) for c in e] for e in ends]
    m, x, _ = hp.parse_hp(read(path))
    M = mp.matrix(24)
    for k in range(24):
        for i in range(24):
            M[i, k] = (ends[2 * k][i] - ends[2 * k + 1][i]) / (2 * mp.mpf(delta))
    M = shp.canonical(M, m)
    M10, J10, right, left = shp.reduce_10(M, m, x)
    eig = mp.eig(M10, left=False, right=False)
    pairs, pairing = shp.reciprocal_pairs(eig)
    types = st.symplectic_spectrum([complex(z) for z in eig])
    out = {"delta": float(delta), "pair_moduli": [float(abs(a)) for a, _ in pairs], "pairing_error": pairing,
           "rel_symp_err": shp.symplectic_error(M, shp.J24)[0], "rel_symp_err_M10": shp.symplectic_error(M10, J10)[0],
           "invariance_err": max(right, left), **{k: types[k] for k in shp.COUNTS},
           "elliptic_angles_deg": types["elliptic_angles_deg"], "spectrum_warning": types["spectrum_warning"]}
    if "error" not in spectrum:
        out["max_rel_diff"] = max(abs(a / b - 1) for a, b in zip(out["pair_moduli"], spectrum["pair_moduli"]))
        out["same_type"] = all(out[k] == spectrum[k] for k in shp.COUNTS)
    out["confirmed"] = bool(out.get("same_type") and out["max_rel_diff"] < AGREE)
    out["wall_s"] = time.perf_counter() - t
    return out


# ---------------------------------------------------------------- step 6

def hashes(paths):
    out = {}
    for rel in paths:
        p = ROOT / rel
        out[rel] = hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
    return out


def existing_files():
    files = (p for p in ROOT.rglob("*") if p.is_file() and HERE not in p.parents)
    return sorted(p.relative_to(ROOT).as_posix() for p in files)


def integrity():
    out = {}
    for label, path in (("445", SNAPSHOT_445), ("baseline", BASELINE)):
        before = read(path)
        if label == "baseline":
            out["575"] = {"files": before["n_before_d2"],
                          "changed": [k for k, v in hashes(before["before_d2"]).items() if v != before["files"][k]]}
            before = before["files"]
        now = hashes(before)
        out[label] = {"files": len(before), "changed": [k for k, v in before.items() if now[k] != v]}
    known = read(BASELINE)["files"]
    out["new_files_outside"] = [k for k in existing_files() if k not in known]
    return out


def canonical_shape(s):
    return np.sort(np.abs(np.array(s, float)) / np.linalg.norm(s))[::-1]


def known_d2_shapes():
    rec = next(r for r in read(CERTIFIED) if r["name"] == KNOWN_D2)
    shapes = []
    for x in rec["ends"]:
        x = np.array(x, float)
        a, b, c = (np.linalg.norm(x[0] - x[k]) ** 2 for k in (1, 2, 3))
        shapes.append(canonical_shape(np.sqrt([(b + c - a) / 2, (a + c - b) / 2, (a + b - c) / 2])))
    return rec["report"]["T_star"], shapes


def find_known_d2(candidates):
    """T32.8968 among the raw 6D candidates, before any other step."""
    T, shapes = known_d2_shapes()
    for c in candidates:
        meta, T_raw = c["orbit"]["metadata"], c["orbit"]["T_star"]
        mine = [canonical_shape(meta[k]) for k in ("shape", "shape_half")]
        gap = min(max(np.abs(mine[0] - shapes[i]).max(), np.abs(mine[1] - shapes[1 - i]).max()) for i in (0, 1))
        if abs(T_raw / T - 1) < 1e-8 and gap < 1e-7:
            return {"captured": True, "name": c["name"], "T_star": T_raw, "T_star_known": T, "T_inv": T_raw / 12,
                    "shape": mine[0].tolist(), "shape_half": mine[1].tolist(), "shape_gap": float(gap), "hits": meta["hits"],
                    "nearest_seed": meta["seed_distance"]}
    return {"captured": False, "T_star_known": T}


# ---------------------------------------------------------------- driver

def nearest(rec, others):
    return min(((audit_dedup.orbit_distance(rec, o)[0], o["name"]) for o in others), default=(None, None))


def describe(s):
    if "error" in s:
        return f"spectrum error: {s['error']}"
    return (f"stable_pairs {s['n_elliptic_pairs']}/5, max_mod {s['max_floquet_mod']:.6g}, pair moduli "
            + ", ".join(f"{x:.5g}" for x in s["pair_moduli"]))


def run(base, workers):
    t0 = time.perf_counter()
    data = read(base / "raw_candidates.json") if (base / "raw_candidates.json").exists() else collect(base)
    candidates = data["candidates"]
    captured = find_known_d2(candidates)
    say(f"{len(candidates)} candidates; T32.8968 among the raw candidates: {'YES' if captured['captured'] else 'NO'}")

    records = {}
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(process, (str(base), c["name"], c["orbit"])): c["name"] for c in candidates}
        extra = base / "known_stage1.json"
        stage1 = None if extra.exists() else pool.submit(judge, STAGE1)
        crashed = {}
        for f in as_completed(futures):
            name = futures[f]
            try:
                r = records[name] = f.result()
            except Exception as exc:  # one broken candidate must not stop the others; the next run retries it
                crashed[name] = repr(exc)
                say(f"{name}: CRASHED {exc!r}")
                continue
            polished = sum(a["wall_s"] for a in r["attempts"])
            status = (r["report"]["status"] if "report" in r else r.get("judge_error") or
                      f"polish {r['polish']}, best brake_err_dd {r.get('best_brake_err_dd')}")
            say(f"({len(records) + len(crashed)}/{len(candidates)}) {name}: {status} | attempts {len(r['attempts'])}, "
                f"polish {polished:.1f} s, judge {r.get('judge_wall_s', 0.0):.1f} s")
        if stage1:
            write(extra, {**{k: v for k, v in stage1.result().items() if k != "fp"}, "name": STAGE1.stem})

        write(base / "near_misses.json", [{**r, "accepted": False} for r in records.values()
                                          if r["polish"] == "near_miss"])

        # 3. dedup, in the order of T*
        known = [*read(CERTIFIED), read(extra)]
        pilot = [r for p in PILOT if p.exists() for r in read(p) if valid(r)]
        good = sorted((r for r in records.values() if valid(r)), key=lambda r: r["report"]["T_star"])
        unique = []
        for r in good:
            d_known, n_known = nearest(r, known)
            d_new, n_new = nearest(r, unique)
            twin = n_new if d_new is not None and d_new < audit_dedup.SAME_SHAPE else None
            d_pilot, n_pilot = nearest(r, pilot)
            r["dedup"] = {"nearest_known": n_known, "nearest_known_distance": d_known,
                          "same_as_known": n_known if d_known < audit_dedup.SAME_SHAPE else None,
                          "duplicate_of": twin, "nearest_new_distance": d_new,
                          "seen_in_pilot": n_pilot if d_pilot is not None and d_pilot < audit_dedup.SAME_SHAPE else None}
            write(base / "records" / f"{r['name']}.json", r)
            if twin is None:
                unique.append(r)
        say(f"valid {len(good)}, unique {len(unique)}, not in the catalogue "
            f"{sum(r['dedup']['same_as_known'] is None for r in unique)}")

        # 4. spectra
        todo = [r for r in unique if "spectrum" not in r]
        by_name = {r["name"]: r for r in unique}
        for f in as_completed([pool.submit(spectra, (str(base), r["name"])) for r in todo]):
            name, result = f.result()
            by_name[name].update(result)
            write(base / "records" / f"{name}.json", by_name[name])
            say(f"{name}: {describe(result['spectrum'])} | {result['spectrum_wall_s']:.1f} s")

        # 5. cross-checks, the most interesting orbits first
        flagged = [(r, why) for r in unique if (why := reasons(r))]
        flagged.sort(key=lambda p: (-p[0]["spectrum"].get("n_elliptic_pairs", 0),
                                    p[0]["spectrum"].get("max_floquet_mod", np.inf)))
        say(f"24x24 cross-checks: {len(flagged)}, about 1-3 min each")
        for i, (r, why) in enumerate(flagged, 1):
            if "cross_check" not in r:
                r["cross_check"] = cross_check(pool, base / "polished" / f"{r['name']}.json", r["spectrum"])
                r["cross_check"]["reasons"] = why
                write(base / "records" / f"{r['name']}.json", r)
            c = r["cross_check"]
            say(f"({i}/{len(flagged)}) {r['name']}: {'CONFIRMED' if c['confirmed'] else 'NOT CONFIRMED'}, "
                f"stable_pairs {c['n_elliptic_pairs']}/5, max_mod {max(c['pair_moduli']):.12g}, "
                f"rel. diff {c.get('max_rel_diff', float('nan')):.1e}, {c['wall_s']:.0f} s | {'; '.join(why)}")

    # 6. T32.8968 and the files
    captured["verified_as"] = next((r["name"] for r in good if r["dedup"]["same_as_known"] == KNOWN_D2), None)
    check = integrity()
    result = {"scan": data["scan"], "candidates": len(candidates), "crashed": crashed, "known_T32.8968": captured,
              "integrity": check, "unique": unique,
              "not_accepted": [r for r in records.values() if not valid(r)]}
    write(base / "results.json", result)
    (base / "SCAN_REPORT.md").write_text(report(result, records), encoding="utf-8", newline="\n")
    print()
    say(f"T32.8968 captured from scratch: {'YES' if captured['captured'] else 'NO'}"
        + (f" (T* {captured['T_star']:.12f}, T_inv {captured['T_inv']:.12f}, shape gap {captured['shape_gap']:.1e}, "
           f"after the judge: {captured['verified_as']})" if captured["captured"] else ""))
    for label in ("445", "575", "baseline"):
        c = check[label]
        say(f"SHA-256 {label}: {c['files'] - len(c['changed'])}/{c['files']} unchanged {c['changed'] or ''}")
    if check["new_files_outside"]:
        say(f"new files outside {HERE.name}: {check['new_files_outside']}")
    say(f"done in {time.perf_counter() - t0:.0f} s: {base / 'SCAN_REPORT.md'}")
    return 1 if crashed or any(check[k]["changed"] for k in ("445", "575", "baseline")) else 0


def report(result, records):
    unique, cap = result["unique"], result["known_T32.8968"]
    near = [r for r in result["not_accepted"] if r["polish"] == "near_miss"]
    lines = ["# D2 scan", "", *(f"- `{h}`" for h in result["scan"]),
             f"- candidates {result['candidates']}, `VALID_3D_BRAKE_HP` {sum(valid(r) for r in records.values())}, "
             f"unique {len(unique)}, near misses {len(near)}, crashed {len(result['crashed'])}",
             f"- T32.8968 captured from scratch: **{'yes' if cap['captured'] else 'no'}**",
             *(f"- SHA-256 {k}: {c['files'] - len(c['changed'])}/{c['files']} unchanged"
               for k, c in result["integrity"].items() if isinstance(c, dict)),
             "", "## Unique orbits (judge: verify_hp.py)", "",
             "| orbit | T* | T_inv | d_min_norm | stable_pairs | max_mod | pair moduli | in catalogue as | in pilot "
             "| cross-check | wall_s |", "|" + "---|" * 11]
    order = sorted(unique, key=lambda r: (-r["spectrum"].get("n_elliptic_pairs", 0),
                                          r["spectrum"].get("max_floquet_mod", np.inf)))
    for r in order:
        s, p, c = r["spectrum"], r["report"], r.get("cross_check")
        spec = ("| - | - | " + s["error"] if "error" in s else
                f"| {s['n_elliptic_pairs']}/5 | {s['max_floquet_mod']:.8g} | "
                + ", ".join(f"{x:.4g}" for x in s["pair_moduli"]))
        wall = sum(a["wall_s"] for a in r["attempts"]) + r["judge_wall_s"] + r["spectrum_wall_s"]
        verdict = "not needed" if not c else (f"{'confirmed' if c['confirmed'] else 'NOT CONFIRMED'} "
                                              f"({c.get('max_rel_diff', float('nan')):.1e}, {c['wall_s']:.0f} s)")
        lines.append(f"| {r['name']} | {p['T_star']:.10f} | {p['T_inv']:.10f} | {p['d_min_norm']:.6f} {spec} "
                     f"| {r['dedup']['same_as_known'] or 'NEW'} | {'yes' if r['dedup']['seen_in_pilot'] else 'no'} "
                     f"| {verdict} | {wall:.1f} |")
    lines += ["", "## Not accepted", "", "| candidate | T* | d_min (6D) | result | best brake_err_dd |", "|" + "---|" * 5]
    for r in result["not_accepted"]:
        why = r["polish"] if r["polish"] != "ok" else r.get("judge_error") or r["report"]["status"]
        best = best_error(r)
        lines.append(f"| {r['name']} | {r['T_star_raw']:.10f} | {r['raw']['d_min_norm']:.6f} | {why} "
                     f"| {'-' if best is None else f'{best:.2e}'} |")
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("command", choices=("collect", "run"))
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--dir", type=Path, default=HERE)
    args = ap.parse_args(argv)
    base = args.dir.resolve()
    if ROOT in base.parents and base != HERE and HERE not in base.parents:
        ap.error("inside the repository only solutions/d2_scan_1024 may be written")
    if args.command == "collect":
        collect(base)
        return 0
    return run(base, args.workers)


if __name__ == "__main__":
    sys.exit(main())
