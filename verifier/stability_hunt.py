"""Stability hunt, stage 1: equal-mass orbits driven to hierarchical masses, Floquet spectrum on the way.

CLI:  python verifier/stability_hunt.py snapshot | run | check
      run [--branches A_004_h12 ...] [--workers 10] [--max-ds 0.02] [--max-steps 400] [--stride 1] [--d-stop 1e-3]
          [--out DIR]

16 branches from 5 seeds. Regime A: masses (1, 1, mu, mu); regime B: (1, mu, mu, mu). "h12": the heavy
bodies come from the C2 pair (1, 2) of the seed, "h34": from (3, 4). c2_m1_004 and c2_m1_005 map one
pair onto the other after T/2, so for them both choices are the same orbit and only h12 is run.

1. continuation   continue_4body.exe --arclength through folds, staged targets LEGS. The branch is cut
                  afterwards at d_min_norm < --d-stop or where it is back at mu = 1.
2. scan           polish_dd.exe + monodromy_dd.exe on the branch points, 50-digit multipliers.
3. refinement     b = lambda + 1/lambda per pair: b > 2 hyperbolic, -2 < b < 2 elliptic, b < -2 inverse
                  hyperbolic. Neighbours whose classes differ by more than one move hide a window: bisect.
4. fine scan      around points with >= 2 elliptic pairs or max_mod < 50.
5. judge          verify_hp.py on the representatives. Scan points themselves are NOT judged orbits.

A finished stage is stored per branch in <out>/branches/<name>.json and is skipped by the next run.
Nothing outside solutions/stability_hunt is written; `check` compares SHA-256 with the snapshot.
"""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mpmath as mp
import numpy as np

import audit_dedup
import catalog
import stability_hp as shp
import verify as vf
from rescue_hp import judge, polish

ROOT = Path(__file__).resolve().parents[1]
CONTINUE = ROOT / "build" / "continue_4body.exe"
CERTIFIED = ROOT / "solutions" / "certified"
HUNT = ROOT / "solutions" / "stability_hunt"
OUT = HUNT / "stage1_hierarchical"
SNAPSHOT = HUNT / "sha256_before.json"

SEEDS = {"004": "c2_m1_004", "005": "c2_m1_005", "T55": "c2_m1_T55.38606029_d0.01143",
         "T43a": "c2_m1_T43.39557288_d0.04419", "T43b": "c2_m1_T43.39610660_d0.04693"}
PAIR_SWAPPING = ("004", "005")
BRANCHES = [f"{regime}_{seed}_{heavy}" for regime in "AB" for seed in SEEDS for heavy in ("h12", "h34")
            if heavy == "h12" or seed not in PAIR_SWAPPING]

LEGS = (0.3, 0.1, 0.05, 0.01)  # the step is limited in s, so short legs keep it small relative to mu
D_STOP = 1e-3
FLAG_ELLIPTIC, FLAG_MOD = 2, 50.0
MAX_DEPTH = 12        # bisections of one interval
STRICT_CIRCLE = 1e-10  # | |lambda| - 1 | of a pair that is called elliptic
FINE = 4              # extra points per interval next to a flagged point
PARAMS = ("ax", "ay", "wx", "wy", "wz", "T_half")
# Allowed single moves of (hyperbolic, elliptic, inverse hyperbolic, quartet).
MOVES = {(-1, 1, 0, 0), (0, 1, -1, 0), (0, -2, 0, 1), (-2, 0, 0, 1), (0, 0, -2, 1)}
MOVES |= {tuple(-c for c in move) for move in MOVES}


# ---------------------------------------------------------------- orbits from branch points

def masses(regime, mu):
    return [1.0, 1.0, mu, mu] if regime == "A" else [1.0, mu, mu, mu]


def orbit_of(name, m, p):
    """Orbit JSON from the shape coordinates of continue_4body.cpp (initial_state)."""
    ax, ay, wx, wy, wz, T_half = map(float, p)
    M12, M34 = m[0] + m[1], m[2] + m[3]
    w = np.array([wx, wy, wz])
    R12, R34 = M34 / (M12 + M34) * w, -M12 / (M12 + M34) * w
    e12, e34 = np.array([2.0, 0.0, 0.0]), np.array([2.0 * ax, 2.0 * ay, 0.0])
    r = [R12 + m[1] / M12 * e12, R12 - m[0] / M12 * e12, R34 + m[3] / M34 * e34, R34 - m[2] / M34 * e34]
    return {"name": name, "G": 1.0, "masses": list(m), "T": 2.0 * T_half,
            "positions": [x.tolist() for x in r], "velocities": [[0.0] * 3 for _ in range(4)]}


def params_of(orbit):
    """Inverse of orbit_of for an orbit in the canonical frame (r1 - r2 = (2, 0, 0))."""
    m, r = np.array(orbit["masses"]), np.array(orbit["positions"])
    w = (m[0] * r[0] + m[1] * r[1]) / (m[0] + m[1]) - (m[2] * r[2] + m[3] * r[3]) / (m[2] + m[3])
    return [*(0.5 * (r[2] - r[3])[:2]).tolist(), *w.tolist(), 0.5 * orbit["T"]]


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(catalog.dumps(data) + "\n", encoding="utf-8")
    tmp.replace(path)  # an interrupted run must not leave half a file


# ---------------------------------------------------------------- 1. continuation

def run_leg(source, order, target, stem, max_ds, max_steps):
    """Returns (rows of the branch CSV, reason the tool stopped, wall seconds)."""
    out, table = stem.with_suffix(".json"), stem.with_suffix(".csv")
    for old in stem.parent.glob(stem.name + "*"):
        old.unlink()
    run = subprocess.run([str(CONTINUE), "--input", str(source), "--target-masses", ",".join(f"{x:.17g}" for x in target),
                          "--seed-order", order, "--out", str(out), "--branch-csv", str(table), "--arclength",
                          "--ds", str(max_ds), "--max-ds", str(max_ds), "--max-steps", str(max_steps)],
                         capture_output=True, text=True)
    reason, wall = re.search(r"^END (\S+)", run.stdout, re.M), re.search(r"wall=(\S+)", run.stdout)
    if not reason or not table.exists():
        return [], f"error: {(run.stderr or run.stdout).strip()}", 0.0
    with table.open(encoding="utf-8") as f:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
    return rows, reason.group(1), float(wall.group(1)) if wall else 0.0


def cut(rows, start, d_stop):
    """(number of rows kept, stop reason or None). `start`: rows before it were accepted earlier."""
    for i in range(start, len(rows)):
        if rows[i]["d_min_norm"] < d_stop:
            return i + 1, "close encounter"
        if i > 0 and rows[i]["mu"] > 1.0:
            return i, "back at mu = 1"
    return len(rows), None


def continue_branch(job):
    """Pool worker: the whole branch, leg after leg."""
    name, out, max_ds, max_steps, d_stop = job
    regime, seed, heavy = name.split("_")
    folder = Path(out) / "continuation" / name
    folder.mkdir(parents=True, exist_ok=True)
    source, order = CERTIFIED / "orbits" / f"{SEEDS[seed]}.json", "1,2,3,4" if heavy == "h12" else "3,4,1,2"
    rows, legs, stop, targets, returned = [], [], None, list(LEGS), False
    while stop is None:
        target = targets.pop(0)
        stem = folder / f"leg{len(legs) + 1}"
        new, reason, wall = run_leg(source, order, masses(regime, target), stem, max_ds, max_steps)
        legs.append({"target_mu": target, "end": reason, "steps": len(new), "wall_s": wall})
        start = len(rows)
        for row in new[1 if rows else 0:]:  # the first row repeats the end of the previous leg
            rows.append({"mu": row["m4"] / row["m1"], "p": [row[k] for k in PARAMS],
                         "d_min_norm": row["d_min_norm"], "brake_err": row["brake_err"]})
        kept, stop = cut(rows, start, d_stop)
        rows = rows[:kept]
        if stop is not None:
            break
        if reason == "target" and target == 1.0:
            stop = "back at mu = 1"
        elif reason == "target" and targets:
            source, order = stem.with_suffix(".json"), "1,2,3,4"
        elif reason == "target":
            stop = "target"
        elif reason == "s-range" and not returned:  # past a fold, mu grows: go on towards equal masses
            source, order, targets, returned = stem.with_name(stem.name + "_partial.json"), "1,2,3,4", [1.0], True
            if not source.exists():
                stop = "s-range, last point not polished"
        else:
            stop = reason
    return {"name": name, "seed": SEEDS[seed], "stop": stop, "legs": legs, "rows": rows,
            "equal_mass_returns": sorted(str(p) for p in folder.glob("leg1_s0_*.json"))}


# ---------------------------------------------------------------- 2. spectrum of one point

def pair_classes(multipliers, tolerance):
    """(b values, (hyperbolic, elliptic, inverse hyperbolic, quartets), largest | |lambda| - 1 | of the elliptic)."""
    z = [mp.mpc(*x) for x in multipliers]
    b = [z[k] + 1 / z[k] for k in range(0, 10, 2)]
    n, circle = [0, 0, 0, 0], mp.mpf(0)
    for k, x in enumerate(b):
        if abs(x.imag) > tolerance * max(1, abs(x)):
            n[3] += 1
        elif abs(x.real) < 2:
            n[1] += 1
            circle = max(circle, abs(abs(z[2 * k]) - 1))
        else:
            n[0 if x.real > 0 else 2] += 1
    n[3] //= 2  # both pairs of a quartet have a complex b
    return [[float(x.real), float(x.imag)] for x in b], tuple(n), float(circle)


def analyze_point(job):
    """Pool worker: (regime, mu, p) -> spectrum record."""
    regime, mu, p = job
    m = masses(regime, mu)
    record = {"mu": mu, "p": list(p)}
    with tempfile.TemporaryDirectory() as tmp:
        raw, polished = Path(tmp) / "raw.json", Path(tmp) / "polished.json"
        raw.write_text(catalog.dumps(orbit_of("point", m, p)), encoding="utf-8")
        error, _ = polish(raw, polished)
        record["polished"] = error is None
        try:
            report = shp.analyze_monodromy(shp.compute_monodromy(raw if error else polished, Path(tmp) / "M.json"))
        except (OSError, ValueError, ZeroDivisionError) as exc:
            return {**record, "error": f"{exc}; polish: {error}"}
        orbit = json.loads((raw if error else polished).read_text(encoding="utf-8"))
    b, classes, circle = pair_classes(report["multipliers"], 1e-6 if error else 1e-9)
    y = np.r_[np.ravel(orbit["positions"]), np.zeros(12)]
    T_inv = vf.invariant_period(np.array(orbit["masses"]), float(vf.energy(np.array(orbit["masses"]), y)), orbit["T"])
    if error is None:
        record["d_min_norm"] = orbit["metadata"]["d_min_norm"]
    return {**record, "classes": list(classes), "elliptic": classes[1], "b": b, "circle_err": circle,
            "strict": bool(circle < STRICT_CIRCLE), "max_mod": report["max_floquet_mod"],
            "pair_moduli": report["pair_moduli"], "angles_deg": report["elliptic_angles_deg"], "T_inv": T_inv,
            "growth_inv": math.log(max(report["max_floquet_mod"], 1.0)) / T_inv, "warning": report["spectrum_warning"]}


# ---------------------------------------------------------------- 3. / 4. refinement

def resolved(a, b):
    difference = tuple(y - x for x, y in zip(a["classes"], b["classes"]))
    return not any(difference) or difference in MOVES


def between(regime, a, b, w):
    """The branch point at mu = (1 - w) mu_a + w mu_b, or None if the corrector leaves the segment a -> b."""
    mu = (1.0 - w) * a["mu"] + w * b["mu"]
    pa, pb = np.array(a["p"]), np.array(b["p"])
    guess, m = (1.0 - w) * pa + w * pb, masses(regime, mu)
    with tempfile.TemporaryDirectory() as tmp:
        source, out = Path(tmp) / "guess.json", Path(tmp) / "point.json"
        source.write_text(catalog.dumps(orbit_of("guess", m, guess)), encoding="utf-8")
        run = subprocess.run([str(CONTINUE), "--input", str(source), "--out", str(out), "--target-masses",
                              ",".join(f"{x:.17g}" for x in m), "--ds", "1", "--max-ds", "1"],
                             capture_output=True, text=True)
        if run.returncode != 0:
            return None
        p = np.array(params_of(json.loads(out.read_text(encoding="utf-8"))))
    if np.linalg.norm(p - guess) > 0.5 * np.linalg.norm(pb - pa) + 1e-9:
        return None
    record = analyze_point((regime, mu, p.tolist()))
    return None if "error" in record else record


def refine_interval(job):
    """Pool worker: extra points between two neighbours until every class change is a single move."""
    regime, a, b = job
    failed = 0

    def split(a, b, depth):
        nonlocal failed
        if resolved(a, b):
            return []
        middle = between(regime, a, b, 0.5) if depth < MAX_DEPTH else None
        if middle is None:
            failed += 1
            return []
        return split(a, middle, depth + 1) + [middle] + split(middle, b, depth + 1)

    return split(a, b, 0), failed


def fine_interval(job):
    regime, a, b = job
    return [x for x in (between(regime, a, b, k / (FINE + 1)) for k in range(1, FINE + 1)) if x], 0


def flagged(point):
    return point["elliptic"] >= FLAG_ELLIPTIC or point["max_mod"] < FLAG_MOD


def insert(points, pool, worker, wanted):
    """Runs `worker` on every wanted interval (i, i + 1); returns (new point list, unresolved intervals)."""
    todo = [i for i in range(len(points) - 1) if points[i]["mu"] != points[i + 1]["mu"] and wanted(points[i], points[i + 1])]
    regime = points[0]["regime"]
    results = dict(zip(todo, pool.map(worker, [(regime, points[i], points[i + 1]) for i in todo])))
    merged, failed = [], 0
    for i, point in enumerate(points):
        merged.append(point)
        extra, bad = results.get(i, ([], 0))
        merged += [{**x, "regime": regime, "scan": False} for x in extra]
        failed += bad
    return merged, failed


# ---------------------------------------------------------------- summary of a branch

def turning_points(mu):
    """Indices where mu(arc length) turns: the folds."""
    d = np.sign(np.diff(mu))
    return [i + 1 for i in range(len(d) - 1) if d[i] * d[i + 1] < 0]


def branch_events(points):
    """+1 crossings (parity of the number of pairs with b > 2) at folds and away from folds."""
    folds = turning_points([x["mu"] for x in points])
    crossings = [i for i in range(len(points) - 1) if (points[i]["classes"][0] - points[i + 1]["classes"][0]) % 2]
    at_fold = [f for f in folds if any(i in (f - 1, f) for i in crossings)]
    other = [i for i in crossings if not any(i in (f - 1, f) for f in folds)]
    return {"folds": [{"mu": points[f]["mu"], "crossing_seen": f in at_fold} for f in folds],
            "crossings_without_fold": [[points[i]["mu"], points[i + 1]["mu"]] for i in other]}


def describe(point):
    if point is None:
        return "-"
    return f"{point['elliptic']}/5, max_mod {point['max_mod']:.6g} at mu = {point['mu']:.6g}"


def best_points(points):
    """Representatives of one branch: lowest mu, most elliptic pairs, smallest max_mod."""
    good = [x for x in points if x["polished"]]
    if not good:
        return {}
    return {"lowest_mu": min(good, key=lambda x: x["mu"]),
            "most_elliptic": min(good, key=lambda x: (-x["elliptic"], x["max_mod"])),
            "smallest_max_mod": min(good, key=lambda x: x["max_mod"])}


# ---------------------------------------------------------------- 5. judge

def certify(job):
    """Pool worker: polish, verify_hp.py and, for flagged orbits, the spectrum from T/2."""
    name, orbit, out, half = job
    path = Path(out) / "orbits" / f"{name}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp) / f"{name}.json"
        source.write_text(catalog.dumps(orbit), encoding="utf-8")
        error, brake = polish(source, path)
        if error:
            return {"name": name, "valid": False, "error": error}
        result = judge(str(path))
        if "error" in result:
            return {"name": name, "valid": False, "error": result["error"]}
        record = {"name": name, "valid": bool(result["report"]["VALID_3D_BRAKE_HP"]), "brake_err_dd": brake,
                  "report": result["report"], "orbit": result["orbit"], "ends": result["ends"]}
        if half:
            try:
                other = shp.analyze_monodromy(shp.compute_monodromy(path, Path(tmp) / "M.json", True))
                _, classes, circle = pair_classes(other["multipliers"], 1e-9)
                record["half"] = {"start": other["start"], "classes": list(classes), "circle_err": circle,
                                  "max_mod": other["max_floquet_mod"], "warning": other["spectrum_warning"]}
            except (OSError, ValueError, ZeroDivisionError) as exc:
                record["half"] = {"error": str(exc)}
    return record


def match_equal_mass(record):
    """Name of the catalogued orbit with the same brake shape, or None (read-only)."""
    known = json.loads((CERTIFIED / "certified.json").read_text(encoding="utf-8"))
    distance, name = min((audit_dedup.orbit_distance(record, k)[0], k["name"]) for k in known)
    return name if distance < audit_dedup.SAME_SHAPE else None


# ---------------------------------------------------------------- snapshot

def file_hashes():
    skip = {Path(__file__).resolve()}
    files = (p for p in ROOT.rglob("*") if p.is_file() and "__pycache__" not in p.parts
             and HUNT not in p.parents and p.resolve() not in skip)
    return {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}


def compare_snapshot():
    """(number of files in the snapshot, changed or missing, new)."""
    before, now = json.loads(SNAPSHOT.read_text(encoding="utf-8")), file_hashes()
    return len(before), [k for k, v in before.items() if now.get(k) != v], [k for k in now if k not in before]


# ---------------------------------------------------------------- driver

def run(args):
    out, t0 = args.out.resolve(), time.perf_counter()
    if out != HUNT and HUNT not in out.parents and ROOT in out.parents:
        raise ValueError(f"output inside the project must stay in {HUNT}")
    if not SNAPSHOT.exists():
        raise ValueError("no snapshot: run `stability_hunt.py snapshot` first")

    def say(text):
        print(f"[{time.perf_counter() - t0:8.1f} s] {text}", flush=True)

    def path_of(name):
        return out / "branches" / f"{name}.json"

    settings = {"max_ds": args.max_ds, "max_steps": args.max_steps, "stride": args.stride, "d_stop": args.d_stop}
    data = {n: json.loads(path_of(n).read_text(encoding="utf-8")) for n in args.branches if path_of(n).exists()}
    for name, d in data.items():
        if d["settings"] != settings:
            raise ValueError(f"{name} was computed with other settings {d['settings']}: use another --out")

    with ProcessPoolExecutor(args.workers) as pool:
        todo = [n for n in args.branches if n not in data]
        say(f"continuation of {len(todo)} branches, {len(data)} already stored")
        for d in pool.map(continue_branch, [(n, str(out), args.max_ds, args.max_steps, args.d_stop) for n in todo]):
            d.update(settings=settings, stage="continued")
            data[d["name"]] = d
            write(path_of(d["name"]), d)
            say(f"{d['name']}: {len(d['rows'])} points, lowest mu {min((r['mu'] for r in d['rows']), default=1.0):.5f}, "
                f"stop: {d['stop']}, wall {sum(leg['wall_s'] for leg in d['legs']):.1f} s")

        for name in args.branches:
            d, regime = data[name], name[0]
            if d["stage"] == "continued" and d["rows"]:
                rows, turns = d["rows"], set(turning_points([r["mu"] for r in d["rows"]]))
                chosen = [i for i in range(len(rows)) if i % args.stride == 0 or i == len(rows) - 1 or i in turns]
                results = list(pool.map(analyze_point, [(regime, rows[i]["mu"], rows[i]["p"]) for i in chosen]))
                d["errors"] = [r for r in results if "error" in r]
                d["points"] = [{**r, "regime": regime, "scan": True} for r in results if "error" not in r]
                d["stage"] = "scanned"
                write(path_of(name), d)
                say(f"{name}: scanned {len(d['points'])} points, {len(d['errors'])} errors")
            if d["stage"] == "scanned":
                points, unresolved = d["points"], 0
                if points:
                    points, unresolved = insert(points, pool, refine_interval, lambda a, b: not resolved(a, b))
                    if any(map(flagged, points)):
                        points, _ = insert(points, pool, fine_interval, lambda a, b: flagged(a) or flagged(b))
                        points, unresolved = insert(points, pool, refine_interval, lambda a, b: not resolved(a, b))
                d.update(points=points, unresolved=unresolved, stage="refined")
                write(path_of(name), d)
                say(f"{name}: {len(points)} points after refinement, unresolved {unresolved}; "
                    f"best {describe(best_points(points).get('most_elliptic'))}")

        jobs, owner = [], []
        for name in args.branches:
            d = data[name]
            if d["stage"] != "refined":
                continue
            seen = set()
            for kind, point in best_points(d["points"]).items():
                label = f"{name}_mu{point['mu']:.8g}"
                if label not in seen:
                    seen.add(label)
                    orbit = orbit_of(label, masses(name[0], point["mu"]), point["p"])
                    jobs.append((label, orbit, str(out), flagged(point)))
                    owner.append((name, kind))
            for k, source in enumerate(d["equal_mass_returns"], 1):
                if d["stop"] == "back at mu = 1" and Path(source).exists():
                    jobs.append((f"{name}_return{k}", json.loads(Path(source).read_text(encoding="utf-8")), str(out), False))
                    owner.append((name, "return"))
        for (name, kind), record in zip(owner, pool.map(certify, jobs)):
            record["kind"] = kind
            if kind == "return" and record["valid"]:
                record["same_as"] = match_equal_mass(record)
            data[name].setdefault("judged", []).append(record)
            say(f"{record['name']}: {'VALID_3D_BRAKE_HP' if record['valid'] else 'NOT VALID ' + record.get('error', '')}")
        for name in args.branches:
            if data[name]["stage"] == "refined":
                data[name]["stage"] = "done"
                write(path_of(name), data[name])

    text = summary([data[n] for n in args.branches])
    (out / "SUMMARY.md").write_text(text, encoding="utf-8")
    total, changed, new = compare_snapshot()
    print(text)
    say(f"SHA-256: {total} files in the snapshot, changed or missing {len(changed)}, new {len(new)} {changed + new}")
    return 1 if changed else 0


def summary(branches):
    lines = ["# Stability hunt, stage 1: raw summary", "",
             "Scan points are not judged orbits; only the rows of the last table went through `verify_hp.py`.", "",
             "| branch | points | lowest mu | ratio | stop | folds (mu) | +1 without fold | asymmetry | most elliptic "
             "| smallest max_mod | not polished | warnings | errors | unresolved |", "|" + "---|" * 14]
    judged = ["", "| orbit | kind | verdict | d_min_norm | closure | same as | from T/2 |", "|" + "---|" * 7]
    for d in branches:
        points = d.get("points", [])
        if not points:
            lines.append(f"| {d['name']} | 0 | | | {d['stop']} |" + " |" * 9)
            continue
        events, best = branch_events(points), best_points(points)
        low = min(r["mu"] for r in d["rows"])
        # Regime A keeps C2: com(1, 2) - com(3, 4) stays on the axis.
        asymmetry = f"{max(max(abs(r['p'][2]), abs(r['p'][3])) for r in d['rows']):.1e}" if d["name"][0] == "A" else "-"
        lines.append(
            f"| {d['name']} | {len(points)} | {low:.6g} | {1 / low:.3g}:1 | {d['stop']} "
            f"| {', '.join('%.5g%s' % (f['mu'], '' if f['crossing_seen'] else ' (no crossing seen)') for f in events['folds'])} "
            f"| {len(events['crossings_without_fold'])} | {asymmetry} | {describe(best.get('most_elliptic'))} "
            f"| {describe(best.get('smallest_max_mod'))} | {sum(not x['polished'] for x in points)} "
            f"| {sum(bool(x['warning']) for x in points)} | {len(d['errors'])} | {d['unresolved']} |")
        for r in d.get("judged", []):
            report, half = r.get("report", {}), r.get("half", {})
            closure = max(report.get("closure_pos_err_hp", math.nan), report.get("closure_vel_err_hp", math.nan))
            judged.append(f"| {r['name']} | {r['kind']} | {'VALID_3D_BRAKE_HP' if r['valid'] else 'NOT VALID'} "
                          f"| {report.get('d_min_norm', math.nan):.6f} | {closure:.1e} | {r.get('same_as') or ''} "
                          f"| {half.get('classes', half.get('error', ''))} |")
    return "\n".join(lines + judged) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("command", choices=("snapshot", "run", "check"))
    ap.add_argument("--branches", nargs="+", default=BRANCHES, choices=BRANCHES, metavar="NAME", help=", ".join(BRANCHES))
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--max-ds", type=float, default=0.02)
    ap.add_argument("--max-steps", type=int, default=400, help="per leg")
    ap.add_argument("--stride", type=int, default=1, help="analyse every n-th branch point (folds and ends always)")
    ap.add_argument("--d-stop", type=float, default=D_STOP, help="cut a branch at this d_min_norm (the tools stop at 1e-4)")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args(argv)
    try:
        if args.command == "run":
            return run(args)
        if args.command == "snapshot":
            if SNAPSHOT.exists():
                raise ValueError(f"{SNAPSHOT} exists and is not overwritten")
            hashes = file_hashes()
            write(SNAPSHOT, hashes)
            print(f"{len(hashes)} files -> {SNAPSHOT}")
            return 0
        total, changed, new = compare_snapshot()
        print(f"{total} files, changed or missing {len(changed)}, new {len(new)}", *changed, *new, sep="\n")
        return 1 if changed else 0
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
