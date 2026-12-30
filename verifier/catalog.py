"""Batch verification, deduplication, stability analysis and catalogue of brake orbits.

CLI:  python verifier/catalog.py <input_dir> --out <catalog_dir> [--workers 8] [--html-top 10]

Only orbits that verify.py reports as VALID_3D_BRAKE enter the catalogue.
"""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import stability
import verify as vf

T_STAR_TOL, D_MIN_TOL, FP_TOL = 1e-4, 1e-3, 1e-3


# ---------------------------------------------------------------- fingerprints

def brake_fingerprint(m, y, R):
    """Pair distances / R_char, grouped by mass pair and sorted within each group.

    Invariant under O(3), translation, scaling and permutation of equal masses.
    """
    d = vf.pair_distances(y) / R
    labels = [tuple(sorted((float(m[i]), float(m[j])))) for i, j in zip(vf.I, vf.J)]
    return [float(x) for _, x in sorted(zip(labels, d))]


def closure_error(report):
    return max(report["pos_closure_norm"], report["vel_closure_norm"])


def deduplicate(items):
    """Keep the best-closing representative of each orbit; the others are recorded in it."""
    kept, arrays = [], {}
    for item in sorted(items, key=lambda it: (closure_error(it["report"]), it["source"])):
        rep, key = item["report"], tuple(sorted(item["masses"]))
        fp = np.array(item["endpoints_fp"])
        group = arrays.setdefault(key, {"items": [], "T": [], "d": [], "fp": []})
        if group["items"]:
            T, d, fps = (np.array(group[k]) for k in ("T", "d", "fp"))
            # The endpoints are sorted, but near-ties can flip under rounding: try both orders.
            gap = np.minimum(np.abs(fps - fp).max(axis=(1, 2)),
                             np.abs(fps - fp[::-1]).max(axis=(1, 2)))
            same = ((np.abs(T - rep["T_star"]) / np.maximum(T, rep["T_star"]) < T_STAR_TOL)
                    & (np.abs(d - rep["d_min_norm"]) < D_MIN_TOL) & (gap < FP_TOL))
            if same.any():
                group["items"][int(np.argmax(same))]["duplicates"].append(item["source"])
                continue
        item = dict(item, duplicates=[])
        kept.append(item)
        for k, v in (("items", item), ("T", rep["T_star"]), ("d", rep["d_min_norm"]), ("fp", fp)):
            group[k].append(v)
    return kept


# ---------------------------------------------------------------- pool workers

def verify_file(path):
    """Returns a dict with 'report' and fingerprints, or with 'error'."""
    result = {"source": str(path)}
    try:
        orbit = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        m, y0, T = vf.parse_orbit(orbit)
        report, sol = vf.verify_orbit(orbit)
    except (OSError, ValueError, AttributeError) as exc:
        return dict(result, error=str(exc))
    result["report"] = report
    if report["VALID_3D_BRAKE"]:
        R = report["R_char"]
        result.update(orbit=orbit, masses=m.tolist(), endpoints_fp=sorted(
            [brake_fingerprint(m, y0, R), brake_fingerprint(m, sol.sol(T / 2), R)]))
    return result


def analyze(orbit):
    return stability.analyze_orbit(orbit)


def render_html(job):
    orbit, name, path = job
    report, sol = vf.verify_orbit(orbit)
    vf.generate_html(path, orbit["masses"], sol, name, report["VALID_PERIODIC"])


# ---------------------------------------------------------------- output

def dumps(x, indent=0):
    """JSON with every float written as %.17g (project precision rule)."""
    pad = "  " * (indent + 1)
    if isinstance(x, dict) and x:
        body = ",\n".join(f"{pad}{json.dumps(str(k))}: {dumps(v, indent + 1)}" for k, v in x.items())
        return "{\n" + body + "\n" + "  " * indent + "}"
    if isinstance(x, (list, tuple)):
        if any(isinstance(v, dict) for v in x):
            return "[\n" + ",\n".join(pad + dumps(v, indent + 1) for v in x) + "\n" + "  " * indent + "]"
        return "[" + ", ".join(dumps(v, indent + 1) for v in x) + "]"
    if isinstance(x, float):
        if not np.isfinite(x):
            raise ValueError("non-finite float in catalogue output")
        return f"{x:.17g}"
    return json.dumps(x)


def canonical_orbit(item, name):
    orbit, rep = item["orbit"], item["report"]
    m, y0, T = vf.parse_orbit(orbit)
    return {"name": name, "G": 1.0, "masses": m.tolist(), "T": T,
            "positions": vf.pos(y0).tolist(), "velocities": vf.vel(y0).tolist(),
            "T_star": rep["T_star"], "energy": rep["energy"],
            "metadata": {"source_file": Path(item["source"]).name,
                         "source_metadata": orbit.get("metadata")}}


def remove_previous(out):
    """Delete the files listed by an earlier catalogue in this directory, nothing else."""
    try:
        entries = json.loads((out / "catalog.json").read_text(encoding="utf-8"))["orbits"]
    except (OSError, ValueError, KeyError, TypeError):
        return
    for e in entries:
        (out / "orbits" / f"{Path(e['id']).name}.json").unlink(missing_ok=True)
        (out / "html" / f"{Path(e['id']).name}.html").unlink(missing_ok=True)


def stable_pairs(stab):
    """'2/5'; a trailing '(!)' means that stability.py attached a spectrum_warning."""
    return f"{stab['n_elliptic_pairs']}/5" + (" (!)" if stab["spectrum_warning"] else "")


def format_moduli(stab):
    return ", ".join(f"{x:.4g}" for x in stab["pair_moduli"])


def markdown(entries, counts):
    lines = ["# Spatial 4-body brake orbit catalogue", "",
             f"{counts['files']} files, {counts['valid']} valid, {counts['unique']} unique. "
             "All entries are `VALID_3D_BRAKE` according to `verifier/verify.py`.", "",
             "| ID | m | T* | T_inv | d_min_norm | closure_err | max_\\|lambda\\| | stable_pairs "
             "| pair_moduli | lyapunov_dimless | stability_class |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for e in entries:
        v, s = e["verification"], e["stability"]
        lines.append(f"| {e['id']} | {e['m']:g} | {v['T_star']:.8f} | {v['T_inv']:.8f} "
                     f"| {v['d_min_norm']:.5f} "
                     f"| {closure_error(v):.2e} | {s['max_floquet_mod']:.6g} "
                     f"| {stable_pairs(s)} | {format_moduli(s)} "
                     f"| {s['lyapunov_dimless']:.6f} | {s['stability_class']} |")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- driver

def find_inputs(input_dir, out):
    own = (out / "orbits").resolve()
    index = (out / "catalog.json").resolve()
    return sorted(p for p in Path(input_dir).rglob("*.json")
                  if own not in p.resolve().parents and p.resolve() != index)


def build_catalog(input_dir, out, workers=8, html_top=10):
    """Returns the catalogue dict that is also written to <out>/catalog.json."""
    out = Path(out)
    files = find_inputs(input_dir, out)
    # One BLAS thread per worker; children read this when they import NumPy.
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(var, "1")

    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = []
        for k, res in enumerate(pool.map(verify_file, map(str, files), chunksize=4), 1):
            results.append(res)
            if k % 100 == 0:
                print(f"verified {k}/{len(files)}", flush=True)
        valid = [r for r in results if "orbit" in r]
        unique = sorted(deduplicate(valid), key=lambda it: it["report"]["T_star"])
        floquet = list(pool.map(analyze, [it["orbit"] for it in unique]))

        for sub in ("orbits", "html"):
            (out / sub).mkdir(parents=True, exist_ok=True)
        remove_previous(out)

        entries, numbering, html_jobs = [], {}, []
        for item, stab in zip(unique, floquet):
            label = f"{item['masses'][2]:g}"
            numbering[label] = numbering.get(label, 0) + 1
            name = f"c2_m{label}_{numbering[label]:03d}"
            stab.pop("name")
            entry = {"id": name, "m": item["masses"][2], "masses": item["masses"],
                     "orbit_file": f"orbits/{name}.json", "html_file": None,
                     "source": item["source"], "duplicates": item["duplicates"],
                     "endpoints_fp": item["endpoints_fp"],
                     "verification": {k: v for k, v in item["report"].items() if k != "name"},
                     "stability": stab}
            if len(html_jobs) < html_top:  # shortest T_star first
                entry["html_file"] = f"html/{name}.html"
                html_jobs.append((item["orbit"], name, str(out / "html" / f"{name}.html")))
            (out / "orbits" / f"{name}.json").write_text(
                dumps(canonical_orbit(item, name)) + "\n", encoding="utf-8")
            entries.append(entry)
        list(pool.map(render_html, html_jobs))

    catalog = {
        "counts": {"files": len(files), "unreadable": sum("error" in r for r in results),
                   "valid": len(valid), "unique": len(unique)},
        "dedup_tolerances": {"T_star_rel": T_STAR_TOL, "d_min_norm": D_MIN_TOL,
                             "endpoint_fingerprint": FP_TOL},
        "orbits": entries,
    }
    (out / "catalog.json").write_text(dumps(catalog) + "\n", encoding="utf-8")
    (out / "CATALOG.md").write_text(markdown(entries, catalog["counts"]), encoding="utf-8")
    return catalog


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("input_dir", help="directory searched recursively for orbit JSON files")
    ap.add_argument("--out", required=True, metavar="DIR", help="catalogue directory")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--html-top", type=int, default=10, metavar="N",
                    help="render the N orbits with the shortest T_star")
    args = ap.parse_args(argv)
    if not Path(args.input_dir).is_dir():
        print(f"ERROR: not a directory: {args.input_dir}", file=sys.stderr)
        return 2
    if not 1 <= args.workers <= 61:  # Windows limit of ProcessPoolExecutor
        print("ERROR: --workers must be in 1..61", file=sys.stderr)
        return 2
    catalog = build_catalog(args.input_dir, args.out, args.workers, args.html_top)
    print(" ".join(f"{k}={v}" for k, v in catalog["counts"].items()))
    print(f"catalogue: {Path(args.out) / 'CATALOG.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
