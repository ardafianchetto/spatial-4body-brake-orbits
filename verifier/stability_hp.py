"""Floquet multipliers in 50 digits from the double-double monodromy matrix (G = 1).

CLI:  python verifier/stability_hp.py <certified.json | orbit_hp.json> [--workers 8] [--cross-check 2]

build/monodromy_dd.exe integrates the full 24x24 variational equations. Here M is
1. transformed to canonical coordinates z = (q, p = m v): M_canon = D M D^-1,
2. checked for symplecticity, relative to |M|^2 because round-off grows like that,
3. reduced to the 10D symplectic quotient. N = span(3 translations, 3 rotations, flow direction)
   is isotropic at a brake point and M fixes it; J N spans the gradients of momentum, angular
   momentum and energy. On the complement Q of [N, J N], M_10 = Q^T M Q is symplectic for the
   form J_10 = Q^T J Q (not for the standard J). The 14 trivial multipliers 1 sit in 2x2 Jordan
   blocks; the reduction removes them exactly instead of splitting them by round-off,
4. solved with mpmath.eig and matched into 5 pairs lambda * lambda' = 1.
Symplecticity alone does not prove that M belongs to the orbit, so the invariance of N and J N is
checked as well, and the catalogue run compares every spectrum with stability.py.
"""
import argparse
import json
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mpmath as mp
import numpy as np

import catalog
import stability as st
import verify as vf
from rescue_hp import polish

mp.mp.dps = 50
ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "build" / "monodromy_dd.exe"
SYMP_TOL = 1e-24     # relative, for M_canon and for M_10
INVARIANCE_TOL = 1e-20  # |M n - n| and |M^T c - c| relative to |M|
PAIR_TOL = 1e-10     # largest accepted |lambda * partner - 1|
COUNTS = ("n_elliptic_pairs", "n_hyperbolic_pairs", "n_loxodromic_quartets")
J24 = mp.matrix(24)
for _i in range(12):
    J24[_i, 12 + _i], J24[12 + _i, _i] = mp.mpf(1), mp.mpf(-1)


def norm_inf(A):
    return mp.mnorm(A, mp.inf)


def compute_monodromy(orbit_file, out, half_shift=False):
    """Runs monodromy_dd.exe; returns the parsed output, which is also left in `out`.

    half_shift: the period that starts at t = T/2. That point comes out of an integration with an
    error near 1e-29, which one period of a strongly unstable orbit amplifies by |M|. It is therefore
    polished with polish_dd.exe, exactly as the point at t = 0 was, before M is computed from it.
    The polished copy has another scale and orientation; multipliers do not depend on either.
    If polish_dd.exe stops above its limit (round-off floor), the raw point is used and "start" says
    so; the result has to pass the same checks.
    """
    out = Path(out)

    def execute(source, target, *options):
        target.unlink(missing_ok=True)  # a failed run must not leave an older result behind
        run = subprocess.run([str(EXE), "--input", str(source), "--out", str(target), *options],
                             capture_output=True, text=True)
        if run.returncode != 0:
            raise ValueError((run.stderr or run.stdout).strip())

    if not half_shift:
        execute(orbit_file, out)
        return json.loads(out.read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory() as tmp:
        shifted, polished = Path(tmp) / "shifted.json", Path(tmp) / f"{Path(orbit_file).stem}.json"
        execute(orbit_file, shifted, "--half-shift")
        error, _ = polish(shifted, polished)
        execute(shifted if error else polished, out)
    data = json.loads(out.read_text(encoding="utf-8"))
    data["start"] = "T/2, not polished" if error else "T/2, polished"
    out.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    return data


def canonical(M, m):
    """D M D^-1 with D = diag(1, m): (r, v) -> (q, p = m v)."""
    D = [mp.mpf(1)] * 12 + [m[k // 3] for k in range(12)]
    return mp.matrix([[D[i] * M[i, j] / D[j] for j in range(24)] for i in range(24)])


def symplectic_error(M, J):
    """(relative to |M|^2, absolute), infinity norm."""
    err = norm_inf(M.T * J * M - J)
    return float(err / norm_inf(M) ** 2), float(err)


def symmetry_basis(m, x):
    """Orthonormal 24x7 basis N of the translations, rotations and the flow direction at a brake point."""
    M = mp.fsum(m)
    com = [mp.fsum(m[i] * x[3 * i + k] for i in range(4)) / M for k in range(3)]
    r = [[x[3 * i + k] - com[k] for k in range(3)] for i in range(4)]
    vectors = []
    for k in range(3):
        a, b = (k + 1) % 3, (k + 2) % 3
        shift, spin = [mp.mpf(0)] * 24, [mp.mpf(0)] * 24
        for i in range(4):
            shift[3 * i + k] = mp.mpf(1)
            spin[3 * i + a], spin[3 * i + b] = -r[i][b], r[i][a]  # e_k x r_i
        vectors += [shift, spin]
    force = [mp.mpf(0)] * 12
    for i, j in zip(map(int, vf.I), map(int, vf.J)):
        d = [r[j][k] - r[i][k] for k in range(3)]
        c = m[i] * m[j] / mp.fsum(e * e for e in d) ** mp.mpf(1.5)
        for k in range(3):
            force[3 * i + k] += c * d[k]
            force[3 * j + k] -= c * d[k]
    vectors.append([mp.mpf(0)] * 12 + force)
    return mp.qr(mp.matrix(vectors).T, mode="skinny")[0]


def reduce_10(M, m, x):
    """(M_10, J_10, error of M N = N, error of (J N)^T M = (J N)^T), errors relative to |M|."""
    N = symmetry_basis(m, x)
    C = J24 * N
    trivial = mp.matrix(24, 14)
    trivial[:, 0:7], trivial[:, 7:14] = N, C
    Q = mp.qr(trivial, mode="full")[0][:, 14:24]
    size = norm_inf(M)
    return (Q.T * M * Q, Q.T * J24 * Q, float(norm_inf(M * N - N) / size),
            float(norm_inf(C.T * M - C.T) / size))


def reciprocal_pairs(eig):
    """[(lambda, partner)] with |lambda| >= |partner|, largest first, and the largest |product - 1|."""
    rest, pairs, error = sorted(eig, key=abs, reverse=True), [], mp.mpf(0)
    while rest:
        x = rest.pop(0)
        k = min(range(len(rest)), key=lambda i: abs(x * rest[i] - 1))
        pairs.append((x, rest.pop(k)))
        error = max(error, abs(pairs[-1][0] * pairs[-1][1] - 1))
    return pairs, float(error)


def analyze_monodromy(data):
    """Report of a monodromy_dd.exe output."""
    m = [mp.mpf(s) for s in data["masses_hp"]]
    x = [mp.mpf(s) for row in data["positions_hp"] for s in row]
    M = canonical(mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]]), m)
    rel, absolute = symplectic_error(M, J24)
    M10, J10, right, left = reduce_10(M, m, x)
    rel10, abs10 = symplectic_error(M10, J10)
    eig = mp.eig(M10, left=False, right=False)
    pairs, pairing = reciprocal_pairs(eig)
    spectrum = st.symplectic_spectrum([complex(z) for z in eig])
    warnings = [spectrum["spectrum_warning"]] if spectrum["spectrum_warning"] else []
    for label, value, limit in (("symplectic error", rel, SYMP_TOL), ("symplectic error of M_10", rel10, SYMP_TOL),
                                ("invariance error", max(right, left), INVARIANCE_TOL),
                                ("reciprocal pairing error", pairing, PAIR_TOL)):
        if not value < limit:
            warnings.append(f"{label} {value:.2e}")
    elliptic = [abs(abs(z) - 1) for pair in pairs for z in pair if abs(abs(z) - 1) < st.CIRCLE_TOL]
    return {
        "name": data["name"], "start": data["start"], "taylor_steps": data["taylor_steps"],
        "truncation_rel": data["truncation_rel"], "closure_dd": data["closure_dd"], "M_norm": float(norm_inf(M)),
        "rel_symp_err": rel, "abs_symp_err": absolute, "rel_symp_err_M10": rel10, "abs_symp_err_M10": abs10,
        "invariance_err": max(right, left), "pairing_error": pairing,
        **{k: spectrum[k] for k in COUNTS},
        "max_floquet_mod": float(abs(pairs[0][0])),
        "pair_moduli": [float(abs(a)) for a, _ in pairs],
        "contracting_moduli": [float(abs(b)) for _, b in pairs],
        "elliptic_angles_deg": spectrum["elliptic_angles_deg"],
        "circle_err": float(max(elliptic)) if elliptic else None,
        "spectrum_warning": "; ".join(warnings) or None,
        "multipliers": [[mp.nstr(z.real, 30), mp.nstr(z.imag, 30)] for pair in pairs for z in pair],
    }


def relative_difference(a, b):
    """Largest relative difference of the 10 moduli of two reports, contracting ones included."""
    moduli = [[abs(mp.mpc(*z)) for z in r["multipliers"]] for r in (a, b)]
    return float(max(abs(x / y - 1) for x, y in zip(*moduli)))


def run(job):
    """Pool worker: (orbit file, output file, half shift) -> report."""
    try:
        return analyze_monodromy(compute_monodromy(*job))
    except (OSError, ValueError, ZeroDivisionError) as exc:
        return {"name": Path(job[0]).stem, "error": str(exc)}


def run64(orbit_file):
    return st.analyze_orbit(json.loads(Path(orbit_file).read_text(encoding="utf-8")))


def table(rows):
    lines = ["| orbit | stable_pairs | quartets | max_mod | pair_moduli | angles_deg | rel_symp_err | abs_symp_err "
             "| rel_symp_err_M10 | pairing_error | vs stability.py | 64-bit warning | warning |", "|" + "---|" * 13]
    for r in rows:
        lines.append(f"| {r['name']} | {r['n_elliptic_pairs']}/5 | {r['n_loxodromic_quartets']} "
                     f"| {r['max_floquet_mod']:.8g} | {catalog.format_moduli(r)} "
                     f"| {', '.join(f'{x:.3f}' for x in r['elliptic_angles_deg'])} | {r['rel_symp_err']:.1e} "
                     f"| {r['abs_symp_err']:.1e} | {r['rel_symp_err_M10']:.1e} | {r['pairing_error']:.1e} "
                     f"| {r['diff_64bit']:.1e}{'' if r['same_type_64bit'] else ' TYPE'} "
                     f"| {'yes' if r['warning_64bit'] else ''} | {r['spectrum_warning'] or ''} |")
    return "\n".join(lines)


def survey(certified, workers, n_cross):
    base = certified.parent
    names = [r["name"] for r in json.loads(certified.read_text(encoding="utf-8"))]
    (base / "monodromy").mkdir(exist_ok=True)

    def job(name, half):
        return str(base / "orbits" / f"{name}.json"), str(base / "monodromy" / f"{name}{'_half' * half}.json"), half

    with ProcessPoolExecutor(workers) as pool:
        old = pool.map(run64, [job(n, False)[0] for n in names])
        rows = list(pool.map(run, [job(n, False) for n in names]))
        for r in rows:
            if "error" in r:
                raise ValueError(f"{r['name']}: {r['error']}")
        for name, r, o in zip(names, rows, old):
            r.update(name=name, diff_64bit=max(abs(a / b - 1) for a, b in zip(r["pair_moduli"], o["pair_moduli"])),
                     same_type_64bit=all(r[k] == o[k] for k in COUNTS), warning_64bit=o["spectrum_warning"])
        rows.sort(key=lambda r: (-r["n_elliptic_pairs"], r["max_floquet_mod"]))
        chaotic = sorted(rows, key=lambda r: -r["max_floquet_mod"])[:n_cross]
        checked = chaotic + [r for r in rows if r["name"] == "c2_m1_004" and r not in chaotic]
        shifted = list(pool.map(run, [job(r["name"], True) for r in checked]))
    cross = []
    for a, b in zip(checked, shifted):
        if "error" in b:
            raise ValueError(f"{b['name']} from T/2: {b['error']}")
        cross.append({"name": a["name"], "max_mod": a["max_floquet_mod"], "moduli_rel_diff": relative_difference(a, b),
                      "same_type": all(a[k] == b[k] for k in COUNTS), "start_half": b["start"],
                      "rel_symp_err_half": b["rel_symp_err"],
                      "warning_half": b["spectrum_warning"], "pair_moduli_0": a["pair_moduli"],
                      "pair_moduli_half": b["pair_moduli"]})
    return rows, cross


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("source", type=Path, help="certified.json (whole catalogue) or one orbit with *_hp fields")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--cross-check", type=int, default=2, metavar="N",
                    help="repeat the N most unstable orbits and c2_m1_004 from t = T/2")
    ap.add_argument("--half-shift", action="store_true", help="single orbit: start at t = T/2")
    args = ap.parse_args(argv)
    try:
        if isinstance(json.loads(args.source.read_text(encoding="utf-8-sig")), dict):
            with tempfile.TemporaryDirectory() as tmp:
                report = analyze_monodromy(compute_monodromy(args.source, Path(tmp) / "M.json", args.half_shift))
            multipliers = report.pop("multipliers")
            vf.print_report(report)
            for z in multipliers:
                print(f"{'lambda':>22} : {z[0]} {z[1]}i")
            return 1 if report["spectrum_warning"] else 0
        rows, cross = survey(args.source, args.workers, args.cross_check)
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    def worst(key):
        r = max(rows, key=lambda r: r[key])
        return f"{r[key]:.2e} ({r['name']})"

    noisy = [r["name"] for r in rows if r["spectrum_warning"]]
    head = [f"orbits: {len(rows)}",
            f"warnings: {len(noisy)} ({', '.join(noisy) or 'none'}); 64-bit stability.py, same start: "
            f"{sum(bool(r['warning_64bit']) for r in rows)}",
            f"repeated from t = T/2: {len(cross)}, warnings there: {sum(bool(c['warning_half']) for c in cross)}",
            *(f"worst {k}: {worst(k)}" for k in ("rel_symp_err", "abs_symp_err", "rel_symp_err_M10", "invariance_err",
                                                 "pairing_error", "truncation_rel", "diff_64bit")),
            f"orbits whose pair types differ from stability.py: {sum(not r['same_type_64bit'] for r in rows)}",
            "elliptic pairs: " + ", ".join(f"{k}/5: {sum(r['n_elliptic_pairs'] == k for r in rows)}" for k in range(6)),
            f"smallest max_mod: {min((r['max_floquet_mod'], r['name']) for r in rows)}"]
    lines = ["| orbit | max_mod | largest rel. difference of the 10 moduli | same type | rel_symp_err (T/2) "
             "| start |", "|" + "---|" * 6]
    lines += [f"| {c['name']} | {c['max_mod']:.8g} | {c['moduli_rel_diff']:.2e} | {c['same_type']} "
              f"| {c['rel_symp_err_half']:.1e} | {c['start_half']} |" for c in cross]
    summary = "\n".join(f"- {h}" for h in head) + "\n\n## t = 0 against t = T/2\n\n" + "\n".join(lines)
    base = args.source.parent
    (base / "STABILITY_HP.md").write_text(f"# Floquet multipliers, 50 digits\n\n{summary}\n\n## Orbits\n\n"
                                          f"{table(rows)}\n", encoding="utf-8")
    (base / "stability_hp.json").write_text(catalog.dumps({"orbits": rows, "cross_check": cross}) + "\n",
                                            encoding="utf-8")
    print(summary)
    bad = noisy or not all(r["same_type_64bit"] for r in rows) or any(c["warning_half"] or not c["same_type"] for c in cross)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
