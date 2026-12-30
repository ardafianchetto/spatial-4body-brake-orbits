"""Numerical check of the forced double multipliers for a T/2 symmetry g of order 4.

r(t + T/2) = g r(t), P = M(T/2), N = g^-1 P, R0 = diag(I, -I), V_- = ker(g^2 + I) in the 10D symplectic quotient:
  M = g P g^-1 P = g^2 N^2                       so on V_-   M_- = -N_-^2
  brakes at 0 and T/2: N^-1 = g^2 R0 N R0        so on V_-   R0 N_- R0^-1 = -N_-^-1
N_- is symplectic, so its spectrum is invariant under mu -> 1/mu and mu -> -mu, and lambda = -mu^2 is double.

M and P are two separate runs of the unchanged build/monodromy_dd.exe (double-double Taylor); P is the run whose
input has the period T/2. The brake shape at T/2 comes from its --half-shift run. All algebra is in 50 digits.
Controls: the same two identities with the opposite sign, which must fail on V_-, and on V_+ = ker(g^2 - I),
where the signs are the opposite ones. Every g of order 4 is tested; the worst value is reported.
CLI:  python theorem_check.py [--workers 8]
"""
import sys

sys.dont_write_bytecode = True
import argparse
import json
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "catalog_merge"))
from common import ROOT, SYM_TOL, operations, order_of, read
from step2_spectra import action
import mpmath as mp
import numpy as np
import stability_hp as shp

mp.mp.dps = 50
NAMES = ["c2_m1_004", "c2_m1_005", "c2_m1_T36.53709162_d0.05213", "d2_m1_T33.32666184_d0.00894", "d2_m1_T33.69275709_d0.00229",
         "d2_m1_T43.32138176_d0.00023", "d2_m1_T49.56357649_d0.00012", "d2_m1_T54.83913358_d0.00006"]
IDENTITY_TOL = 1e-15  # relative
STRUCTURE = ("g_error", "g4_error", "g2_commutes_with_N", "reduction_error", "involution_split_error", "coupling_V_minus_V_plus")
CONTROL_MIN = 0.1     # the opposite sign has to miss by at least this


def norm(A):
    return mp.mnorm(A, mp.inf)


def rel(A, B):
    """|A - B| / |B|."""
    return float(norm(A - B) / norm(B))


def monodromy(orbit, tmp, tag, *options):
    source, target = Path(tmp) / f"{tag}_in.json", Path(tmp) / f"{tag}.json"
    source.write_text(json.dumps(orbit), encoding="utf-8")
    run = subprocess.run([str(shp.EXE), "--input", str(source), "--out", str(target), *options], capture_output=True, text=True)
    if run.returncode:
        raise ValueError((run.stderr or run.stdout).strip())
    data = read(target)
    m = [mp.mpf(s) for s in data["masses_hp"]]
    x = [mp.mpf(s) for row in data["positions_hp"] for s in row]
    return m, x, shp.canonical(mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]]), m)


def rotation(x, y, perm):
    """Orthogonal Q with y[perm[i]] = x[i] Q in 50 digits (centre of mass at 0), and its error."""
    X = mp.matrix([[x[3 * i + k] for k in range(3)] for i in range(4)])
    Y = mp.matrix([[y[3 * perm[i] + k] for k in range(3)] for i in range(4)])
    Q = mp.inverse(X.T * X) * (X.T * Y)
    return Q, float(norm(X * Q - Y) + norm(Q.T * Q - mp.eye(3)))


def eigenspace(G, sign):
    """Orthonormal basis of ker(G - sign I) for an orthogonal involution G."""
    n = G.rows
    val, vec = mp.eigsy((mp.eye(n) + sign * (G + G.T) / 2) / 2)
    cols = [k for k in range(n) if val[k] > 0.5]
    V = mp.matrix(n, len(cols))
    for a, k in enumerate(cols):
        V[:, a] = vec[:, k]
    return V, float(max(min(abs(v), abs(v - 1)) for v in val))


def identities(N, M, R, sign):
    """Errors of M = sign N^2 and R N R^-1 = sign N^-1."""
    return rel(sign * (N * N), M), rel(R * N * R.T, sign * mp.inverse(N))


def one(record):
    orbit = read(ROOT / record["file"])
    with tempfile.TemporaryDirectory() as tmp:
        m, x0, M = monodromy(orbit, tmp, "full")
        half = {**orbit, "T": orbit["T"] / 2, "T_hp": mp.nstr(mp.mpf(orbit["T_hp"]) / 2, 40)}
        _, _, P = monodromy(half, tmp, "half")
        _, x1, _ = monodromy(orbit, tmp, "shift", "--half-shift")
    f0, f1 = (np.array([float(c) for c in x]).reshape(4, 3) for x in (x0, x1))
    order4 = [p for d, p, q in operations([float(c) for c in m], f0, f1) if d < SYM_TOL and order_of(q) == 4]

    basis = shp.symmetry_basis(m, x0)
    trivial = mp.matrix(24, 14)
    trivial[:, 0:7], trivial[:, 7:14] = basis, shp.J24 * basis
    full = mp.qr(trivial, mode="full")[0]
    Q, T14 = full[:, 14:24], full[:, 0:14]
    R0 = mp.diag([1] * 12 + [-1] * 12)
    J10, M10, R10 = Q.T * shp.J24 * Q, Q.T * M * Q, Q.T * R0 * Q
    tests = []
    for perm in order4:
        q, g_err = rotation(x0, x1, perm)
        S = action(q, perm)
        N = S.T * P
        # g carries x(0) to x(T/2), so g and P alone do not act on the quotient at x(0); g^2, R0 and N = g^-1 P do.
        # g^2 and R0 are orthogonal and have to preserve Q; N has to preserve span(basis) and, being symplectic,
        # its annihilator span(basis, Q).
        S2 = S * S
        G2, N10 = Q.T * S2 * Q, Q.T * N * Q
        reduction = max([float(norm(T14.T * A * Q)) for A in (S2, R0)]
                        + [float(norm(N * basis - basis * (basis.T * N * basis)) / norm(N)), float(norm((shp.J24 * basis).T * N * Q) / norm(N))])
        V, split = eigenspace(G2, -1)
        U, _ = eigenspace(G2, 1)
        Nm, Mm, Rm, Jm = (V.T * A * V for A in (N10, M10, R10, J10))
        Np, Mp, Rp = (U.T * A * U for A in (N10, M10, R10))
        mu = list(mp.eig(Nm, left=False, right=False))
        lam = [-z * z for z in mu]
        doubles = sorted(lam, key=lambda z: (-abs(z), -z.imag))[:2]
        if abs(abs(doubles[0]) - 1) < 1e-10:  # elliptic: the two values in the upper half plane
            doubles = [z for z in lam if z.imag > 0]
        size = float(max(abs(z) for z in mu))
        a, b = identities(Nm, Mm, Rm, -1)
        wa, wb = identities(Nm, Mm, Rm, 1)
        pa, pb = identities(Np, Mp, Rp, 1)
        tests.append({
            "perm": perm, "det_g": int(round(float(mp.det(q)))), "g_error": g_err, "g4_error": float(norm(S2 * S2 - mp.eye(24))),
            "g2_commutes_with_N": float(norm(S2 * N - N * S2) / norm(N)), "reduction_error": reduction, "involution_split_error": split, "dim_V_minus": V.cols, "coupling_V_minus_V_plus": float(norm(U.T * N10 * V) / norm(N10)),
            "err_M_plus_N2": a, "err_R0_N_R0_plus_Ninv": b, "symplectic_err": shp.symplectic_error(Nm, Jm)[0],
            "symplectic_err_abs": shp.symplectic_error(Nm, Jm)[1],
            "mu_minus_mu_err": max(float(min(abs(z + w) for w in mu) / abs(z)) for z in mu),
            "mu_inverse_err": max(float(min(abs(1 / z - w) for w in mu) / abs(1 / z)) for z in mu), "trace_rel": float(abs(sum(mu)) / size),
            "doublet_split": float(abs(doubles[0] - doubles[1]) / abs(doubles[0])) if len(doubles) == 2 else None,
            "control_wrong_sign": [wa, wb], "control_V_plus": [pa, pb],
            "mu": [[mp.nstr(z.real, 20), mp.nstr(z.imag, 20)] for z in mu],
            "lambda": [mp.nstr(doubles[0].real, 20), mp.nstr(doubles[0].imag, 20)]})
    return {"name": record["name"], "file": record["file"], "M_norm": float(norm(M)), "P_norm": float(norm(P)),
            "symp_err_P": shp.symplectic_error(P, shp.J24)[0], "tests": tests}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    registry = {r["name"]: r for r in read(HERE.parent / "catalog_merge" / "data" / "registry.json")}
    spectra = read(HERE.parent / "catalog_merge" / "data" / "spectra.json")
    expected = sorted(n for n, s in spectra.items() if 4 in s["symmetry"]["shift_orders"])
    assert expected == sorted(NAMES), f"orbits with a T/2 symmetry of order 4: {expected}"
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(one, [registry[n] for n in NAMES]))
    checks = ("err_M_plus_N2", "err_R0_N_R0_plus_Ninv", "symplectic_err", "mu_minus_mu_err", "mu_inverse_err")
    for r in results:
        s = spectra[r["name"]]
        r["space_time_group"] = s["symmetry"]["space_time"]
        r["worst"] = {k: max(t[k] for t in r["tests"]) for k in checks}
        r["control_wrong_sign_min"] = min(min(t["control_wrong_sign"]) for t in r["tests"])
        r["control_V_plus_max"] = max(max(t["control_V_plus"]) for t in r["tests"])
        # the doublet of the catalogue, computed there from M alone
        value = mp.mpc(*r["tests"][0]["lambda"])
        stored = [mp.mpc(*d["value"]) for d in s["doubles"]]
        r["catalogue_doublet_rel_diff"] = float(min(abs(value - z) for z in stored) / abs(value)) if stored else None
        r["confirmed"] = bool(r["tests"] and max(r["worst"].values()) < IDENTITY_TOL and r["control_wrong_sign_min"] > CONTROL_MIN
                              and r["control_V_plus_max"] < IDENTITY_TOL and r["catalogue_doublet_rel_diff"] is not None
                              and r["catalogue_doublet_rel_diff"] < 1e-10 and all(t["dim_V_minus"] == 4 and max(t[k] for k in STRUCTURE) < IDENTITY_TOL for t in r["tests"]))
        r["structure_worst"] = {k: max(t[k] for t in r["tests"]) for k in STRUCTURE}
    out = {"statement": "On V_- = ker(g^2 + I): M_- = -N_-^2 and R0 N_- R0^-1 = -N_-^-1 with N = g^-1 M(T/2)",
           "limits": {"identity": IDENTITY_TOL, "wrong_sign_at_least": CONTROL_MIN}, "all_confirmed": all(r["confirmed"] for r in results), "orbits": results}
    (HERE / "theorem_check.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    e = lambda v: f"{v:.1e}"
    lines = ["# Forced double multipliers for a T/2 symmetry of order 4: numerical check", "",
             "Written by `theorem_check.py`; all values in `theorem_check.json`. Relative errors, worst over all g of order 4.", "",
             "| orbit | group | det g | dim V_- | M_- + N_-^2 | R0 N_- R0^-1 + N_-^-1 | symplectic | mu <-> -mu | mu <-> 1/mu | wrong sign (min) | double lambda | confirmed |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in results:
        t, w = r["tests"][0], r["worst"]
        re, im = map(float, t["lambda"])
        value = f"{re:.8g}" if abs(im) < 1e-12 * abs(re) else f"exp(+-i {abs(np.degrees(np.arctan2(im, re))):.4f} deg)"
        lines.append(f"| {r['name']} | {r['space_time_group']} | {t['det_g']:+d} | {t['dim_V_minus']} | " + " | ".join(e(w[k]) for k in checks)
                     + f" | {r['control_wrong_sign_min']:.2f} | {value} | {'yes' if r['confirmed'] else 'NO'} |")
    text = "\n".join(lines) + "\n"
    (HERE / "THEOREM_CHECK.md").write_text(text, encoding="utf-8")
    print(text)
    for r in results:
        t = r["tests"][0]
        print(r["name"], f"g tested {len(r['tests'])}, |M| {r['M_norm']:.1e}, |P| {r['P_norm']:.1e}, symp(P) {r['symp_err_P']:.1e}, reduction {t['reduction_error']:.1e}, "
              f"structure worst {max(r['structure_worst'].values()):.1e}, V_+ {r['control_V_plus_max']:.1e}, catalogue {r['catalogue_doublet_rel_diff']}, split {t['doublet_split']}")
    return 0 if out["all_confirmed"] else 1


if __name__ == "__main__":
    sys.exit(main())
