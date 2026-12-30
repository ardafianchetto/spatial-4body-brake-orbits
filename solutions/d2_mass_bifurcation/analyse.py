"""Spectrum of branch points: multipliers per C2 irrep, Krein signs, surviving T/2 symmetry. Resumes from data/points_<branch>.json.

usage: analyse.py <branch folder ...> [--stride N] [--dir ROOT_OF_BRANCHES]
"""
import argparse
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "catalog_merge"))
from common import *

HERE = Path(__file__).resolve().parent  # common.py has its own HERE
import mpmath as mp
import stability_hp as shp
import stability_hunt as sh
import verify as vf
from step2_spectra import action, exact_rotation


def spectrum(path):
    """Everything about one orbit file with *_hp fields and masses (1, 1, mu, mu) or (1, 1, 1, 1)."""
    path = Path(path)
    orbit = read(path)
    with tempfile.TemporaryDirectory() as tmp:
        data = shp.compute_monodromy(path, Path(tmp) / "M.json")
    m = [mp.mpf(s) for s in data["masses_hp"]]
    x = [mp.mpf(s) for row in data["positions_hp"] for s in row]
    M = shp.canonical(mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]]), m)
    N = shp.symmetry_basis(m, x)
    trivial = mp.matrix(24, 14)
    trivial[:, 0:7], trivial[:, 7:14] = N, shp.J24 * N
    Q = mp.qr(trivial, mode="full")[0][:, 14:24]
    M10, J10 = Q.T * M * Q, Q.T * shp.J24 * Q
    perm = [1, 0, 3, 2]  # the C2 axis of the branch
    R, err = exact_rotation(m, x, perm)
    S = Q.T * action(R, perm) * Q
    out = {"file": path.name, "mu": float(m[2] / m[0]), "c2_residual": err, "symp_M10": shp.symplectic_error(M10, J10)[0], "d_min_norm": orbit["metadata"]["d_min_norm"], "pairs": []}
    m64, y = np.array(orbit["masses"]), np.r_[np.ravel(orbit["positions"]), np.zeros(12)]
    out["T_inv"] = vf.invariant_period(m64, float(vf.energy(m64, y)), orbit["T"])
    for block, sign in (("even", 1), ("odd", -1)):
        val, vec = mp.eigsy((mp.eye(10) + sign * (S + S.T) / 2) / 2)
        cols = [k for k in range(10) if val[k] > 0.5]
        V = mp.matrix(10, len(cols))
        for a, k in enumerate(cols):
            V[:, a] = vec[:, k]
        B, J = V.T * M10 * V, V.T * J10 * V
        ev, E = mp.eig(B)
        pairs, _ = shp.reciprocal_pairs(list(ev))
        for a, b in pairs:
            z = (a if a.imag >= 0 else mp.conj(a)) if abs(abs(a) - 1) < 1e-10 else a
            kind = "elliptic" if abs(abs(a) - 1) < 1e-10 and abs(z.imag) > 1e-8 else "real" if abs(a.imag) < 1e-8 * abs(a) else "complex"
            krein = None
            if kind == "elliptic":
                v = E[:, min(range(len(ev)), key=lambda i: abs(ev[i] - z))]
                h = (1j * (v.H * J * v)[0]).real / (v.H * v)[0].real
                krein = int(mp.sign(h)) if abs(h) > 1e-6 else 0
            out["pairs"].append({"block": block, "type": kind, "modulus": float(abs(a)), "angle_deg": float(mp.degrees(mp.arg(z))), "re": float(z.real), "im": float(z.imag), "krein": krein})
    out["stable_pairs"] = sum(p["type"] == "elliptic" for p in out["pairs"])
    out["quartets"] = sum(p["type"] == "complex" for p in out["pairs"]) // 2
    out["max_mod"] = max(p["modulus"] for p in out["pairs"])
    return out


def job(p):
    try:
        return spectrum(p)
    except Exception as exc:
        return {"file": Path(p).name, "error": repr(exc)}


def brief(r):
    if "error" in r:
        return f"{r['file']} {r['error']}"
    f = lambda p: (f"e{p['angle_deg']:.3f}({'+' if p['krein'] == 1 else '-' if p['krein'] == -1 else '0'})" if p["type"] == "elliptic" else f"r{p['re']:.5g}" if p["type"] == "real" else f"c{p['modulus']:.5g}@{p['angle_deg']:.1f}")
    return f"mu={r['mu']:.7f} d={r['d_min_norm']:.2e} {r['stable_pairs']}/5 Q{r['quartets']} max {r['max_mod']:.6g} | even " + " ".join(f(p) for p in r["pairs"] if p["block"] == "even") + " | odd " + " ".join(f(p) for p in r["pairs"] if p["block"] == "odd")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("branches", nargs="+")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--dir", type=Path, default=HERE / "branches")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    with ProcessPoolExecutor(a.workers) as pool:
        for b in a.branches:
            store = HERE / "data" / f"points_{b}.json"
            old = {r["file"]: r for r in read(store)} if store.exists() else {}
            files = sorted((a.dir / b).glob("*.json"))
            todo = [f for i, f in enumerate(files) if (i % a.stride == 0 or i == len(files) - 1 or f.stem[0] != "p") and f.name not in old]
            old |= {r["file"]: r for r in pool.map(job, map(str, todo))}
            rows = sorted(old.values(), key=lambda r: r["file"])
            store.write_text(catalog.dumps(rows) + "\n", encoding="utf-8")
            print("##", b, len(rows))
            if not a.quiet:
                print("\n".join(map(brief, rows)))
