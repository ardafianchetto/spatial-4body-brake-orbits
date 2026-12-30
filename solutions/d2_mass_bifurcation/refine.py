"""Critical masses on the branches (root finding on real block invariants) and the m <-> 1/m check. Writes data/critical.json."""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

from analyse import *

EXE_B = HERE / "bin/branch_dd.exe"


def seeds(branch, mu, n=4):
    """n branch points closest to mu, all before the fold."""
    pts = []
    for line in (HERE / f"branches/{branch}.log").read_text().splitlines():
        if line.startswith("FOLD"):
            break
        if line.startswith("POINT p"):
            pts.append((float(line.split("mu=")[1].split()[0]), line.split()[1]))
    pts = sorted(pts, key=lambda q: abs(q[0] - mu))
    kept = []
    for q in pts:
        if all(abs(q[0] - k[0]) > 2e-4 for k in kept):
            kept.append(q)
        if len(kept) == n:
            break
    return [str(HERE / f"branches/{branch}/{q[1]}.json") for q in kept]


def at(branch, mu, tag):
    out = HERE / f"points/{branch}_{tag}.json"
    out.parent.mkdir(exist_ok=True)
    r = subprocess.run([str(EXE_B), "at", f"{mu:.17g}", str(out), *seeds(branch, mu)], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{branch} {mu}: {r.stderr}")
    return out


def bs(rec, block):
    lam = [complex(p["re"], p["im"]) for p in rec["pairs"] if p["block"] == block]
    return [z + 1 / z for z in lam]


def invariant(rec, block, kind):
    b = bs(rec, block)
    v = 1
    if kind == "disc":
        for i in range(len(b)):
            for k in range(i):
                v *= (b[i] - b[k]) ** 2
    else:
        for z in b:
            v *= z - (2 if kind == "+1" else -2)
    return v.real


CRIT = [  # name, branch, block, kind, bracket
    ("T49_dir1_plus1_odd", "T49_dir1_up", "odd", "+1", 1.1199, 1.1282), ("T49_dir1_plus1_odd_down", "T49_dir1_down", "odd", "+1", 0.8766, 0.8885),
    ("T49_dir1_plus1_even", "T49_dir1_up", "even", "+1", 1.4161, 1.4291), ("T49_dir1_quartet_to_real", "T49_dir1_up", "even", "disc", 2.4274, 2.4542),
    ("T49_dir2_krein", "T49_dir2_up", "odd", "disc", 1.0161, 1.0226), ("T49_dir2_krein_down", "T49_dir2_down", "odd", "disc", 0.9763, 0.9807),
    ("T43_dir1_quartet_to_real", "T43_dir1_up", "odd", "disc", 1.3003, 1.3067), ("T43_dir1_plus1_in", "T43_dir1_up", "odd", "+1", 1.3207, 1.3382),
    ("T43_dir1_plus1_out", "T43_dir1_up", "odd", "+1", 1.3381, 1.3692), ("T43_dir2_minus1", "T43_dir2_up", "even", "-1", 1.1247, 1.1332)]


def root(c):
    name, branch, block, kind, a, b = c
    f = lambda mu, k: (lambda r: (invariant(r, block, kind), r))(spectrum(at(branch, mu, f"{name}_{k}")))
    fa, fb = f(a, "a")[0], f(b, "b")[0]
    if fa * fb > 0:
        return {"name": name, "error": f"no sign change {fa} {fb}"}
    side = 0
    for k in range(9):  # Illinois
        mu = (a * fb - b * fa) / (fb - fa)
        v, rec = f(mu, "x")
        if v * fb < 0:
            a, fa, side = b, fb, 0
        else:
            fa *= 0.5
        step, (b, fb) = abs(mu - b), (mu, v)
        if step < 1e-9 or v == 0:
            break
    return {"name": name, "branch": branch, "block": block, "kind": kind, "mu": mu, "last_step": step, "residual": v, "iterations": k + 1, "point": rec}


def lowest(_):
    """Minimum of max_mod on T43 direction 1: three-point parabola, repeated."""
    pts = [(mu, spectrum(at("T43_dir1_up", mu, "min"))) for mu in (1.350, 1.362, 1.374)]
    for _ in range(3):
        c = np.polyfit([p[0] - 1.36 for p in pts], [p[1]["max_mod"] for p in pts], 2)
        mu = 1.36 - c[1] / (2 * c[0])
        pts = sorted(pts + [(mu, spectrum(at("T43_dir1_up", mu, "min")))], key=lambda p: p[1]["max_mod"])[:3]
    return {"name": "T43_dir1_min_max_mod", "branch": "T43_dir1_up", "mu": pts[0][0], "point": pts[0][1]}


def mirror(c):
    """The orbit at mu on the m < 1 side against the orbit at 1/mu on the m > 1 side."""
    key, mu = c
    a, b = spectrum(at(f"{key}_down", mu, "mirror")), spectrum(at(f"{key}_up", 1 / mu, "mirror"))
    s = lambda r, bl: sorted(bs(r, bl), key=lambda z: (round(z.real, 5), z.imag))
    diff = max(abs(x - y) / max(1, abs(x)) for bl in ("even", "odd") for x, y in zip(s(a, bl), s(b, bl)))
    return {"name": f"{key}_mirror", "mu": mu, "max_rel_diff_b": diff, "rel_diff_T_inv": abs(a["T_inv"] / b["T_inv"] - 1), "rel_diff_d_min_norm": abs(a["d_min_norm"] / b["d_min_norm"] - 1),
            "same_type": [a[k] == b[k] for k in ("stable_pairs", "quartets")]}


def work(j):
    try:
        return j[0](j[1])
    except Exception as exc:
        return {"name": str(j[1]), "error": repr(exc)}


if __name__ == "__main__":
    jobs = [(root, c) for c in CRIT] + [(lowest, 0)] + [(mirror, c) for c in (("T49_dir1", 0.92), ("T49_dir2", 0.97), ("T43_dir1", 0.96), ("T43_dir2", 0.97))]
    with ProcessPoolExecutor(10) as pool:
        out = list(pool.map(work, jobs))
    # fold of T43 direction 1: cubic fit of mu(T_half) through the points around the maximum
    P = [(float(l.split("T_half=")[1].split()[0]), float(l.split("mu=")[1].split()[0])) for l in (HERE / "branches/T43_dir1_up.log").read_text().splitlines() if l.startswith("POINT p")]
    i = max(range(len(P)), key=lambda k: P[k][1])
    est = []
    for w, deg in ((2, 4), (3, 6)):
        t = np.array(P[i - w:i + w + 1])
        t0, s = t[w, 0], np.ptp(t[:, 0])
        q = np.poly1d(np.polyfit((t[:, 0] - t0) / s, t[:, 1], deg))
        r = [z.real for z in q.deriv().roots if abs(z.imag) < 1e-9 and abs(z) < 0.5]
        est.append(float(max(q(z) for z in r)))
    out.append({"name": "T43_dir1_fold", "mu": est[1], "fit_difference": abs(est[1] - est[0])})
    (HERE / "data/critical.json").write_text(catalog.dumps(out) + "\n", encoding="utf-8")
    for r in out:
        print({k: v for k, v in r.items() if k != "point"})
        if "point" in r:
            print("     ", brief(r["point"]), f"T_inv={r['point']['T_inv']:.6f}")
