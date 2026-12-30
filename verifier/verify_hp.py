"""Independent 50-digit verifier for brake orbits polished by build/polish_dd.exe (G = 1).

Integrates the raw 24D system with mpmath over the full period 0 -> T. The method is
Gragg-Bulirsch-Stoer extrapolation in its form for y'' = f(y) (Stoermer's rule, harmonic step
sequence), so it shares neither arithmetic nor algorithm with the C++ Taylor integrator.
No symmetry is assumed: the second half of the period is integrated, not mirrored.

CLI:  python verifier/verify_hp.py <orbit_hp.json>
Exit: 0 = VALID_3D_BRAKE_HP, 1 = verified but not valid, 2 = unusable input.

Every number comes from the 50-digit trajectory; no 64-bit integrator is called. Closure, brake
and energy errors are evaluated in 50 digits. The geometric conditions (d_min, 3D, primitive
period) use cubic Hermite curves through the exact nodes (t, r, v, a), rounded to float64; the
smallest distance is then evaluated again in 50 digits at the time where the curve found it.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.interpolate import CubicHermiteSpline

import verify as vf

mp.mp.dps = 50
STAGES = 13           # rows of the extrapolation table: order 26
LOCAL_TOL = "1e-32"   # accepted difference of the last two table entries
MAX_STEPS = 20000

POS_TOL = VEL_TOL = 1e-20
BRAKE_TOL = 1e-22
ENERGY_TOL = 1e-24
DMIN_TOL = 1e-4
COM_TOL = 1e-29       # |centre of mass| at t = 0
PLANAR_TOL, VOLUME_TOL = 1e-3, 1e-4  # sigma3 / sigma1 and tetrahedron volume / R_char^3, as in verify.py
STOP_TOL = 1e-3       # an interior speed minimum below this fraction of v_rms is a brake point
PLANAR_SAMPLES = 500  # equally spaced in time on [0, T/2]
SUBSTEPS = 8          # samples of the Hermite curves per integration step
FIELD_TOL = 1e-14     # absolute, float fields against *_hp fields
PAIRS = [(int(i), int(j)) for i, j in zip(vf.I, vf.J)]


# ---------------------------------------------------------------- physics (mpf lists)

def accelerations(x, m):
    a = [mp.mpf(0)] * 12
    for i, j in PAIRS:
        p, q = 3 * i, 3 * j
        dx, dy, dz = x[q] - x[p], x[q + 1] - x[p + 1], x[q + 2] - x[p + 2]
        d2 = dx * dx + dy * dy + dz * dz
        c = 1 / (d2 * mp.sqrt(d2))
        ci, cj = m[j] * c, m[i] * c
        a[p] += ci * dx
        a[p + 1] += ci * dy
        a[p + 2] += ci * dz
        a[q] -= cj * dx
        a[q + 1] -= cj * dy
        a[q + 2] -= cj * dz
    return a


def energy(m, x, v):
    kinetic = mp.fsum(m[k // 3] * v[k] ** 2 for k in range(12)) / 2
    return kinetic - mp.fsum(m[i] * m[j] / distance(x, i, x, j) for i, j in PAIRS)


def distance(a, i, b, j):
    return mp.sqrt(mp.fsum((a[3 * i + k] - b[3 * j + k]) ** 2 for k in range(3)))


def max_norm(v):
    """Largest Euclidean norm of the four 3-vectors."""
    return max(mp.sqrt(mp.fsum(c * c for c in v[k:k + 3])) for k in (0, 3, 6, 9))


# ---------------------------------------------------------------- GBS integrator

def stoermer(x0, v0, a0, m, H, n):
    """n steps of Stoermer's rule over H; the error expands in powers of (H/n)^2."""
    h = H / n
    half, m_h2 = h / 2, [mi * h * h for mi in m]
    delta = [h * (v + half * a) for v, a in zip(v0, a0)]
    x = [p + d for p, d in zip(x0, delta)]
    for _ in range(n - 1):
        delta = [d + a for d, a in zip(delta, accelerations(x, m_h2))]
        x = [p + d for p, d in zip(x, delta)]
    return x + [d / h + half * a for d, a in zip(delta, accelerations(x, m))]


# Aitken-Neville weights 1 / ((n / (n - k))^2 - 1) for the sequence n = 1, 2, 3, ...
WEIGHTS = [[mp.mpf((n - k) ** 2) / (n ** 2 - (n - k) ** 2) for k in range(1, n)] for n in range(1, STAGES + 1)]


def gbs_step(x, v, a, m, H):
    """Returns (24 extrapolated components, error estimate)."""
    previous = []
    for n in range(1, STAGES + 1):
        row = [stoermer(x, v, a, m, H, n)]
        for old, w in zip(previous, WEIGHTS[n - 1]):
            row.append([q + (q - p) * w for p, q in zip(old, row[-1])])
        previous = row
    return row[-1], max(abs(p - q) for p, q in zip(row[-1], row[-2]))


def integrate(m, x, v, stops, on_step, h0="0.01"):
    """Adaptive integration from t = 0; returns the states (x, v) at the increasing times `stops`.

    on_step(t, x, v, a) is called after every accepted step.
    """
    tol, t, H = mp.mpf(LOCAL_TOL), mp.mpf(0), mp.mpf(h0)
    states, steps = [], 0
    a = accelerations(x, m)
    for stop in stops:
        while t < stop:
            steps += 1
            if steps > MAX_STEPS:
                raise ValueError("50-digit integration: too many steps")
            last = t + H >= stop
            h = stop - t if last else H
            y, err = gbs_step(x, v, a, m, h)
            factor = 0.8 * float(tol / max(err, tol * mp.mpf("1e-30"))) ** (1.0 / (2 * STAGES - 1))
            if err <= tol:
                t = stop if last else t + h
                x, v = y[:12], y[12:]
                a = accelerations(x, m)
                on_step(t, x, v, a)
                if last:  # h was cut to hit the stop: it says nothing against the old H
                    H = max(H, h * min(factor, 3.0))
                    continue
            H = h * max(0.1, min(factor, 3.0))
        states.append((x, v))
    return states


# ---------------------------------------------------------------- geometry of the 50-digit nodes

def curves(nodes):
    """(t, position curve, velocity curve) of the nodes (t, x, v, a) as float64 cubic Hermite splines."""
    t = np.array([float(n[0]) for n in nodes])
    x, v, a = (np.array([[float(c) for c in n[k]] for n in nodes]) for k in (1, 2, 3))
    return t, CubicHermiteSpline(t, x, v), CubicHermiteSpline(t, v, a)


def substeps(t):
    """The nodes and SUBSTEPS - 1 equally spaced points inside every step."""
    return np.append((t[:-1, None] + np.diff(t)[:, None] * np.arange(SUBSTEPS) / SUBSTEPS).ravel(), t[-1])


def pair_minimum(x):
    """Smallest pair distance of positions (12,) or (N, 12)."""
    r = np.reshape(x, np.shape(x)[:-1] + (4, 3))
    return np.linalg.norm(r[..., vf.J, :] - r[..., vf.I, :], axis=-1).min(axis=-1)


def min_distance_hp(m, nodes, t, position):
    """Smallest pair distance on the whole trajectory (mpf)."""
    s = substeps(t)
    d = pair_minimum(position(s))
    times = [s[int(np.argmin(d))]]
    minima = vf.interior_minima(d)
    for i in minima[np.argsort(d[minima])][:3]:
        lo, hi = s[i - 1] - s[i], s[i + 1] - s[i]
        res = vf.minimize_scalar(lambda u: float(pair_minimum(position(s[i] + u))), bounds=(lo, hi),
                                 method="bounded", options={"xatol": 1e-12 * (hi - lo), "maxiter": 200})
        times.append(s[i] + float(res.x))

    def nearest(x):
        return min(distance(x, i, x, j) for i, j in PAIRS)

    best = min(nearest(n[1]) for n in nodes)
    for time_ in times:
        k = min(max(int(np.searchsorted(t, time_, side="right")) - 1, 0), len(nodes) - 2)
        t0, x, v, a = nodes[k]
        h = mp.mpf(time_) - t0
        if h > 0:
            best = min(best, nearest(gbs_step(x, v, a, m, h)[0]))
    return best


def spatial_extent(m, t_half, position, R):
    """(sigma3 / sigma1 of the positions about the centre of mass, largest tetrahedron volume / R^3).

    Equal spacing in time makes the ratio independent of where the integrator placed its steps.
    """
    r = position(np.linspace(0.0, t_half, PLANAR_SAMPLES)).reshape(-1, 4, 3)
    r = r - np.einsum("i,nik->nk", m / m.sum(), r)[:, None, :]
    sigma = np.linalg.svd(r.reshape(-1, 3), compute_uv=False)
    a, b, c = (r[:, k] - r[:, 0] for k in (1, 2, 3))
    volume = np.abs((a * np.cross(b, c)).sum(axis=1)).max() / 6.0
    return float(sigma[2] / sigma[0]), float(volume / R ** 3)


def interior_speed_minimum(t, velocity):
    """Smallest interior minimum of |v| / v_rms between the first and the last maximum; t ends at T/2.

    A brake orbit rests at t = 0 and T/2 only. If T is k times the true period, it also rests at
    every multiple of the true half period in between. inf: |v| has one maximum, no minimum.
    """
    s = substeps(t)
    f = np.linalg.norm(velocity(s), axis=1)
    rms = np.sqrt(np.sum((f[1:] ** 2 + f[:-1] ** 2) / 2 * np.diff(s)) / (s[-1] - s[0]))
    maxima = vf.interior_minima(-f)
    if maxima.size == 0:
        return 0.0  # never left rest: primitivity cannot be established
    inside = [i for i in vf.interior_minima(f) if maxima[0] < i < maxima[-1]]
    return min((vf.refine_minimum(lambda u: np.linalg.norm(velocity(u)), s, i) for i in inside),
               default=np.inf) / rms


# ---------------------------------------------------------------- verification

def parse_hp(orbit):
    """Returns (masses, positions, T) as mpf after checking the *_hp fields against the float fields."""
    m, y0, T = vf.parse_orbit(orbit)
    try:
        texts = [*orbit["masses_hp"], *(c for r in orbit["positions_hp"] for c in r), orbit["T_hp"]]
    except (KeyError, TypeError) as exc:
        raise ValueError(f"no high-precision fields ({exc!r}): run build/polish_dd.exe first") from exc
    if len(texts) != 17 or not all(isinstance(s, str) for s in texts):
        raise ValueError("*_hp fields must be strings: 4 masses, 4x3 positions, T")
    hp = [mp.mpf(s) for s in texts]
    if max(abs(a - mp.mpf(float(b))) for a, b in zip(hp, [*m, *y0[:12], T])) > FIELD_TOL:
        raise ValueError("float fields and *_hp fields describe different orbits")
    if np.any(y0[12:] != 0.0):
        raise ValueError("a brake orbit starts at rest: velocities must be exactly zero")
    return hp[:4], hp[4:16], hp[16]


def verify_orbit_hp(orbit):
    """Returns (report, positions at t = 0 and T/2 as float arrays)."""
    start = time.perf_counter()
    m, x0, T = parse_hp(orbit)
    v0 = [mp.mpf(0)] * 12  # parse_hp accepts nothing else: the total momentum is exactly zero
    E0 = energy(m, x0, v0)  # at rest: always negative
    M = mp.fsum(m)
    R = mp.fsum(m[i] * m[j] for i, j in PAIRS) / abs(E0)
    V = mp.sqrt(abs(E0) / M)
    com = [mp.fsum(m[i] * x0[3 * i + k] for i in range(4)) / M for k in range(3)]
    momentum = [mp.fsum(m[i] * v0[3 * i + k] for i in range(4)) for k in range(3)]
    drift, nodes = [mp.mpf(0)], [(mp.mpf(0), x0, v0, accelerations(x0, m))]

    def on_step(t, x, v, a):
        drift.append(abs((energy(m, x, v) - E0) / E0))
        nodes.append((t, x, v, a))

    (x_half, v_half), (x_T, v_T) = integrate(m, x0, v0, [T / 2, T], on_step)
    ends = np.array([[float(c) for c in x] for x in (x0, x_half)])

    t, position, velocity = curves(nodes)
    half = next(k for k, n in enumerate(nodes) if n[0] == T / 2)
    ratio, volume = spatial_extent(np.array([float(c) for c in m]), t[half], position, float(R))
    slowest = interior_speed_minimum(t[:half + 1], velocity)
    report = {
        "name": str(orbit.get("name", "")), "status": "INVALID",
        "T": float(T), "T_star": float(T * abs(E0) ** 1.5), "T_inv": float(T * V / R),
        "energy": float(E0),
        "closure_pos_err_hp": float(max_norm([a - b for a, b in zip(x_T, x0)]) / R),
        "closure_vel_err_hp": float(max_norm(v_T) / V),
        "brake_err_hp": float(max_norm(v_half) / V),
        "energy_rel_drift_hp": float(max(drift)),
        "com_err_hp": float(mp.sqrt(mp.fsum(c * c for c in com))),
        "initial_momentum_hp": float(mp.sqrt(mp.fsum(c * c for c in momentum))),
        "d_min_norm": float(min_distance_hp(m, nodes, t, position) / R),
        "planar_ratio": ratio, "max_tetra_volume_norm": volume,
        "is_3d_spatial": ratio > PLANAR_TOL and volume > VOLUME_TOL,
        "min_interior_speed": slowest if np.isfinite(slowest) else None,  # in units of v_rms
        "primitive_period": bool(slowest > STOP_TOL),
        "gbs_steps": len(nodes) - 1,
    }
    report["VALID_3D_BRAKE_HP"] = bool(
        report["closure_pos_err_hp"] < POS_TOL and report["closure_vel_err_hp"] < VEL_TOL
        and report["brake_err_hp"] < BRAKE_TOL and report["energy_rel_drift_hp"] < ENERGY_TOL
        and report["com_err_hp"] < COM_TOL and report["initial_momentum_hp"] == 0.0
        and report["d_min_norm"] > DMIN_TOL and report["is_3d_spatial"] and report["primitive_period"])
    if report["VALID_3D_BRAKE_HP"]:
        report["status"] = "VALID_3D_BRAKE_HP"
    report["wall_s"] = time.perf_counter() - start
    return report, ends


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("orbit", help="orbit JSON file written by polish_dd.exe")
    args = ap.parse_args(argv)
    try:
        report, _ = verify_orbit_hp(json.loads(Path(args.orbit).read_text(encoding="utf-8-sig")))
    except (OSError, ValueError) as exc:
        print(f"INVALID: {exc}", file=sys.stderr)
        return 2
    vf.print_report(report)
    return 0 if report["VALID_3D_BRAKE_HP"] else 1


if __name__ == "__main__":
    sys.exit(main())
