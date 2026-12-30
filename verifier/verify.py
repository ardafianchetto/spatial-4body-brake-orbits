"""Independent verifier for periodic / brake orbits of the 3D Newtonian 4-body problem (G = 1).

Integrates the raw 24 first-order ODEs with DOP853. No symmetry is assumed or exploited anywhere.

CLI:  python verifier/verify.py <orbit.json> [--html output.html]
Exit: 0 = VALID_3D_BRAKE, 1 = verified but not a valid 3D brake orbit, 2 = unusable input.
"""
import argparse
import html
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

RTOL, ATOL = 2.3e-14, 1e-14
I, J = np.triu_indices(4, 1)  # the 6 pairs

POS_TOL = VEL_TOL = BRAKE_TOL = 1e-10
ENERGY_TOL = 1e-11
DMIN_TOL = 1e-3
V0_TOL = 1e-12


# ---------------------------------------------------------------- physics
# State y = (r1..r4, v1..v4), 24 components. Trajectories are arrays (24, N).

def pack(positions, velocities):
    return np.concatenate([np.ravel(positions), np.ravel(velocities)]).astype(float)


def pos(y):
    """(24,) -> (4,3);  (24,N) -> (4,3,N)."""
    return y[:12].reshape((4, 3) + y.shape[1:])


def vel(y):
    return y[12:].reshape((4, 3) + y.shape[1:])


def pair_distances(y):
    r = pos(y)
    return np.linalg.norm(r[J] - r[I], axis=1)


def max_speed(y):
    return np.linalg.norm(vel(y), axis=1).max(axis=0)


def energy(m, y):
    """Total energy; accepts (24,) or (24,N)."""
    kinetic = 0.5 * np.tensordot(m, (vel(y) ** 2).sum(axis=1), axes=1)
    with np.errstate(divide="ignore"):
        potential = -np.tensordot(m[I] * m[J], 1.0 / pair_distances(y), axes=1)
    return kinetic + potential


def integrate(m, y0, T):
    """Raw 24D Newtonian integration on [0, T] with dense output."""
    m = np.asarray(m, float)
    k = np.arange(6)
    A = np.zeros((4, 6))  # pair vector (r_j - r_i)/d^3 -> accelerations
    A[I, k] = m[J]
    A[J, k] = -m[I]

    def rhs(_t, y):
        r = y[:12].reshape(4, 3)
        d = r[J] - r[I]
        d2 = (d * d).sum(axis=1)
        out = np.empty(24)
        out[:12] = y[12:]
        out[12:] = (A @ (d / (d2 * np.sqrt(d2))[:, None])).ravel()
        return out

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        return solve_ivp(rhs, (0.0, T), y0, method="DOP853",
                         rtol=RTOL, atol=ATOL, dense_output=True)


def scales(m, E):
    """Characteristic length and speed of a bound system."""
    return (m[I] * m[J]).sum() / abs(E), np.sqrt(abs(E) / m.sum())


def invariant_period(m, E, T):
    """T / t_char = T |E|^(3/2) / (sum_{i<j} m_i m_j * sqrt(M)).

    Unlike T_star = T |E|^(3/2), which scales as alpha^(5/2) under m -> alpha m, this is
    invariant under both r -> lambda r and m -> alpha m. For four unit masses it is T_star / 12.
    """
    R, V = scales(m, E)
    return float(T * V / R)


# ---------------------------------------------------------------- metrics

def time_grid(ts, uniform=4001, per_step=8):
    """All solver steps, each subdivided, merged with a uniform grid.

    Subdividing the adaptive steps keeps close encounters resolved at any T.
    """
    sub = ts[:-1, None] + np.diff(ts)[:, None] * np.arange(per_step) / per_step
    return np.unique(np.concatenate([sub.ravel(), ts, np.linspace(ts[0], ts[-1], uniform)]))


def interior_minima(f):
    return np.flatnonzero((f[1:-1] <= f[:-2]) & (f[1:-1] <= f[2:])) + 1


def refine_minimum(func, t, i):
    """Bounded minimisation of func on the bracket [t[i-1], t[i+1]].

    Uses the offset from t[i] as variable: the 'bounded' method has a tolerance
    floor of sqrt(eps)*|x|, too coarse for V-shaped speed minima at large t.
    """
    lo, hi = t[i - 1] - t[i], t[i + 1] - t[i]
    res = minimize_scalar(lambda s: float(func(t[i] + s)), bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-12 * (hi - lo), "maxiter": 200})
    return float(res.fun)


def min_pair_distance(sol, t, y):
    d = pair_distances(y).min(axis=0)
    best = float(d.min())
    minima = interior_minima(d)
    for i in minima[np.argsort(d[minima])][:3]:
        best = min(best, refine_minimum(lambda s: pair_distances(sol.sol(s)).min(), t, i))
    return best


def primitive_period(speed, T, t=None):
    """False if the normalised speed profile has an extra zero inside (0, 0.495 T).

    speed: vectorised callable, max_i |v_i(t)| / v_char.
    A brake orbit of period T stops only at 0 and T/2, so an earlier stop means T
    is a multiple of the true period. Only informative for brake orbits.
    Every interior minimum is refined, not just those already below 0.05 on the
    grid, so a coarse grid cannot hide a sharp V-shaped zero.
    """
    if t is None:
        t = np.linspace(0.0, T, 4001)
    t = t[(t > 0.0) & (t < 0.495 * T)]
    f = speed(t)
    moving = np.flatnonzero(f > 0.01)
    if moving.size == 0:
        return False  # never left rest: primitivity cannot be established
    start = moving[0]
    return not any(refine_minimum(speed, t, i) < 1e-6
                   for i in interior_minima(f) if i > start)


def is_3d_spatial(y, R_char):
    """Returns (flag, sigma3/sigma1, max tetrahedron volume)."""
    r = pos(y)
    pts = r.transpose(0, 2, 1).reshape(-1, 3)
    s = np.linalg.svd(pts - pts.mean(axis=0), compute_uv=False)
    a, b, c = (r[k] - r[0] for k in (1, 2, 3))
    volume = float(np.abs((a * np.cross(b, c, axis=0)).sum(axis=0)).max() / 6.0)
    ratio = float(s[2] / s[0])
    return bool(ratio > 1e-3 and volume > 1e-4 * R_char ** 3), ratio, volume


# ---------------------------------------------------------------- verification

def parse_orbit(orbit):
    """Validate the schema; extra keys are ignored. Returns (m, y0, T)."""
    try:
        m = np.array(orbit["masses"], float)
        r = np.array(orbit["positions"], float)
        v = np.array(orbit["velocities"], float)
        T, G = float(orbit["T"]), float(orbit.get("G", 1.0))
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        raise ValueError(f"malformed orbit: {exc!r}") from exc
    if m.shape != (4,) or r.shape != (4, 3) or v.shape != (4, 3):
        raise ValueError("need 4 masses, 4x3 positions and 4x3 velocities")
    if not all(np.isfinite(a).all() for a in (m, r, v, T)):
        raise ValueError("non-finite value in orbit")
    if (m <= 0).any() or T <= 0:
        raise ValueError("masses and T must be positive")
    if G != 1.0:
        raise ValueError("only G = 1 is supported")
    return m, pack(r, v), T


def verify_orbit(orbit):
    """Returns (report dict, solve_ivp solution or None)."""
    m, y0, T = parse_orbit(orbit)
    E0 = float(energy(m, y0))
    report = {"name": str(orbit.get("name", "")), "status": "INVALID", "reason": None,
              "energy": E0, "VALID_PERIODIC": False, "VALID_3D_BRAKE": False}

    if not np.isfinite(E0):
        report["reason"] = "coincident bodies at t=0"
        return report, None
    if E0 >= 0:
        report["reason"] = "unbound: E = K + U >= 0"
        return report, None

    sol = integrate(m, y0, T)
    if not sol.success or not np.isfinite(sol.y[:, -1]).all():
        report["reason"] = f"integration stopped at t={sol.t[-1]:.17g}: {sol.message}"
        return report, None

    R, V = scales(m, E0)
    yT = sol.y[:, -1]
    t = time_grid(sol.t)
    y = sol.sol(t)
    M = m.sum()

    def closure(part):
        return float(np.linalg.norm(part(yT) - part(y0), axis=1).max())

    com = m @ pos(y0) / M
    L = (m[:, None] * np.cross(pos(y0) - com, vel(y0))).sum(axis=0)
    dmin = min_pair_distance(sol, t, y)
    spatial, ratio, volume = is_3d_spatial(y, R)

    report.update(
        T=T, T_star=T * abs(E0) ** 1.5, T_inv=invariant_period(m, E0, T), R_char=float(R), v_char=float(V),
        pos_closure_norm=closure(pos) / R,
        vel_closure_norm=closure(vel) / V,
        brake_error_norm=float(max_speed(sol.sol(T / 2)) / V),
        initial_speed_norm=float(max_speed(y0) / V),
        energy_drift=float(abs(energy(m, yT) - E0) / abs(E0)),
        com_drift=float(np.linalg.norm(m @ pos(yT) / M - com) / R),
        angular_momentum_norm=float(np.linalg.norm(L) / (M * R * V)),
        min_pair_distance=dmin, d_min_norm=dmin / R,
        primitive_period=primitive_period(lambda s: max_speed(sol.sol(s)) / V, T, t),
        is_3d_spatial=spatial, sigma_ratio=ratio, max_tetra_volume=volume,
        solver_steps=len(sol.t) - 1,
    )
    report["VALID_PERIODIC"] = bool(
        report["pos_closure_norm"] < POS_TOL and report["vel_closure_norm"] < VEL_TOL
        and report["energy_drift"] < ENERGY_TOL and report["d_min_norm"] > DMIN_TOL)
    report["VALID_3D_BRAKE"] = bool(
        report["VALID_PERIODIC"] and report["initial_speed_norm"] < V0_TOL
        and report["brake_error_norm"] < BRAKE_TOL
        and report["primitive_period"] and report["is_3d_spatial"])
    if report["VALID_3D_BRAKE"]:
        report["status"] = "VALID_3D_BRAKE"
    elif report["VALID_PERIODIC"]:
        report["status"] = "VALID_PERIODIC"
    else:
        report["reason"] = "periodicity thresholds not met"
    return report, sol


# ---------------------------------------------------------------- HTML viewer

def generate_html(path, masses, sol, name="orbit", periodic=True):
    """Write a single-file Three.js animation of a dense solve_ivp solution.

    periodic=False: trails do not wrap from t=T back to t=0.
    """
    m = np.asarray(masses, float)
    T = float(sol.t[-1])
    t = time_grid(sol.t, uniform=1001, per_step=min(4, max(1, 4000 // len(sol.t))))
    y = sol.sol(t)
    E0 = float(energy(m, sol.y[:, 0]))

    def nums(a):
        return [float(f"{x:.9g}") for x in np.ravel(a)]

    data = {
        "name": name, "masses": m.tolist(), "T": T, "Tstar": T * abs(E0) ** 1.5,
        "periodic": bool(periodic),
        "t": t.tolist(),
        "p": nums(y[:12].T), "v": nums(y[12:].T),
        "dE": nums(np.abs(energy(m, y) - E0) / abs(E0)),
    }
    blob = json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")
    template = (Path(__file__).parent / "viewer_template.html").read_text(encoding="utf-8")
    page = template.replace("__TITLE__", html.escape(name)).replace("__DATA__", blob)
    Path(path).write_text(page, encoding="utf-8")


# ---------------------------------------------------------------- CLI

def print_report(report):
    for key, value in report.items():
        if value is not None:
            print(f"{key:>22} : {value:.17g}" if isinstance(value, float) else f"{key:>22} : {value}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("orbit", help="orbit JSON file")
    ap.add_argument("--html", metavar="OUT", help="write an interactive 3D animation")
    args = ap.parse_args(argv)
    try:
        orbit = json.loads(Path(args.orbit).read_text(encoding="utf-8-sig"))
        report, sol = verify_orbit(orbit)
    except (OSError, ValueError) as exc:
        print(f"INVALID: {exc}", file=sys.stderr)
        return 2
    print_report(report)
    if args.html:
        if sol is None:
            print("HTML skipped: no complete trajectory", file=sys.stderr)
        else:
            generate_html(args.html, orbit["masses"], sol, report["name"], report["VALID_PERIODIC"])
            print(f"{'html':>22} : {args.html}")
    return 0 if report["VALID_3D_BRAKE"] else 1


if __name__ == "__main__":
    sys.exit(main())
