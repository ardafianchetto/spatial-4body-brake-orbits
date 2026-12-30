"""Calibration tests for verifier/verify.py. Run: python tests/test_verifier.py"""
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import verify as vf  # noqa: E402


def lagrange_square():
    w = np.sqrt(0.25 + 1.0 / np.sqrt(2.0))
    r = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]]
    return {"name": "lagrange-square", "G": 1.0, "masses": [1.0] * 4, "T": float(2 * np.pi / w),
            "positions": r, "velocities": [[float(-w * y), float(w * x), 0.0] for x, y, _ in r]}


def show(report, *keys):
    for k in keys:
        v = report[k]
        print(f"    {k:<20} = {v:.6e}" if isinstance(v, float) else f"    {k:<20} = {v}")


def test_a_lagrange_square():
    rep, _ = vf.verify_orbit(lagrange_square())
    show(rep, "pos_closure_norm", "vel_closure_norm", "energy_drift", "com_drift",
         "min_pair_distance", "sigma_ratio", "VALID_PERIODIC", "is_3d_spatial", "VALID_3D_BRAKE")
    print(f"    |d_min - sqrt(2)|    = {abs(rep['min_pair_distance'] - np.sqrt(2)):.6e}")
    assert rep["pos_closure_norm"] < 1e-10
    assert rep["energy_drift"] < 1e-11
    assert abs(rep["min_pair_distance"] - np.sqrt(2)) < 1e-10
    assert rep["VALID_PERIODIC"] is True
    assert rep["is_3d_spatial"] is False
    assert rep["VALID_3D_BRAKE"] is False


def test_b_subtle_corruption():
    orbit = copy.deepcopy(lagrange_square())
    orbit["positions"][0][0] += 1e-7
    rep, _ = vf.verify_orbit(orbit)
    show(rep, "pos_closure_norm", "vel_closure_norm", "energy_drift", "VALID_PERIODIC")
    assert rep["VALID_PERIODIC"] is False


def test_c_reversibility_c2_preview():
    m = np.ones(4)
    r0 = [[1, 0, 0.8], [-1, 0, 0.8], [0.3, 0.9, -0.8], [-0.3, -0.9, -0.8]]
    y0 = vf.pack(r0, np.zeros((4, 3)))
    fwd = vf.integrate(m, y0, 1.0)
    assert fwd.success
    y1 = fwd.y[:, -1]
    back = vf.integrate(m, np.concatenate([y1[:12], -y1[12:]]), 1.0)
    assert back.success
    y2 = back.y[:, -1]

    pos_err = np.linalg.norm(vf.pos(y2) - vf.pos(y0), axis=1).max()
    vel_err = np.linalg.norm(vf.vel(y2), axis=1).max()
    c2 = np.array([-1.0, -1.0, 1.0])
    c2_err = max(np.abs(part(y1)[a] * c2 - part(y1)[b]).max()
                 for part in (vf.pos, vf.vel) for a, b in ((0, 1), (2, 3)))
    E0 = vf.energy(m, y0)
    R, _ = vf.scales(m, E0)
    y = fwd.sol(vf.time_grid(fwd.t))
    spatial, ratio, volume = vf.is_3d_spatial(y, R)
    out = ROOT / "tests" / "preview.html"
    out.unlink(missing_ok=True)
    vf.generate_html(out, m, fwd, "twisted tetrahedron, t = 0..1 (preview, not periodic)", periodic=False)

    print(f"    return pos error     = {pos_err:.6e}")
    print(f"    return vel error     = {vel_err:.6e}")
    print(f"    C2 error at t=1      = {c2_err:.6e}")
    print(f"    energy drift         = {abs(vf.energy(m, y1) - E0) / abs(E0):.6e}")
    print(f"    sigma3/sigma1        = {ratio:.6e}")
    print(f"    max volume / R^3     = {volume / R**3:.6e}")
    print(f"    is_3d_spatial        = {spatial}")
    print(f"    preview.html         = {out.stat().st_size / 1024:.0f} KiB")
    assert max(pos_err, vel_err) < 1e-10
    assert c2_err < 1e-12
    assert spatial is True


def test_d_primitive_period():
    T = 7.3
    cases = {
        "true: zeros 0, T/2": (lambda t: np.abs(np.sin(2 * np.pi * t / T)), True),
        "2T copy: zero at T/4": (lambda t: np.abs(np.sin(4 * np.pi * t / T)), False),
        "3T copy: zeros T/6, T/3": (lambda t: np.abs(np.sin(6 * np.pi * t / T)), False),
        "near miss: 1e-3 at T/4": (lambda t: np.abs(np.sin(2 * np.pi * t / T))
                                   * np.sqrt(np.cos(2 * np.pi * t / T) ** 2 + 1e-6), True),
    }
    for label, (speed, expected) in cases.items():
        got = vf.primitive_period(speed, T)
        print(f"    {label:<24} -> {got} (expected {expected})")
        assert got is expected


def test_e_unbound_is_rejected():
    orbit = lagrange_square()
    orbit["velocities"] = [[10 * c for c in v] for v in orbit["velocities"]]
    rep, sol = vf.verify_orbit(orbit)
    show(rep, "energy", "status", "reason")
    assert rep["status"] == "INVALID" and sol is None


def test_f_invariant_period():
    lam, alpha = 2.3, 0.7
    seed_992 = ROOT / "solutions" / "c2_m1_T32.98472687_d0.00777.json"
    # Not periodic, but T_inv only needs a bound orbit: covers distinct masses and v(0) = 0.
    distinct = {"name": "distinct-masses", "G": 1.0, "masses": [1.0, 0.9, 0.8, 0.7], "T": 1.0,
                "positions": [[1, 0, 0.8], [-1, 0, 0.8], [0.3, 0.9, -0.8], [-0.3, -0.9, -0.8]],
                "velocities": [[0.0] * 3] * 4}
    for orbit in (lagrange_square(), distinct, json.loads(seed_992.read_text(encoding="utf-8"))):
        scaled = dict(orbit, masses=[alpha * m for m in orbit["masses"]],
                      T=orbit["T"] * np.sqrt(lam ** 3 / alpha),  # Kepler's third law
                      positions=(lam * np.array(orbit["positions"])).tolist(),
                      velocities=(np.sqrt(alpha / lam) * np.array(orbit["velocities"])).tolist())
        a, b = vf.verify_orbit(orbit)[0], vf.verify_orbit(scaled)[0]
        diff = abs(a["T_inv"] - b["T_inv"])
        m = np.array(orbit["masses"])
        U = sum(m[i] * m[j] for i in range(4) for j in range(i + 1, 4))
        by_hand = orbit["T"] * abs(a["energy"]) ** 1.5 / (U * np.sqrt(m.sum()))
        print(f"    {orbit['name']:<28} T_inv = {a['T_inv']:.15f}  diff = {diff:.2e}  "
              f"T_star ratio = {b['T_star'] / a['T_star']:.6f}")
        assert diff < 1e-13
        assert abs(a["T_inv"] - by_hand) < 1e-13
        assert abs(b["T_star"] / a["T_star"] - alpha ** 2.5) < 1e-12  # why T_star is not enough


if __name__ == "__main__":
    failed = 0
    for name, test in [(k, v) for k, v in list(globals().items()) if k.startswith("test_")]:
        print(name)
        start = time.perf_counter()
        try:
            test()
            verdict = "PASS"
        except AssertionError:
            import traceback
            traceback.print_exc()
            verdict, failed = "FAIL", failed + 1
        print(f"  {verdict} ({time.perf_counter() - start:.2f} s)")
    sys.exit(1 if failed else 0)
