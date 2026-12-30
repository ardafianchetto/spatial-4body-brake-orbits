"""Tests for verifier/stability.py and verifier/catalog.py.

Run: python tests/test_stability_catalog.py
"""
import json
import sys
import tempfile
import time
import traceback
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "verifier"), str(ROOT / "tests")]
import catalog  # noqa: E402
import stability as st  # noqa: E402
import verify as vf  # noqa: E402
from test_verifier import lagrange_square  # noqa: E402

SEED_992 = ROOT / "solutions" / "c2_m1_T32.98472687_d0.00777.json"


def load_992():
    return json.loads(SEED_992.read_text(encoding="utf-8"))


def monodromy_18_fd(m, z0, T, eps=1e-7):
    """Central differences of the nonlinear flow only; shares no code with the variational ODE."""
    S, S_inv = st.jacobi_transform(m)
    dirs = S_inv[:, st.KEEP].T
    start = np.concatenate([z0 + eps * dirs, z0 - eps * dirs])  # 36 trajectories at once
    n = len(start)

    def rhs(_t, w):
        w = w.reshape(n, 24)
        r = w[:, :12].reshape(n, 4, 3)
        out = np.empty((n, 24))
        out[:, :12] = w[:, 12:] / np.repeat(m, 3)
        d = r[:, None, :, :] - r[:, :, None, :]
        d2 = (d * d).sum(axis=3) + np.eye(4)  # the diagonal has d = 0
        out[:, 12:] = ((np.outer(m, m) / (d2 * np.sqrt(d2)))[..., None] * d).sum(axis=2).reshape(n, 12)
        return out.ravel()

    sol = solve_ivp(rhs, (0.0, T), start.ravel(), method="DOP853", rtol=2.3e-14, atol=1e-15, t_eval=[T])
    assert sol.success
    end = sol.y[:, -1].reshape(n, 24)
    return ((end[:18] - end[18:]) @ S.T / (2.0 * eps))[:, st.KEEP].T


def monodromy_18_fd_segmented(m, y0, T, segments=8):
    """Product of finite-difference segment maps.

    With |M_18| = 2e7 an offset of 1e-7 grows to order one over a full period, so
    differencing the whole period at once would leave the linear regime.
    """
    sol = vf.integrate(m, y0, T)
    M = np.eye(18)
    for k in range(segments):
        z = st.canonical_state(m, sol.sol(T * k / segments))
        M = monodromy_18_fd(m, z, T / segments) @ M
    return M


def polish_brake_point(m, y0, T, attempts=12):
    """Newton correction of an endpoint until verify.py accepts it (T fixed).

    The integration error in r(T/2) alone is amplified above the closure threshold.
    """
    _, Phi = st.monodromy_24(m, st.canonical_state(m, y0), T / 2)
    correction = np.linalg.pinv(Phi[12:, :12], rcond=1e-10)
    for k in range(attempts):
        orbit = {"name": "moved", "G": 1.0, "masses": m.tolist(), "T": T,
                 "positions": vf.pos(y0).tolist(), "velocities": vf.vel(y0).tolist()}
        if vf.verify_orbit(orbit)[0]["VALID_3D_BRAKE"]:
            print(f"    moved copy accepted after {k} corrections")
            return orbit
        p_half = st.canonical_state(m, vf.integrate(m, y0, T / 2).y[:, -1])[12:]
        y0 = np.r_[y0[:12] - correction @ p_half, np.zeros(12)]
    raise AssertionError("could not polish the moved endpoint")


def test_1_variational_vs_finite_difference():
    orbit = load_992()
    rep = st.analyze_orbit(orbit)
    for k, v in rep.items():
        if k != "eigenvalues":
            print(f"    {k:<18} = {v:.6e}" if isinstance(v, float) else f"    {k:<18} = {v}")
    for re, im in rep["eigenvalues"]:
        print(f"    lambda = {re:+.8e} {im:+.8e}i  |lambda| = {np.hypot(re, im):.8e}")

    m, y0, T = vf.parse_orbit(orbit)
    z0 = st.canonical_state(m, y0)
    M18 = st.monodromy_18(m, z0, T)
    fd = float(np.linalg.norm(monodromy_18_fd_segmented(m, y0, T) - M18) / np.linalg.norm(M18))
    print(f"    FD vs variational  = {fd:.6e}")
    assert rep["symp_rel_err"] < 1e-11
    assert rep["subspace_R_rel"] < 1e-8
    assert rep["subspace_L_rel"] < 1e-8
    assert rep["det_M10_err"] < 1e-4
    assert fd < 1e-5


def test_2_lagrange_square_symplectic():
    m, y0, T = vf.parse_orbit(lagrange_square())
    M18 = st.monodromy_18(m, st.canonical_state(m, y0), T)
    err, _ = st.symplectic_error(M18)
    top = float(np.abs(np.linalg.eigvals(M18)).max())
    print(f"    symp_abs_err       = {err:.6e}")
    print(f"    max |lambda|       = {top:.6e}")
    assert err < 1e-8
    assert top > 50


def test_2b_symplectic_spectrum():
    def pair(x):
        return [x, 1.0 / x]

    def quartet(r, deg):
        x = r * np.exp(1j * np.radians(deg))
        return [x, x.conjugate(), 1.0 / x, 1.0 / x.conjugate()]

    def circle(deg):
        x = np.exp(1j * np.radians(deg))
        return [x, x.conjugate()]

    # (multipliers, elliptic, hyperbolic, quartets, moduli, angles, warning expected)
    cases = {
        "mixed": (pair(50.0) + quartet(3.0, 40.0) + circle(30.0) + circle(150.0),
                  2, 1, 1, [50, 3, 3, 1, 1], [30, 150], False),
        "all elliptic": (sum((circle(d) for d in (10, 50, 90, 130, 170)), []),
                         5, 0, 0, [1] * 5, [10, 50, 90, 130, 170], False),
        "two quartets": (quartet(7.0, 100.0) + quartet(2.0, 5.0) + pair(-4.0),
                         0, 1, 2, [7, 7, 4, 2, 2], [], False),
        # Round-off splits a double real multiplier into a complex pair: still hyperbolic.
        "split double": (quartet(-49.67, 1e-7) + pair(380.0) + pair(70.0) + circle(128.0),
                         1, 4, 0, [380, 70, 49.67, 49.67, 1], [128], False),
        "parabolic": (pair(1.0) + pair(5.0) + pair(4.0) + pair(3.0) + pair(2.0),
                      1, 4, 0, [5, 4, 3, 2, 1], [], True),
        "broken symmetry": ([5.0, 5.0, 5.0, 0.2, 0.2] + [0.2] + circle(20.0) + [0.5, 0.5],
                            1, 3, 0, [5, 5, 5, 1], [20], True),
        "bad reciprocal": (pair(9.0) + pair(8.0) + pair(7.0) + pair(6.0) + [5.0, 0.3],
                           0, 5, 0, [9, 8, 7, 6, 5], [], True),
    }
    rng = np.random.default_rng(5)
    for label, (eig, ell, hyp, lox, moduli, angles, warned) in cases.items():
        got = st.symplectic_spectrum(rng.permutation(np.array(eig, complex)))
        print(f"    {label:<16} -> {got['n_elliptic_pairs']} ell, {got['n_hyperbolic_pairs']} hyp, "
              f"{got['n_loxodromic_quartets']} lox, warning: {got['spectrum_warning']}")
        assert (got["n_elliptic_pairs"], got["n_hyperbolic_pairs"], got["n_loxodromic_quartets"]) == (ell, hyp, lox)
        assert np.allclose(got["pair_moduli"], moduli, rtol=1e-9)
        assert np.allclose(got["elliptic_angles_deg"], angles, atol=1e-9)
        assert (got["spectrum_warning"] is not None) is warned

    # A real orbit with one elliptic and four hyperbolic pairs, including a double -49.67.
    orbit = json.loads((ROOT / "catalog" / "m1" / "orbits" / "c2_m1_004.json").read_text(encoding="utf-8"))
    rep = st.analyze_orbit(orbit)
    print(f"    c2_m1_004 moduli   = {rep['pair_moduli']}")
    assert (rep["n_elliptic_pairs"], rep["n_hyperbolic_pairs"], rep["n_loxodromic_quartets"]) == (1, 4, 0)
    assert len(rep["pair_moduli"]) == 5 and rep["pair_moduli"][0] == rep["max_floquet_mod"]
    assert rep["spectrum_warning"] is None and rep["pairing_error"] < 1e-6


def test_3_deduplication():
    orbit = load_992()
    m, y0, T = vf.parse_orbit(orbit)
    sol = vf.integrate(m, y0, T / 2)
    assert sol.success
    Q, _ = np.linalg.qr(np.random.default_rng(992).normal(size=(3, 3)))
    if np.linalg.det(Q) > 0:
        Q[:, 0] *= -1  # rotation + reflection
    r = vf.pos(sol.y[:, -1])[[1, 0, 2, 3]] @ Q.T
    moved = polish_brake_point(m, vf.pack(r, np.zeros((4, 3))), T)

    with tempfile.TemporaryDirectory() as tmp:
        src, out = Path(tmp) / "in", Path(tmp) / "out"
        src.mkdir()
        (src / "original.json").write_text(json.dumps(orbit), encoding="utf-8")
        (src / "moved.json").write_text(json.dumps(moved), encoding="utf-8")
        assert catalog.main([str(src), "--out", str(out), "--workers", "2", "--html-top", "1"]) == 0
        cat = json.loads((out / "catalog.json").read_text(encoding="utf-8"))
        print(f"    counts             = {cat['counts']}")
        assert cat["counts"] == {"files": 2, "unreadable": 0, "valid": 2, "unique": 1}
        assert len(cat["orbits"][0]["duplicates"]) == 1
        assert (out / "html" / "c2_m1_001.html").is_file()
        table = (out / "CATALOG.md").read_text(encoding="utf-8")
        assert "c2_m1_001" in table and "| 0/5 |" in table
        assert all(f"| {column} |" in table for column in ("T_inv", "stable_pairs", "pair_moduli"))
        assert len({line.count("|") - line.count("\\|") for line in table.splitlines() if line.startswith("|")}) == 1
        saved = json.loads((out / "orbits" / "c2_m1_001.json").read_text(encoding="utf-8"))
        kept = json.loads(Path(cat["orbits"][0]["source"]).read_text(encoding="utf-8"))
        assert saved["positions"] == kept["positions"] and saved["T"] == kept["T"]


if __name__ == "__main__":
    failed, t0 = 0, time.perf_counter()
    for name, test in [(k, v) for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]:
        print(name)
        start = time.perf_counter()
        try:
            test()
            verdict = "PASS"
        except Exception:
            traceback.print_exc()
            verdict, failed = "FAIL", failed + 1
        print(f"  {verdict} ({time.perf_counter() - start:.2f} s)")
    print(f"total {time.perf_counter() - t0:.2f} s, failed = {failed}")
    sys.exit(1 if failed else 0)
