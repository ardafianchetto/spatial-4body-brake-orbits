"""v1.0 audit tests: audit_dedup.py, the 50-digit geometry of verify_hp.py, monodromy_dd.exe + stability_hp.py.

Run: python tests/test_audit_v1.py      (about 20 s, 6 processes; needs solutions/certified)
"""
import copy
import json
import sys
import tempfile
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import audit_dedup as dedup  # noqa: E402
import stability as st  # noqa: E402
import stability_hp as shp  # noqa: E402
import verify as vf  # noqa: E402
import verify_hp as hp  # noqa: E402

ORBITS = ROOT / "solutions" / "certified" / "orbits"
C2, ASYM = "c2_m1_004", "asym_m005_10_09_08_07"
ZERO = [mp.mpf(0)] * 12


def load(name):
    return json.loads((ORBITS / f"{name}.json").read_text(encoding="utf-8"))


def replaced(orbit, name, m=None, x=None, T=None):
    """Copy of an orbit with new 50-digit masses, positions or period in both kinds of fields."""
    m0, x0, T0 = hp.parse_hp(orbit)
    m, x, T = m or m0, x or x0, T or T0
    rows = [x[3 * i:3 * i + 3] for i in range(4)]
    return {"name": name, "G": 1.0, "masses": [float(c) for c in m], "T": float(T),
            "positions": [[float(c) for c in r] for r in rows], "velocities": [[0, 0, 0]] * 4,
            "masses_hp": [mp.nstr(c, 32) for c in m], "T_hp": mp.nstr(T, 32),
            "positions_hp": [[mp.nstr(c, 32) for c in r] for r in rows]}


def moved_copy(name, permutation):
    """The orbit started at T/2, permuted, rotated and reflected (det = -1), in 50 digits."""
    orbit = load(name)
    m, x, T = hp.parse_hp(orbit)
    (half, _), = hp.integrate(m, x, ZERO, [T / 2], lambda *_: None)
    Q = mp.qr(mp.matrix(np.random.default_rng(1).normal(size=(3, 3)).tolist()))[0]
    if mp.det(Q) > 0:
        Q[:, 0] = -Q[:, 0]
    assert abs(mp.det(Q) + 1) < mp.mpf("1e-45")
    y = [mp.fsum(half[3 * i + c] * Q[c, k] for c in range(3)) for i in permutation for k in range(3)]
    return replaced(orbit, f"{name}_moved", [m[i] for i in permutation], y)


def moved_records(job):
    """Pool worker. Both records come from orbit files alone: the T/2 ends are integrated here."""
    name, permutation = job
    return dedup.record_of(load(name)), dedup.record_of(moved_copy(name, permutation))


def judged_without_64bit(orbit):
    """Pool worker: verify_hp with every 64-bit integrator disabled."""
    def forbidden(*_args, **_kwargs):
        raise AssertionError("verify_hp called a 64-bit integrator")
    vf.integrate = vf.verify_orbit = vf.solve_ivp = forbidden
    return hp.verify_orbit_hp(orbit)[0]


def test_a_duplicate_under_the_full_symmetry_group():
    # c2_m1_003 has different shapes at its two brake points, c2_m1_004 has equal ones.
    jobs = [("c2_m1_003", [2, 0, 3, 1]), (C2, [1, 3, 0, 2]), (ASYM, [3, 1, 0, 2])]
    with ProcessPoolExecutor(3) as pool:
        records = list(pool.map(moved_records, jobs))
    for original, moved in records:
        d, i, j = dedup.orbit_distance(original, moved)
        wrong = dedup.shape_distance(original["orbit"]["masses"], original["ends"][0],
                                     moved["orbit"]["masses"], moved["ends"][0])
        result = dedup.audit([original, moved])
        print(f"    {original['name']}: d = {d:.3e} (t = 0 against t = 0 only: {wrong:.3e})")
        assert d < 1e-12 and i != j or original["name"] == C2 and d < 1e-12
        assert result["unique"] == 1 and result["shape_matches"][0]["kind"] == "duplicate"
    assert dedup.shape_distance([1] * 4, records[0][0]["ends"][0], [1] * 4, records[0][1]["ends"][0]) > 1e-2

    # Negative controls: another orbit, and other masses.
    assert dedup.orbit_distance(records[0][0], records[1][0])[0] > 1e-2
    assert dedup.orbit_distance(records[0][0], records[2][0])[0] == np.inf
    # A 2-fold cover: rest points at 0 and T of the simple orbit.
    simple = records[0][0]
    double = copy.deepcopy(simple)
    double.update(name="double", ends=[simple["ends"][0]] * 2)
    double["report"]["T_inv"] *= 2
    result = dedup.audit([simple, double])
    assert result["removed"] == ["double"] and result["shape_matches"][0]["kind"] == "2-fold cover"
    assert len(result["integer_period_ratios"]) == 1
    print("    2-fold cover found and removed")


def test_b_geometry_from_the_hp_nodes():
    orbit, other = load(C2), load(ASYM)
    double = replaced(orbit, "double_period", T=2 * hp.parse_hp(orbit)[2])
    with ProcessPoolExecutor(3) as pool:
        good, asym, twice = pool.map(judged_without_64bit, [orbit, other, double])
    for source, rep in ((orbit, good), (other, asym)):
        reference = vf.verify_orbit(source)[0]
        print(f"    {rep['name']}: d_min_norm = {rep['d_min_norm']:.12f} (verify.py {reference['d_min_norm']:.12f}), "
              f"planar_ratio = {rep['planar_ratio']:.6f}, slowest interior speed = {rep['min_interior_speed']}")
        assert rep["VALID_3D_BRAKE_HP"] is True and rep["primitive_period"] is True
        assert abs(rep["d_min_norm"] / reference["d_min_norm"] - 1) < 1e-6
        assert rep["planar_ratio"] > hp.PLANAR_TOL and rep["max_tetra_volume_norm"] > hp.VOLUME_TOL
        assert rep["com_err_hp"] < 1e-29 and rep["initial_momentum_hp"] == 0.0
        assert not any("64" in key for key in rep)
    # Everything but the primitive period is in order: this check alone rejects the 2T orbit.
    print(f"    2T: {twice['status']}, slowest interior speed = {twice['min_interior_speed']:.3e}")
    assert twice["VALID_3D_BRAKE_HP"] is False and twice["primitive_period"] is False
    assert twice["closure_pos_err_hp"] < hp.POS_TOL and twice["closure_vel_err_hp"] < hp.VEL_TOL
    assert twice["brake_err_hp"] < hp.BRAKE_TOL and twice["energy_rel_drift_hp"] < hp.ENERGY_TOL
    assert twice["is_3d_spatial"] and twice["d_min_norm"] > hp.DMIN_TOL


def test_c_monodromy_dd():
    with tempfile.TemporaryDirectory() as tmp, ProcessPoolExecutor(6) as pool:
        files = {name: str(ORBITS / f"{name}.json") for name in (C2, ASYM)}
        jobs = [(files[name], str(Path(tmp) / f"{name}_{half}.json"), half) for name in files for half in (False, True)]
        old = pool.map(st.analyze_orbit, [load(name) for name in files])
        reports = list(pool.map(shp.run, jobs))
        for k, (name, rep64) in enumerate(zip(files, old)):
            rep, half = reports[2 * k], reports[2 * k + 1]
            diff = max(abs(a / b - 1) for a, b in zip(rep["pair_moduli"], rep64["pair_moduli"]))
            ends = shp.relative_difference(rep, half)
            print(f"    {name}: rel_symp_err = {rep['rel_symp_err']:.2e}, abs = {rep['abs_symp_err']:.2e}, "
                  f"M_10 rel = {rep['rel_symp_err_M10']:.2e}, against stability.py {diff:.2e}, T/2 {ends:.2e}")
            for r in (rep, half):
                assert r["rel_symp_err"] < 1e-24 and r["rel_symp_err_M10"] < 1e-24
                assert r["truncation_rel"] < 1e-28 and r["spectrum_warning"] is None
            assert len(rep["pair_moduli"]) == 5 and diff < 1e-6 and ends < 1e-15
            assert all(rep[c] == rep64[c] == half[c] for c in shp.COUNTS)
            assert np.allclose(rep["elliptic_angles_deg"], rep64["elliptic_angles_deg"], atol=1e-5)

        # With unequal masses J is preserved in (q, p = m v) only, and M_10 needs its own form J_10.
        data = json.loads(Path(jobs[2][1]).read_text(encoding="utf-8"))
        M = mp.matrix([[mp.mpf(s) for s in row] for row in data["M"]])
        raw = shp.symplectic_error(M, shp.J24)[0]
        print(f"    {ASYM} in (r, v): rel_symp_err = {raw:.2e}")
        assert raw > 1e-10
        # A last-digit check: an error of 1e-20 in one entry must be seen.
        m = [mp.mpf(s) for s in data["masses_hp"]]
        M[0, 0] += mp.mpf("1e-20") * shp.norm_inf(M)
        assert shp.symplectic_error(shp.canonical(M, m), shp.J24)[0] > 1e-24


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
