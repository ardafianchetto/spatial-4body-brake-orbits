"""Tests for src/polish_dd.cpp (double-double Taylor) and verifier/verify_hp.py (50-digit GBS).

Run: python tests/test_hp_pipeline.py      (about 20 s, 4 processes)
"""
import copy
import json
import re
import subprocess
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import verify as vf  # noqa: E402
import verify_hp as hp  # noqa: E402

EXE = ROOT / "build" / "polish_dd.exe"
SOLUTIONS = ROOT / "solutions"
OUT = SOLUTIONS / "polished"
ORBITS = ("bridge_m004_s0_1", "asym_m005_10_09_08_07")


def polish(name):
    """Polishes solutions/<name>.json; returns (orbit, stdout)."""
    out = OUT / f"{name}_hp.json"
    out.unlink(missing_ok=True)
    run = subprocess.run([str(EXE), "--input", str(SOLUTIONS / f"{name}.json"), "--out", str(out)],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stdout + run.stderr
    return json.loads(out.read_text(encoding="utf-8")), run.stdout


def report_of(orbit):
    return hp.verify_orbit_hp(orbit)[0]


def test_1_taylor_dd_against_mpmath_gbs():
    text = subprocess.run([str(EXE), "--selftest"], capture_output=True, text=True, check=True).stdout
    got = {tag: [mp.mpf(x) for x in v] for tag, *v in map(str.split, text.splitlines())}
    root, third, *zeros = got["ARITHMETIC"]
    assert abs(root - mp.sqrt(2)) < 1e-31 and abs(third - mp.mpf(1) / 3) < 1e-31
    assert max(map(abs, zeros)) < 1e-31
    m, x0, v0 = got["MASSES"], got["POSITIONS"], got["VELOCITIES"]
    assert len({str(a) for a in m}) == 4 and any(v0)

    (x, v), = hp.integrate(m, x0, v0, [mp.mpf(1)], lambda *_: None)
    dpos = float(max(abs(a - b) for a, b in zip(x, got["POSITIONS_T"])))
    dvel = float(max(abs(a - b) for a, b in zip(v, got["VELOCITIES_T"])))
    E = hp.energy(m, x, v)
    dE = float(max(abs(E - e) for e in got["ENERGY"]))
    drift = float(abs(E / hp.energy(m, x0, v0) - 1))
    print(f"    max|dpos| = {dpos:.3e}  max|dvel| = {dvel:.3e}  |dE| = {dE:.3e}")
    print(f"    energy drift: {float(got['DRIFT'][0]):.3e} (C++ dd)  {drift:.3e} (mpmath)")
    assert dpos < 1e-26 and dvel < 1e-26 and dE < 1e-27
    assert got["DRIFT"][0] < 1e-27 and drift < 1e-27


def test_2_polish_and_verify():
    polished = {name: polish(name) for name in ORBITS}
    for name, (orbit, text) in polished.items():
        print(f"    {text.splitlines()[-2]}")
        assert orbit["hp_precision_digits"] == 32 and orbit["hp_brake_err"] < 1e-26
        source = json.loads((SOLUTIONS / f"{name}.json").read_text(encoding="utf-8"))
        assert orbit["masses"] == source["masses"]
        # Still the same orbit: the correction is at the level of double rounding.
        assert abs(orbit["T"] - source["T"]) < 1e-12
        for a, b in zip(sum(orbit["positions"], []), sum(source["positions"], [])):
            assert abs(a - b) < 1e-12
        # The legacy float fields still satisfy the 64-bit reader.
        vf.parse_orbit(orbit)
        for s in [*orbit["masses_hp"], orbit["T_hp"], *sum(orbit["positions_hp"], [])]:
            assert isinstance(s, str) and len(re.sub(r"e.*|[-.]", "", s).lstrip("0")) in (0, 32)
    assert polished[ORBITS[1]][0]["masses_hp"][1].rstrip("0") == "0.9"

    # Negative controls: errors far below double precision must be caught.
    moved, late = (copy.deepcopy(polished[ORBITS[0]][0]) for _ in range(2))
    moved["positions_hp"][2][0] = mp.nstr(mp.mpf(moved["positions_hp"][2][0]) + mp.mpf("1e-19"), 32)
    late["T_hp"] = mp.nstr(mp.mpf(late["T_hp"]) + mp.mpf("1e-19"), 32)
    jobs = [polished[ORBITS[0]][0], polished[ORBITS[1]][0], moved, late]
    with ProcessPoolExecutor(4) as pool:
        good, asym, moved_rep, late_rep = pool.map(report_of, jobs)
    for rep in (good, asym):
        vf.print_report(rep)
        assert rep["VALID_3D_BRAKE_HP"] is True
        assert max(rep["closure_pos_err_hp"], rep["closure_vel_err_hp"]) < 1e-20
    for label, rep in (("position + 1e-19", moved_rep), ("T + 1e-19", late_rep)):
        print(f"    {label}: {rep['status']}, brake_err = {rep['brake_err_hp']:.2e}, "
              f"closure_vel = {rep['closure_vel_err_hp']:.2e}")
        assert rep["VALID_3D_BRAKE_HP"] is False


def test_3_bad_input():
    orbit = json.loads((OUT / f"{ORBITS[0]}_hp.json").read_text(encoding="utf-8"))
    truncated = dict(orbit, T_hp=float(orbit["T_hp"]))
    other = dict(orbit, T_hp="4.3")
    plain = {k: v for k, v in orbit.items() if not k.endswith("_hp")}
    moving = dict(orbit, velocities=[[0, 0, 0]] * 3 + [[0, 0, 1e-300]])
    for bad in (truncated, other, plain, moving):
        try:
            hp.parse_hp(bad)
        except ValueError as exc:
            print(f"    rejected: {exc}")
        else:
            raise AssertionError("accepted a bad input")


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
