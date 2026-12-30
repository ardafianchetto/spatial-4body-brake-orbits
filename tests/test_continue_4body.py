"""Tests for src/continue_4body.cpp: 24D physics, symmetry breaking, independent verification.

Run: python tests/test_continue_4body.py

The seed is c2_m1_005, not c2_m1_004: on the linear path (1,1,1,1) -> (1,0.9,0.8,0.7) the branch
of c2_m1_004 folds back at s = 0.75814 (stored labels) or s = 0.7485 (bodies 2 and 3 swapped).
The seed masses are equal, so --seed-order relabels the same orbit; it only selects the mass path.
"""
import json
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import stability as st  # noqa: E402
import verify as vf  # noqa: E402

EXE = ROOT / "build" / "continue_4body.exe"
ORBITS = ROOT / "catalog" / "m1" / "orbits"
SEED = ORBITS / "c2_m1_005.json"
OUT = ROOT / "solutions" / "asym_m005_10_09_08_07.json"
BRANCH = OUT.with_name(OUT.stem + "_branch.csv")
HTML = ROOT / "solutions" / "asym_first.html"
TARGET = [1.0, 0.9, 0.8, 0.7]


def test_1_selftest_against_scipy():
    text = subprocess.run([str(EXE), "--selftest"], capture_output=True, text=True, check=True).stdout
    got = {tag: np.array(v, float) for tag, *v in map(str.split, text.splitlines())}
    m, y0, y = got["MASSES"], got["INITIAL"], got["STATE"]
    assert m.tolist() == TARGET
    tolerances = vf.RTOL, vf.ATOL
    try:
        vf.ATOL = 1e-16  # reference integration only; the judge below uses its own values
        ref = vf.integrate(m, y0, 1.5).y[:, -1]
    finally:
        vf.RTOL, vf.ATOL = tolerances
    dpos, dvel = np.abs(y - ref)[:12].max(), np.abs(y - ref)[12:].max()
    E0 = vf.energy(m, y0)
    drift = abs((vf.energy(m, y) - E0) / E0)
    print(f"    max|dpos| = {dpos:.3e}  max|dvel| = {dvel:.3e}")
    print(f"    |dE/E|    = {drift:.3e} (Python)  {got['DRIFT'][0]:.3e} (C++)")
    assert dpos < 1e-12 and dvel < 1e-12
    assert drift < 1e-13 and got["DRIFT"][0] < 1e-13


def test_2_symmetry_breaking():
    for path in (OUT, BRANCH, HTML):
        path.unlink(missing_ok=True)  # test 3 must not see results of an older run
    run = subprocess.run([str(EXE), "--input", str(SEED), "--target-masses", "1.0,0.9,0.8,0.7",
                          "--seed-order", "1,4,3,2", "--out", str(OUT), "--branch-csv", str(BRANCH)],
                         capture_output=True, text=True)
    print("    " + "\n    ".join((run.stdout + run.stderr).splitlines()))
    assert run.returncode == 0
    orbit = json.loads(OUT.read_text(encoding="utf-8"))
    meta = orbit["metadata"]
    assert orbit["masses"] == TARGET == meta["target_masses"]
    assert meta["seed_orbit"] == SEED.stem and meta["brake_err"] < 1e-12
    branch = np.genfromtxt(BRANCH, delimiter=",", names=True)
    assert len(branch) == meta["steps"] + 1
    assert branch["s"][0] == 0.0 and branch["s"][-1] == 1.0
    assert (branch["brake_err"] < 1e-11).all()
    steps = int(re.search(r"steps=(\d+)", run.stdout).group(1))
    assert steps == meta["steps"]


def test_3_judge_floquet_html():
    orbit = json.loads(OUT.read_text(encoding="utf-8"))
    report, sol = vf.verify_orbit(orbit)
    print("  verify.py")
    vf.print_report(report)
    assert report["VALID_3D_BRAKE"] is True
    vf.generate_html(HTML, orbit["masses"], sol, report["name"], report["VALID_PERIODIC"])
    assert HTML.stat().st_size > 100_000

    new = st.analyze_orbit(orbit)
    print("  stability.py")
    vf.print_report({k: v for k, v in new.items() if k != "eigenvalues"})
    for name in ("c2_m1_004", SEED.stem):
        old = st.analyze_orbit(json.loads((ORBITS / f"{name}.json").read_text(encoding="utf-8")))
        for key in ("max_floquet_mod", "lyapunov_dimless"):
            print(f"    {key}: {old[key]:.6g} ({name}) -> {new[key]:.6g} (ratio {new[key] / old[key]:.4g})")
    assert new["symp_rel_err"] < 1e-11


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
