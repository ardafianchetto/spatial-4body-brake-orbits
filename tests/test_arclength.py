"""Pseudo-arclength test: c2_m1_004 to four distinct masses in two legs.

Leg 1: (1,1,1,1) -> (1,0.9,0.8,0.7) folds at s = 0.758 and returns to s = 0 at another
       equal-mass orbit, stored as solutions/bridge_m004_s0_1.json.
Leg 2: the stored orbit, relabelled 3,2,1,4, reaches the target masses without a fold.

Run: python tests/test_arclength.py
"""
import json
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import stability as st  # noqa: E402
import verify as vf  # noqa: E402

EXE = ROOT / "build" / "continue_4body.exe"
SEED = ROOT / "catalog" / "m1" / "orbits" / "c2_m1_004.json"
SOLUTIONS = ROOT / "solutions"
BRIDGE = SOLUTIONS / "bridge_m004_s0_1.json"
OUT = SOLUTIONS / "asym_m004_10_09_08_07.json"
BRANCH = OUT.with_name(OUT.stem + "_branch.csv")
HTML = SOLUTIONS / "asym_m004.html"


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def run(seed, out, *extra):
    return subprocess.run([str(EXE), "--input", str(seed), "--target-masses", "1.0,0.9,0.8,0.7",
                           "--out", str(out), *extra], capture_output=True, text=True)


def leg_1():
    with tempfile.TemporaryDirectory() as tmp:
        out, csv = Path(tmp) / "leg1.json", Path(tmp) / "leg1.csv"
        res = run(SEED, out, "--arclength", "--max-steps", "34", "--branch-csv", str(csv))
        assert res.returncode == 1 and not out.exists()  # the target is not on this path
        s = np.genfromtxt(csv, delimiter=",", names=True)["s"]
        return res.stdout, s, load(out.with_name("leg1_s0_1.json"))


def main():
    for path in (OUT, BRANCH, HTML):
        path.unlink(missing_ok=True)
    with ThreadPoolExecutor(1) as pool:  # leg 1 runs while leg 2 is made and judged
        first = pool.submit(leg_1)
        check_leg_2()
        check_leg_1(*first.result())


def check_leg_1(text, s, found):
    print("leg 1\n" + "\n".join(x for x in text.splitlines() if not x.startswith("STEP")))
    top = int(np.argmax(s))
    assert 0.755 < s[top] < 0.75815 and (np.diff(s[:top + 1]) > 0).all() and (np.diff(s[top:]) < 0).all()
    stored = load(BRIDGE)
    assert found["masses"] == [1, 1, 1, 1] and abs(found["T_star"] - load(SEED)["T_star"]) > 0.1
    assert np.abs(np.array(found["positions"]) - stored["positions"]).max() < 1e-9


def check_leg_2():
    res = run(BRIDGE, OUT, "--seed-order", "3,2,1,4", "--branch-csv", str(BRANCH))
    assert res.returncode == 0, res.stdout + res.stderr
    print("leg 2\n" + res.stdout.splitlines()[-2])
    orbit = load(OUT)
    assert orbit["masses"] == [1.0, 0.9, 0.8, 0.7]
    report, sol = vf.verify_orbit(orbit)
    vf.print_report(report)
    assert report["VALID_3D_BRAKE"] is True
    vf.generate_html(HTML, orbit["masses"], sol, report["name"], report["VALID_PERIODIC"])
    floquet = st.analyze_orbit(orbit)
    vf.print_report({k: v for k, v in floquet.items() if k != "eigenvalues"})
    assert floquet["symp_rel_err"] < 1e-11


if __name__ == "__main__":
    start = time.perf_counter()
    main()
    print(f"PASS ({time.perf_counter() - start:.2f} s)")
