"""Cross-check the C++ DOPRI5 engine of search_c2 against SciPy DOP853 on Test C.

SciPy integrates the raw 24D system (no symmetry); the C++ side integrates the
reduced 10D C2 system, so this also checks the reduction.

The integrators run at tight tolerances here: on Test C at t=2.5 DOP853 at
rtol=1e-13 is itself 2.1e-12 away from a 40-digit reference, which is above the
1e-12 pass threshold.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
import verify  # noqa: E402

EXE = ROOT / "build" / "search_c2.exe"
MASSES = np.ones(4)
R0 = np.array([(1, 0, 0.8), (-1, 0, 0.8), (0.3, 0.9, -0.8), (-0.3, -0.9, -0.8)], float)


def main():
    out = subprocess.run([str(EXE), "--selftest", "--rtol", "1e-14", "--atol", "1e-16"], capture_output=True, text=True, check=True).stdout
    states, drifts = {}, {}
    for line in out.splitlines():
        tag, t, *values = line.split()
        if tag == "STATE":
            states[float(t)] = np.array(values, float)
        else:
            drifts[float(t)] = float(values[1])
    assert sorted(states) == [1.0, 2.5]

    y0 = verify.pack(R0, np.zeros((4, 3)))
    ok = True
    verify.RTOL, verify.ATOL = 2.3e-14, 1e-16  # this process only
    for t, s in sorted(states.items()):
        sol = verify.integrate(MASSES, y0, t)
        assert sol.success
        r = verify.pos(sol.y[:, -1])
        v = verify.vel(sol.y[:, -1])
        ref = np.array([*r[0], *r[2][:2], *v[0], *v[2][:2]])
        dpos = np.abs(s[:5] - ref[:5]).max()
        dvel = np.abs(s[5:] - ref[5:]).max()
        passed = dpos < 1e-12 and dvel < 1e-12 and drifts[t] < 1e-13
        ok &= passed
        print(f"t={t}: state = {' '.join(f'{x:.17g}' for x in s)}")
        print(f"t={t}: max|dpos|={dpos:.3e} max|dvel|={dvel:.3e} "
              f"C++ |dE/E|={drifts[t]:.3e} {'PASS' if passed else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
