# Second audit

Date: 2026-12-30. Scope: the 55 orbits of `AUDIT_v1.md` and the 3 of `ASYMMETRY_EXTREME.md`, 58 in total.
Tool: `python verifier/audit_v2.py` (about 2.5 min); results in `solutions/audit_v2/*.json`. All five parts pass.
No limit of an existing judge was changed.

## 1. T_inv is scale invariant

`T_inv = T V / R = T |E|^(3/2) / (sqrt(M) * sum_{i<j} m_i m_j)`, with `V = sqrt(|E| / M)`, `R = sum m_i m_j / |E|`.

| scaling | T | E | R | V | T_inv | T* = T abs(E)^(3/2) |
|---|---|---|---|---|---|---|
| r -> a r | a^(3/2) | a^-1 | a | a^(-1/2) | 1 | 1 |
| m -> b m | b^(-1/2) | b^2 | 1 | b^(1/2) | 1 | b^(5/2) |

Numerical test on `asym_m005_s2p5` (4:1). Every scaled orbit was integrated again and is `VALID_3D_BRAKE_HP`.

| a | b | closure_hp | T_inv | T* / T*(1, 1) |
|---|---|---|---|---|
| 1 | 1 | 1.76e-27 | 3.1757236831988691 | 1 |
| 2.7 | 1 | 1.78e-27 | 3.1757236831988691 | 1 |
| 1 | 3.5 | 1.75e-27 | 3.1757236831988691 | 22.9176515 |
| 2.7 | 3.5 | 1.76e-27 | 3.1757236831988691 | 22.9176515 |

T_inv agrees to 45 digits. 22.9176515 = 3.5^(5/2).

Use of the two names in the data files:
- JSON: 349 values of `T_star` and 117 of `T_inv` in 241 files match their formulas to 4.4e-16.
- CSV: 872 rows in 14 files match exactly.
- Markdown: 281 cells in `T*` and `T_inv` columns match the certified values to the printed digits.
- The number in the 46 orbit names of the form `T..._d...` is T*, to 4.9e-9.

**Finding: `lyapunov_dimless` is not mass invariant.** `stability.py` divides ln(max_mod) by T*, which scales as b^(5/2). The value may be compared between orbits with equal masses only. `CATALOG.md` (m = 1) is not affected. Example, `asym_m005` (1.43:1) to `asym_m005_s2p5` (4:1): `lyapunov_dimless` grows by a factor 3.57, the invariant ln(max_mod) / T_inv by 1.55. The code was left unchanged.

## 2. Monodromy with a second engine

`monodromy_dd.exe` integrates the variational equations with Taylor series in double-double arithmetic. Here `M_10` comes from central differences (delta = 1e-20) of the plain orbit flow, computed by the Stoermer-GBS integrator of `verify_hp.py` in 55 digits: 20 full periods per orbit, no variational equation, no C++.

| orbit | pair types (elliptic / hyperbolic / quartet) | largest rel. eigenvalue difference | rel. difference of M_10 | rel_symp_err of M_10 (mpmath) |
|---|---|---|---|---|
| c2_m1_004 | 1 / 4 / 0 | 6.5e-25 | 1.0e-27 | 4.6e-30 |
| asym_m005_s2p5 (branch B, 4:1) | 1 / 4 / 0 | 4.7e-22 | 1.4e-27 | 1.3e-29 |
| c2_m1_T43.39610660_d0.04693 | 0 / 3 / 1 | 1.6e-25 | 2.6e-28 | 1.3e-31 |

- Limit 1e-12. All 10 multipliers are compared as complex numbers, so the angle of an elliptic pair is included. Pair types agree in all three orbits.
- The double multiplier -49.670372264 of `c2_m1_004` and the quartet of T43.39611 are reproduced.
- Shared by both computations: the initial data, the basis Q of the 10D reduction and the eigenvalue solver. This part tests the integration, not the reduction.

## 3. Conservation laws and the T/2 start

Largest values over all accepted integration nodes of [0, T], 58 orbits, 50 digits:

| quantity | worst value | orbit | scaled | orbit |
|---|---|---|---|---|
| abs(E(t) - E(0)) / abs(E(0)) | 4.86e-31 | c2_m1_T32.89681623_d0.00254 | same | same |
| abs(L(t)) | 5.39e-36 | c2_m1_T36.53031067_d0.00174 | 7.75e-37 (L / (M R V)) | c2_m1_T40.40357594_d0.01232 |
| abs(COM(t)) | 1.50e-32 | asym_m004_10_09_08_07 | 9.96e-33 (COM / R) | c2_m1_T43.39610660_d0.04693 |

The energy drifts are identical to those stored in the two `certified.json` files.

Multipliers from t = 0 against t = T/2, now as complex numbers. `AUDIT_v1.md` compared moduli only, which cannot see an error in the angle of an elliptic pair.

| orbit | T/2 point | largest rel. eigenvalue difference | rel_symp_err (T/2) |
|---|---|---|---|
| c2_m1_T52.11948913_d0.00220 | not polished | 1.23e-18 | 4.8e-27 |
| asym_T55_s2p5 (branch C, 4:1) | not polished | 7.75e-21 | 1.3e-27 |
| worst of all 58: c2_m1_T36.53031067_d0.00174 | polished | 3.18e-15 | 3.0e-33 |

These two are the only orbits whose T/2 point misses the 1e-26 limit of `polish_dd.exe`. Their spectra are not affected. Pair types agree and there is no warning in all 58 orbits.

## 4. The closest pair consists of two isolated orbits

| | c2_m1_T35.17851931_d0.00850 | c2_m1_T35.19181920_d0.02996 |
|---|---|---|
| T_inv | 2.9315432760670528 | 2.9326515996526266 |
| d_min_norm | 0.0084995 | 0.0299599 |
| planar_ratio | 0.5607 | 0.4985 |
| closure_hp | 5.6e-27 | 7.3e-27 |
| pair types | 0 / 5 / 0 | 0 / 5 / 0 |
| pair moduli | 837812.697, 56569.6593, 1105.79589, 944.531286, 26.5363719 | 1690005.91, 454670.881, 1217.79929, 29.5896495, 24.6033964 |
| smallest abs(lambda - 1) | 0.9623 | 0.9662 |

- Relative T_inv difference 3.78e-4, about 22 orders of magnitude above the closure errors. The closest approaches differ by a factor 3.5.
- The shape distance 0.0105 occurs for one of the four combinations of brake points only (T/2 against 0). The other three are 0.117, 0.229 and 0.239.
- No multiplier of the reduced 10D map equals 1. Each orbit is therefore isolated at fixed masses, energy and L = 0, up to translations and rotations: they are not two points of one continuous family at m = 1.
- A connection through a change of the masses is a different question and was not tested.

## 5. Standalone verifier

`python verify_standalone.py ORBIT.json` needs Python and mpmath only: no C++, no import from this repository, no fixed path. 235 lines, 185 of them code or docstring. It works for the 58 files in `solutions/certified/orbits` and `solutions/asymmetric_extreme/orbits`. Files without `*_hp` fields are refused with exit code 2.

It uses the method and the limits of `verify_hp.py`, so it is independent of the C++ programs and of this repository, but it is not a third judge. It reports `STANDALONE_PASS`, never `VALID_3D_BRAKE_HP`.

Test in a temporary folder outside the repository, with a Python installation that has neither numpy nor scipy and a copy of mpmath:

| input | result | position closure | velocity closure | d_min_norm |
|---|---|---|---|---|
| c2_m1_004 | STANDALONE_PASS | 1.0e-28 | 1.4e-28 | 0.010998 |
| asym_m005_s2p5 | STANDALONE_PASS | 9.5e-28 | 1.8e-27 | 0.010500 |
| c2_m1_T36.53031067_d0.00174 | STANDALONE_PASS | 1.7e-24 | 3.8e-24 | 0.001744 |
| c2_m1_004, one coordinate moved by 1e-15 | STANDALONE_FAIL | 1.5e-14 | 3.4e-14 | 0.010998 |
| c2_m1_004 with period 2T | STANDALONE_FAIL (not primitive) | 3.9e-26 | 4.6e-26 | 0.010998 |
| catalog/m1 file without `*_hp` fields | refused, exit 2 | | | |

## 6. Regression

All seven test suites pass. The 436 files that existed before this audit are byte-identical (SHA-256). New: `verifier/audit_v2.py`, `verifier/verify_standalone.py`, `solutions/audit_v2/`, this file.
