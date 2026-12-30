# v1.0 audit

Date: 2026-12-30. Generated from `solutions/certified/` (`certified.json`, `dedup.json`, `stability_hp.json`).

## 1. Tests

All seven suites pass: `test_verifier`, `test_search_c2`, `test_stability_catalog`, `test_continue_4body`,
`test_arclength`, `test_hp_pipeline`, `test_audit_v1`. `verify.py`, `stability.py`, `catalog.py` and the six older
test files are byte-identical to their state before the audit.

## 2. Coverage and 50-digit verification

- 55 of 55 orbits (53 with m = 1, 2 with masses 1, 0.9, 0.8, 0.7) are polished to 32 digits and `VALID_3D_BRAKE_HP`.
- largest |COM|: 1.500e-32 (`asym_m004_10_09_08_07`), limit 1e-29; initial momentum exactly 0 in all of them
- largest closure_pos_err_hp: 1.690e-24 (`c2_m1_T36.53031067_d0.00174`)
- largest closure_vel_err_hp: 3.794e-24 (`c2_m1_T36.53031067_d0.00174`)
- largest brake_err_hp: 1.521e-27 (`c2_m1_T52.11948913_d0.00220`)
- largest energy drift: 4.856e-31 (`c2_m1_T32.89681623_d0.00254`)
- smallest d_min_norm: 0.0010502017 (`c2_m1_T46.05903211_d0.00105`)
- smallest planar_ratio: 0.125862 (`c2_m1_T40.40357594_d0.01232`)
- smallest interior speed minimum: 0.3513 v_rms, limit 1e-3 (2 orbits have no interior minimum)

`asym_m004`: brake_err_hp 1.072e-29, closure_pos_err_hp 2.054e-28, closure_vel_err_hp 2.687e-28, |COM| 1.500e-32

Changes of the judge `verify_hp.py`:
- It no longer calls a 64-bit integrator. d_min, planar_ratio and the primitive period come from cubic Hermite curves through the 50-digit nodes. The final d_min is evaluated again with one 50-digit step.
- `TRACK_TOL` (64-bit against 50-digit trajectory) and the fields `track_err_64bit`, `VALID_3D_BRAKE_64BIT` are gone: nothing is taken from the 64-bit trajectory any more.
- New conditions: |COM| < 1e-29, initial momentum 0, interior speed minima > 1e-3 v_rms. The tetrahedron volume condition of verify.py is kept.
- planar_ratio is sampled equally in time and is not comparable with `sigma_ratio` of verify.py, which clusters samples at close encounters.

## 3. Duplicates and multiple covers, S4 x O(3) x {0, T/2}

- pairs: 1485, comparable 1379; the other 106 combine m = 1 with unequal masses and have no admissible permutation
- shape matches (d < 1e-5): 0; removed: 0; unique: 55
- period ratios within 1e-3 of 2, 3, 4: 0. T_inv spans 2.741401 to 4.615505, ratio 1.6836, so this check cannot fire inside this catalogue.
- 9 orbits have the same shape at both of their own brake points: c2_m1_001, c2_m1_004, c2_m1_005, c2_m1_T35.43691791_d0.05649, c2_m1_T35.91737845_d0.00737, c2_m1_T38.91237741_d0.09344, c2_m1_T36.53709162_d0.05213, c2_m1_T36.68666655_d0.02776, c2_m1_T43.39610660_d0.04693. This is a symmetry of the orbit, not a duplicate.

Closest distinct pairs:

| a | b | distance | T_inv ratio |
|---|---|---|---|
| c2_m1_T35.17851931_d0.00850 | c2_m1_T35.19181920_d0.02996 | 0.010499 | 1.000378 |
| c2_m1_T39.05357279_d0.01557 | c2_m1_T41.43914816_d0.00945 | 0.010792 | 1.061085 |
| c2_m1_T37.07944786_d0.00411 | c2_m1_T37.30722909_d0.00576 | 0.011063 | 1.006143 |
| c2_m1_T33.45913386_d0.00886 | c2_m1_T33.70933146_d0.01921 | 0.015174 | 1.007478 |
| c2_m1_T32.94873067_d0.01108 | c2_m1_T33.57938806_d0.00660 | 0.016330 | 1.019141 |

T43.39557 against T43.39611:

| | T43.39557 | T43.39611 |
|---|---|---|
| T_inv | 3.616297739788 | 3.616342216421 |
| d_min_norm | 0.04418600 | 0.04692771 |
| same shape at 0 and T/2 | False | True |
| pair moduli | 2039, 55.5721, 24.7208, 5.74841, 5.60949 | 2272.68, 59.2319, 59.2319, 25.5632, 2.90111 |
| pair types | 0 elliptic, 5 hyperbolic, 0 quartet | 0 elliptic, 3 hyperbolic, 1 quartet |

T_inv difference 4.447663e-05, Procrustes distance 0.031543: two distinct orbits.

### Orbits are not families (added after the audit)

The 55 orbits are distinct, but they belong to at most 51 families under continuation in the masses. Known connections:

- `c2_m1_004`, `bridge_m004_s0_1`, `asym_m004_10_09_08_07`: one family, joined through a fold (`tests/test_arclength.py`)
- `c2_m1_005`, `c2_m1_T41.43914816_d0.00945`, `asym_m005_10_09_08_07`: one family, joined through a fold (`ASYMMETRY_EXTREME.md`, section 5)

51 is an upper bound: the other orbits were not tested for connections. Do not call the 55 orbits independent families.

## 4. Floquet multipliers

- spectrum warnings: 0 from t = 0, 0 from t = T/2 (all 55 orbits repeated). The 64-bit survey had 22 orbits with a warning at one end or both.
- largest rel_symp_err: 1.183e-29 (`c2_m1_006`), limit 1e-24; absolute, information only: 1.185e-14 (`c2_m1_T36.53031067_d0.00174`)
- largest rel_symp_err of M_10 with J_10 = Q^T J Q: 1.364e-27 (`c2_m1_T39.29142724_d0.00345`), limit 1e-24
- largest invariance error of the trivial directions: 3.496e-24 (`c2_m1_T36.53031067_d0.00174`), limit 1e-20
- largest |lambda lambda' - 1|: 4.415e-16 (`c2_m1_T37.30722909_d0.00576`), limit 1e-10
- largest truncation error per step: 6.572e-33 (`c2_m1_T52.11948913_d0.00220`), limit 1e-28
- largest difference from stability.py: 7.140e-07 (`c2_m1_T52.11948913_d0.00220`); pair types differ in 0 orbits
- stable_pairs, quartets and max_mod (6 digits) of the 53 orbits in the old STABILITY.md: no change
- 1/5 elliptic: 15, 0/5: 40; smallest max_mod 380.899523 (`c2_m1_004`)

t = 0 against t = T/2, largest relative difference of the 10 moduli:

| orbit | max_mod | difference | rel_symp_err (T/2) |
|---|---|---|---|
| c2_m1_T36.53031067_d0.00174 | 5.0106876e+08 | 3.18e-15 | 3.0e-33 |
| c2_m1_T37.30722909_d0.00576 | 4.7167376e+08 | 1.61e-16 | 1.7e-33 |
| c2_m1_004 | 380.89952 | 8.62e-25 | 3.1e-30 |

Largest over all orbits: 3.18e-15 (`c2_m1_T36.53031067_d0.00174`).

Limits of this check:
- `c2_m1_004` and the other orbits with equal brake shapes repeat a rotated copy of the same computation, so for them it is weak evidence.
- The raw point at T/2 carries an integration error near 1e-30 to 1e-29. Started from it, 4 orbits missed the invariance or M_10 limit. The point is therefore polished with `polish_dd.exe` first. For `c2_m1_T52.11948913_d0.00220` polishing stops at brake_err 1.28e-26, above the 1e-26 limit; the raw point is used there and passes every check.

## 5. All orbits

| orbit | T_inv | d_min_norm | planar_ratio | brake_err_hp | closure_hp | stable_pairs | max_mod | rel_symp_err |
|---|---|---|---|---|---|---|---|---|
| c2_m1_T32.89681623_d0.00254 | 2.74140135 | 0.002543 | 0.7752 | 4.8e-29 | 8.8e-25 | 0/5 | 2.51727e+08 | 5.3e-33 |
| c2_m1_T32.94873067_d0.01108 | 2.74572756 | 0.011079 | 0.7698 | 3.1e-29 | 2.3e-25 | 0/5 | 5.12545e+07 | 4.8e-33 |
| c2_m1_001 | 2.74872724 | 0.007770 | 0.8247 | 4.5e-30 | 1.8e-27 | 0/5 | 1.425e+07 | 5.0e-33 |
| c2_m1_T33.29983650_d0.00621 | 2.77498638 | 0.006214 | 0.6628 | 3.2e-29 | 1.9e-25 | 0/5 | 4.33878e+07 | 4.2e-33 |
| c2_m1_T33.33831582_d0.00702 | 2.77819299 | 0.007017 | 0.7424 | 3.4e-29 | 3.7e-26 | 0/5 | 6.91114e+06 | 5.1e-33 |
| c2_m1_T33.45913386_d0.00886 | 2.78826116 | 0.008863 | 0.6907 | 7.0e-30 | 4.4e-27 | 0/5 | 1.91493e+06 | 3.7e-33 |
| c2_m1_T33.57898022_d0.00256 | 2.79824835 | 0.002559 | 0.8005 | 2.5e-29 | 2.1e-25 | 0/5 | 4.78888e+07 | 2.1e-33 |
| c2_m1_T33.57938806_d0.00660 | 2.79828234 | 0.006601 | 0.6143 | 1.7e-29 | 8.0e-26 | 0/5 | 3.49605e+07 | 2.6e-33 |
| c2_m1_T33.59019953_d0.00305 | 2.79918329 | 0.003047 | 0.6218 | 4.9e-29 | 3.7e-25 | 0/5 | 5.70473e+07 | 2.7e-33 |
| c2_m1_T33.70933146_d0.01921 | 2.80911095 | 0.019214 | 0.6502 | 1.1e-29 | 4.9e-26 | 1/5 | 2.26853e+07 | 5.2e-33 |
| c2_m1_T33.81564689_d0.02162 | 2.81797057 | 0.021621 | 0.6593 | 6.9e-30 | 6.0e-27 | 0/5 | 5.06918e+06 | 3.1e-33 |
| c2_m1_T33.92526647_d0.00890 | 2.82710554 | 0.008901 | 0.5522 | 1.0e-29 | 4.3e-26 | 0/5 | 3.06586e+07 | 3.6e-33 |
| c2_m1_T33.97314405_d0.02577 | 2.83109534 | 0.025766 | 0.4571 | 1.7e-29 | 5.2e-26 | 1/5 | 1.26495e+07 | 4.1e-33 |
| c2_m1_T34.18521131_d0.00593 | 2.84876761 | 0.005925 | 0.4585 | 1.5e-29 | 5.1e-26 | 0/5 | 1.44425e+07 | 5.5e-33 |
| c2_m1_T34.20728837_d0.00767 | 2.85060736 | 0.007673 | 0.3100 | 9.6e-30 | 3.3e-26 | 0/5 | 1.00225e+07 | 4.2e-33 |
| c2_m1_T34.92841164_d0.00386 | 2.91070097 | 0.003857 | 0.2268 | 2.9e-30 | 1.3e-27 | 1/5 | 1.39729e+06 | 8.7e-32 |
| c2_m1_T35.17851931_d0.00850 | 2.93154328 | 0.008499 | 0.5607 | 9.5e-30 | 5.6e-27 | 0/5 | 837813 | 5.3e-33 |
| c2_m1_T35.19181920_d0.02996 | 2.93265160 | 0.029960 | 0.4985 | 4.9e-30 | 7.3e-27 | 0/5 | 1.69001e+06 | 2.5e-33 |
| c2_m1_T35.43691791_d0.05649 | 2.95307649 | 0.056488 | 0.4520 | 9.2e-30 | 1.8e-26 | 0/5 | 5.62952e+06 | 4.1e-33 |
| c2_m1_002 | 2.96668721 | 0.022655 | 0.4265 | 2.1e-30 | 1.5e-27 | 0/5 | 523058 | 2.5e-33 |
| c2_m1_T35.88105020_d0.01258 | 2.99008752 | 0.012576 | 0.3544 | 2.3e-29 | 1.0e-25 | 1/5 | 2.31779e+07 | 2.1e-33 |
| c2_m1_T35.91737845_d0.00737 | 2.99311487 | 0.007372 | 0.7371 | 7.2e-30 | 8.2e-27 | 0/5 | 1.377e+06 | 3.9e-33 |
| c2_m1_003 | 3.01715759 | 0.004839 | 0.7020 | 9.0e-30 | 3.8e-28 | 1/5 | 4295.44 | 1.5e-31 |
| c2_m1_T36.31330691_d0.00754 | 3.02610891 | 0.007537 | 0.2184 | 3.4e-29 | 1.3e-25 | 0/5 | 1.95412e+07 | 3.4e-33 |
| c2_m1_T36.53031067_d0.00174 | 3.04419256 | 0.001744 | 0.2801 | 2.2e-28 | 3.8e-24 | 0/5 | 5.01069e+08 | 2.5e-32 |
| c2_m1_T36.53709162_d0.05213 | 3.04475763 | 0.052128 | 0.1820 | 1.0e-30 | 3.7e-29 | 0/5 | 8228.49 | 2.4e-32 |
| c2_m1_T36.68666655_d0.02776 | 3.05722221 | 0.027762 | 0.4196 | 3.1e-30 | 8.8e-27 | 0/5 | 1.07629e+07 | 1.7e-33 |
| c2_m1_T36.84712644_d0.00264 | 3.07059387 | 0.002640 | 0.6738 | 1.1e-29 | 5.1e-27 | 0/5 | 271678 | 7.0e-32 |
| c2_m1_T36.89955794_d0.00493 | 3.07496316 | 0.004932 | 0.6177 | 4.5e-30 | 3.2e-27 | 0/5 | 997461 | 1.1e-32 |
| c2_m1_T37.07516865_d0.00219 | 3.08959739 | 0.002190 | 0.7455 | 7.7e-30 | 1.4e-27 | 1/5 | 117930 | 1.2e-31 |
| c2_m1_T37.07944786_d0.00411 | 3.08995399 | 0.004112 | 0.4600 | 5.2e-29 | 5.5e-25 | 0/5 | 1.10893e+08 | 3.3e-33 |
| c2_m1_T37.30722909_d0.00576 | 3.10893576 | 0.005758 | 0.5580 | 3.4e-29 | 1.6e-25 | 0/5 | 4.71674e+08 | 3.8e-33 |
| c2_m1_T38.06691444_d0.03445 | 3.17224287 | 0.034448 | 0.3354 | 2.6e-29 | 5.8e-26 | 0/5 | 1.30777e+07 | 4.7e-33 |
| c2_m1_T38.89138007_d0.01734 | 3.24094834 | 0.017344 | 0.2544 | 5.8e-30 | 6.3e-27 | 0/5 | 2.3077e+06 | 1.3e-33 |
| c2_m1_T38.91237741_d0.09344 | 3.24269812 | 0.093440 | 0.2563 | 5.0e-30 | 6.7e-27 | 1/5 | 1.88201e+06 | 2.1e-33 |
| c2_m1_T39.05357279_d0.01557 | 3.25446440 | 0.015571 | 0.2173 | 2.2e-29 | 1.7e-25 | 1/5 | 5.7785e+07 | 2.4e-33 |
| c2_m1_T39.29142724_d0.00345 | 3.27428560 | 0.003451 | 0.3291 | 8.2e-29 | 1.4e-25 | 0/5 | 3.13799e+06 | 1.3e-32 |
| bridge_m004_s0_1 | 3.31474414 | 0.016526 | 0.4635 | 1.7e-30 | 7.3e-29 | 1/5 | 48156.6 | 7.2e-32 |
| c2_m1_004 | 3.32596787 | 0.010998 | 0.9885 | 9.3e-30 | 1.4e-28 | 1/5 | 380.9 | 4.5e-30 |
| c2_m1_T40.40357594_d0.01232 | 3.36696466 | 0.012318 | 0.1259 | 4.7e-30 | 5.9e-28 | 0/5 | 610305 | 3.1e-33 |
| c2_m1_005 | 3.38054992 | 0.014039 | 0.8320 | 2.8e-30 | 8.5e-29 | 0/5 | 1202.47 | 3.6e-30 |
| c2_m1_T41.27337842_d0.00240 | 3.43944820 | 0.002397 | 0.5235 | 4.3e-29 | 2.3e-26 | 1/5 | 380029 | 1.1e-30 |
| c2_m1_T41.43914816_d0.00945 | 3.45326235 | 0.009446 | 0.1643 | 1.3e-28 | 1.6e-24 | 1/5 | 1.63154e+08 | 1.7e-33 |
| c2_m1_T42.36663018_d0.00196 | 3.53055252 | 0.001956 | 0.3810 | 1.9e-29 | 1.0e-26 | 0/5 | 486861 | 5.6e-33 |
| c2_m1_T42.77859386_d0.00142 | 3.56488282 | 0.001422 | 0.4335 | 4.3e-29 | 3.7e-27 | 0/5 | 305466 | 3.1e-32 |
| c2_m1_006 | 3.56579901 | 0.002098 | 0.3185 | 1.7e-29 | 5.5e-28 | 0/5 | 8111.43 | 1.2e-29 |
| c2_m1_T43.39557288_d0.04419 | 3.61629774 | 0.044186 | 0.5536 | 3.9e-30 | 4.8e-29 | 0/5 | 2039 | 2.7e-32 |
| c2_m1_T43.39610660_d0.04693 | 3.61634222 | 0.046928 | 0.5423 | 4.1e-30 | 6.4e-29 | 0/5 | 2272.68 | 2.2e-32 |
| c2_m1_T45.95098958_d0.00181 | 3.82924913 | 0.001814 | 0.2618 | 1.3e-28 | 1.7e-26 | 0/5 | 193199 | 6.6e-30 |
| c2_m1_T46.05903211_d0.00105 | 3.83825268 | 0.001050 | 0.1401 | 2.5e-29 | 2.1e-27 | 0/5 | 847295 | 8.3e-33 |
| c2_m1_T48.74318489_d0.00265 | 4.06193207 | 0.002648 | 0.6104 | 5.4e-29 | 6.4e-28 | 0/5 | 14047.3 | 9.3e-31 |
| c2_m1_T52.11948913_d0.00220 | 4.34329076 | 0.002198 | 0.3784 | 1.5e-27 | 6.2e-26 | 1/5 | 15801.5 | 3.1e-30 |
| c2_m1_T55.38606029_d0.01143 | 4.61550502 | 0.011434 | 0.2914 | 1.2e-28 | 1.7e-27 | 1/5 | 1647.16 | 1.5e-31 |
| asym_m004_10_09_08_07 | 3.31480037 | 0.008518 | 0.5080 | 1.1e-29 | 2.7e-28 | 1/5 | 2455.11 | 8.0e-31 |
| asym_m005_10_09_08_07 | 3.36466611 | 0.012799 | 0.6766 | 2.4e-29 | 8.1e-28 | 0/5 | 1341.32 | 8.8e-31 |
