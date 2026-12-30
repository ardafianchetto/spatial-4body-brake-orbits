# Extreme mass asymmetry

Date: 2026-12-30. Data: `solutions/asymmetric_extreme/` (`certified.json`, `stability_hp.json`, `dedup.json`, `branches/`).

Mass ray: `m(s) = (1, 1 - 0.1 s, 1 - 0.2 s, 1 - 0.3 s)`, 0 <= s <= 3. One representative per branch, no intermediate points.
These orbits are members of known branches. They are not added to the 55 orbits of the v1.0 catalogue.

## 1. How far each branch goes

No branch reaches s = 3 (10:1). All three turn back at a fold before any other stop rule applies.

| branch | start | first fold s | m1:m4 at the fold | smallest d_min_norm up to the fold | clean stop used | m1:m4 |
|---|---|---|---|---|---|---|
| A | asym_m004, s = 1 | 1.2680 | 1.61 | 0.0038 | s = 1.25 | 1.6 |
| B | asym_m005, s = 1 | 2.6590 | 4.94 | 0.0049 | s = 2.5 | 4 |
| C | c2_m1_T55.38606029_d0.01143, s = 0, seed order 1,4,3,2 | 2.5047 | 4.02 | 0.0017 | s = 2.5 | 4 |

- Fold positions: parabola through the three highest points of the runs with `--max-ds 0.02`. The runs with the default step differ by less than 0.0011 in s.
- Followed past the first fold, no branch exceeded its first maximum of s within the run. A and C ended at `min-ds` with d_min_norm 0.0007 and 0.0005. B ended at the s-range guard of the tool.
- Every clean stop was computed twice, with `--max-ds` 0.1 and 0.02. T_star agrees to all 10 printed decimals, so there is no sign of a branch jump.
- A fold limits the branch on this ray and with this labelling only. It is not a limit in the full mass space. For C the other labellings were not tried.

## 2. Certified orbits

Judge: `verify_hp.py` (50 digits), unchanged limits. All three are `VALID_3D_BRAKE_HP`. closure_err_hp is the larger of the position and velocity errors.

| orbit | masses | T_inv | d_min_norm | planar_ratio | closure_err_hp | rel_symp_err | stable_pairs | max_mod |
|---|---|---|---|---|---|---|---|---|
| asym_m004_s1p25 | 1, 0.875, 0.75, 0.625 | 3.31083809 | 0.005148 | 0.4739 | 2.5e-27 | 7.7e-31 | 0/5 | 4928.77 |
| asym_m005_s2p5 | 1, 0.75, 0.5, 0.25 | 3.17572368 | 0.010500 | 0.4298 | 1.8e-27 | 1.7e-32 | 1/5 | 38208.4 |
| asym_T55_s2p5 | 1, 0.75, 0.5, 0.25 | 4.28193706 | 0.001760 | 0.3540 | 4.8e-26 | 2.1e-30 | 1/5 | 5749.70 |

- Spectrum warnings: 0 from t = 0 and 0 from t = T/2. The 10 moduli from both ends agree to 7.8e-21 (relative) or better; the largest rel_symp_err from T/2 is 1.3e-27.
- For `asym_T55_s2p5` the T/2 point could not be polished below the 1e-26 limit of `polish_dd.exe`. The raw point is used there and passes every check.
- `asym_m005_s2p5` and `asym_T55_s2p5` have the same masses and are distinct (Procrustes distance 0.244). `asym_m004_s1p25` has other masses and cannot be compared.

## 3. Stability along the branches

| branch | start: stable_pairs, max_mod | end: stable_pairs, max_mod |
|---|---|---|
| A | 1/5, 2455.11 | 0/5, 4928.77 (one loxodromic quartet, modulus 3.308) |
| B | 0/5, 1341.32 | 1/5, 38208.4 |
| C | 1/5, 1647.16 | 1/5, 5749.70 |

No orbit has 2/5 or more elliptic pairs. All three are unstable and have a larger max_mod than their starting orbit. Only the end points were analysed, not the points between them.

## 4. Place in the catalogue

Keep them as a separate record, "extreme representative of the branch of ...". Do not replace `asym_m004` or `asym_m005`: the masses differ, and the existing tests regenerate or load those two orbits.

## 5. c2_m1_005 and c2_m1_T41.43914816_d0.00945 lie on one mass family

Both are m = 1 orbits of the v1.0 catalogue. They remain two distinct orbits, but one branch on the mass ray connects them through the fold near s = 2.66. Data: `solutions/asymmetric_extreme/family_B/`.

- Forward, from `asym_m005` (which was continued from `c2_m1_005`), `--max-ds 0.03`: past the fold the branch crosses equal masses. The two branch points next to the crossing (s = 0.038 and s = -0.016) were each continued to exactly (1, 1, 1, 1) and give the same T_star, 41.4391481618.
- That orbit, `family_B/B_m1.json`, is `VALID_3D_BRAKE_HP` (closure 4.6e-25). `audit_dedup.py` against all 55 orbits finds one match, `c2_m1_T41.43914816_d0.00945`, with shape distance 6.4e-17 (limit 1e-5).
- Backward, from `B_m1.json` along the same ray: the branch folds at the same place and returns to equal masses at T_star 40.5665990561. Its only match among the 55 orbits is `c2_m1_005`, shape distance 3.4e-16.

Consequence: count orbits and mass families separately. With `c2_m1_004` and `bridge_m004_s0_1`, also joined through a fold, and the two asym orbits joined to their seeds, the 55 distinct orbits belong to at most 51 mass families. This is an upper bound: the other orbits were not tested for connections.

Not verified: A and B return to masses (1, 0.9, 0.8, 0.7) at T_star 26.4479 (d_min_norm 0.00102) and 27.2171 (d_min_norm 0.00694), stored as `branches/A_s3_s0_1.json` and `branches/B_s3_s0_1.json`. Neither was polished or judged, so neither is claimed.

## 6. Regression

All seven test suites pass after the runs. The 389 files of `src`, `verifier`, `tests`, `build`, `solutions`, `catalog`, `AUDIT_v1.md` and `CLAUDE.md` that existed before are byte-identical (SHA-256, taken before the runs and after the tests).
