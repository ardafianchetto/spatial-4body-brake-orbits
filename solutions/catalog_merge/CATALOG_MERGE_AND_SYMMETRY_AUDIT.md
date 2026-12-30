# Catalogue merge and symmetry audit

Date: 2026-12-30. Judge: `verify_hp.py`, unchanged (`DMIN_TOL = 1e-4`). Everything new is in `solutions/catalog_merge/`.

**Result: the merged catalogue has 68 orbits, not 640. The number 627 counts files of the SHA-256 baseline, not orbits.**

## 1. Merge

### What the numbers mean
| set | count |
|---|---|
| files in the baseline (JSON, CSV, code, logs, HTML, exe) | 627 |
| of these, files that store an orbit | 189 with 32 digits + 147 with 64 bit |
| certified catalogue before the merge (`solutions/certified`) | 55 orbits |
| new `VALID_3D_BRAKE_HP` D2 orbits | 13 |
| **main catalogue, `manifest_main.json`** | **68 = 55 + 13** |
| judged orbits that earlier reports kept outside the catalogue (3 asymmetric, 36 distinct of the 50 stability-hunt representatives) | 39 |
| **all distinct judged orbits, `registry_extended.json`** | **107** |

Many of the 39 are points of the same mass families, so 107 is not a number of independent orbits.

### Two-ended comparison
The 14 orbits and T54.84 were compared with all 336 orbit files (S4 x O(3), limit 1e-5). 32-digit files: all four combinations of t = 0 and T/2. 64-bit files: their start against both ends of the new orbit. That is complete, because a brake shape fixes its orbit.

| orbit | files that hold the same orbit | largest distance there | nearest other orbit | distance |
|---|---|---|---|---|
| d2_m1_T32.65472479_d0.00035 | 0  | 0.0e+00 | d2_m1_T33.01942211_d0.00020 | 0.0090 |
| d2_m1_T32.72684466_d0.00063 | 0  | 0.0e+00 | c2_m1_T33.29983650_d0.00621 | 0.0135 |
| d2_m1_T32.89681623_d0.00254 | 3 (certified/orbits, polished_m1/c2_m1_T32.89681623_d0.00254.json, raw_m1/c2_m1_T32.89681623_d0.00254.json) | 1.4e-14 | d2_m1_T33.55389773_d0.00034 | 0.0054 |
| d2_m1_T33.01942211_d0.00020 | 4 (d2_pilot/grid128, d2_pilot/grid256, d2_pilot/grid256_trig025, d2_pilot/verified) | 1.2e-15 | c2_m1_T32.89681623_d0.00254 | 0.0155 |
| d2_m1_T33.26610103_d0.00167 | 0  | 0.0e+00 | d2_m1_T33.01942211_d0.00020 | 0.0110 |
| d2_m1_T33.27609369_d0.00014 | 0  | 0.0e+00 | d2_m1_T33.01942211_d0.00020 | 0.0103 |
| d2_m1_T33.32666184_d0.00894 | 0  | 0.0e+00 | d2_m1_T33.01942211_d0.00020 | 0.0198 |
| d2_m1_T33.40743880_d0.00286 | 4 (d2_pilot/grid128, d2_pilot/grid256, d2_pilot/grid256_trig025, d2_pilot/verified) | 8.4e-16 | c2_m1_001 | 0.0178 |
| d2_m1_T33.55389773_d0.00034 | 4 (d2_pilot/grid128, d2_pilot/grid256, d2_pilot/grid256_trig025, d2_pilot/verified) | 1.6e-15 | c2_m1_T32.89681623_d0.00254 | 0.0054 |
| d2_m1_T33.63298829_d0.00091 | 0  | 0.0e+00 | d2_m1_T33.01942211_d0.00020 | 0.0084 |
| d2_m1_T33.69275709_d0.00229 | 0  | 0.0e+00 | c2_m1_T33.29983650_d0.00621 | 0.0430 |
| d2_m1_T33.69908807_d0.00014 | 0  | 0.0e+00 | d2_m1_T33.40743880_d0.00286 | 0.0303 |
| d2_m1_T43.32138176_d0.00023 | 8 (d2_pilot/grid128, d2_pilot/grid256, d2_pilot/grid256_trig025, d2_pilot/relabel, d2_pilot/verified_relabel) | 1.6e-13 | d2_m1_T49.56357649_d0.00012 | 0.1256 |
| d2_m1_T49.56357649_d0.00012 | 6 (d2_pilot/grid128, d2_pilot/grid256, d2_pilot/grid256_trig025, d2_pilot/relabel) | 2.2e-13 | d2_m1_T43.32138176_d0.00023 | 0.1256 |
| d2_m1_T54.83913358_d0.00006 | 0  | 0.0e+00 | d2_m1_T49.56357649_d0.00012 | 0.0556 |

- T32.8968 is the only orbit that was already in the catalogue. No T/2-shifted duplicate exists. No file has the same T_inv (1e-6) with another shape.
- Five of the 13 (T33.02, T33.41, T33.55, T43.32, T49.56) are already present in the 627 files as pilot output. They are new to the catalogue, but 627 + 13 would have counted them twice.
- The 50 stability-hunt representatives contain 14 repeats: 13 of catalogued orbits, and `A_T55_h34_return2` = `A_T55_h34_return1`.
- 64-bit continuation end points without a judged version (25 files) are not claimed as orbits.

### Notes on single orbits
- `c2_m1_T32.89681623_d0.00254`: true spatial group **D2**. Marked in the manifest, counted once.
- `d2_m1_T49.56357649_d0.00012`: "in pilot = no" in `SCAN_REPORT.md` means "not VERIFIED in the pilot". All three pilot grids found it; `polish_dd.exe` stopped at 1.45e-26 there (limit 1e-26).
- `d2_m1_T54.83913358_d0.00006`: only in `addendum/`, not in any count of the main or extended set.

## 2. Hidden D2 symmetry

All 336 orbit files, 24 permutations each, limit 1e-6 on shapes with norm 1. Largest accepted residual 1.9e-14, smallest rejected 2.6e-3: nothing lies near the limit.

**Complete list of hidden D2 orbits: `c2_m1_T32.89681623_d0.00254`, and no other.** It is stored in three files (`raw_m1`, `polished_m1`, `certified/orbits`). The other 26 D2 files are the D2 pilot. No file has more than 4 spatial symmetries. The groups at t = 0 and T/2 agree in all 32-digit files.

Spatial groups in the main catalogue: C2 51, D2 14, C1 3 (`bridge_m004_s0_1`, `asym_m004`, `asym_m005`).

## 3. Repeated multipliers

### The five D2 orbits with shape == half
M_10 was split over the irreps of D2: A has dimension 4, B1, B2, B3 have dimension 2 each.

| orbit | group | irrep | multiplier (one of each reciprocal pair) | modulus | argument (deg) | class |
|---|---|---|---|---|---|---|
| d2_m1_T49.56357649_d0.00012 | D4 | A | 58.6790966 -183.7901293i | 192.9301635 | -72.2932 | (a) Krein quartet |
| d2_m1_T49.56357649_d0.00012 | D4 | A | 58.6790966 +183.7901293i | 192.9301635 | 72.2932 | (a) Krein quartet |
| d2_m1_T49.56357649_d0.00012 | D4 | B1 | 0.4826842899 +0.8757944258i | 1 | 61.1391 | (b) symmetry doublet, elliptic |
| d2_m1_T49.56357649_d0.00012 | D4 | B2 | 0.2011594772 +0.979558505i | 1 | 78.3952 | simple, elliptic |
| d2_m1_T49.56357649_d0.00012 | D4 | B3 | 0.4826842899 +0.8757944258i | 1 | 61.1391 | (b) symmetry doublet, elliptic |
| d2_m1_T43.32138176_d0.00023 | D2d | A | 13.73337666 +93.02225077i | 94.03055234 | 81.6018 | (a) Krein quartet |
| d2_m1_T43.32138176_d0.00023 | D2d | A | 13.73337666 -93.02225077i | 94.03055234 | -81.6018 | (a) Krein quartet |
| d2_m1_T43.32138176_d0.00023 | D2d | B1 | -2.077383461 | 2.077383461 | 180 | (b) symmetry doublet, real |
| d2_m1_T43.32138176_d0.00023 | D2d | B2 | 8.60419186 | 8.60419186 | 0 | simple, real |
| d2_m1_T43.32138176_d0.00023 | D2d | B3 | -2.077383461 | 2.077383461 | 180 | (b) symmetry doublet, real |
| d2_m1_T33.32666184_d0.00894 | D2d | A | 2342323938 | 2342323938 | 0 | simple, real |
| d2_m1_T33.32666184_d0.00894 | D2d | A | -0.2087895224 +0.9779606001i | 1 | 102.051 | simple, elliptic |
| d2_m1_T33.32666184_d0.00894 | D2d | B1 | 18982.0574 | 18982.0574 | 0 | (b) symmetry doublet, real |
| d2_m1_T33.32666184_d0.00894 | D2d | B2 | 976549.1494 | 976549.1494 | 0 | simple, real |
| d2_m1_T33.32666184_d0.00894 | D2d | B3 | 18982.0574 | 18982.0574 | 0 | (b) symmetry doublet, real |
| d2_m1_T33.69275709_d0.00229 | D4 | A | 2.690949505e+11 | 2.690949505e+11 | 0 | simple, real |
| d2_m1_T33.69275709_d0.00229 | D4 | A | -0.9055888253 +0.4241566687i | 1 | 154.903 | simple, elliptic |
| d2_m1_T33.69275709_d0.00229 | D4 | B1 | 14363813.6 | 14363813.6 | 0 | (b) symmetry doublet, real |
| d2_m1_T33.69275709_d0.00229 | D4 | B2 | 394923068.4 | 394923068.4 | 0 | simple, real |
| d2_m1_T33.69275709_d0.00229 | D4 | B3 | 14363813.6 | 14363813.6 | 0 | (b) symmetry doublet, real |
| d2_m1_T54.83913358_d0.00006 | D2d | A | 532.1888921 | 532.1888921 | 0 | simple, real |
| d2_m1_T54.83913358_d0.00006 | D2d | A | 217.1484768 | 217.1484768 | 0 | simple, real |
| d2_m1_T54.83913358_d0.00006 | D2d | B1 | 0.4260183647 +0.9047145146i | 1 | 64.7849 | (b) symmetry doublet, elliptic |
| d2_m1_T54.83913358_d0.00006 | D2d | B2 | 0.4260183647 +0.9047145146i | 1 | 64.7849 | (b) symmetry doublet, elliptic |
| d2_m1_T54.83913358_d0.00006 | D2d | B3 | -0.04503061393 +0.9989856074i | 1 | 92.5809 | simple, elliptic |

- **Both kinds occur, even in one orbit.** The 192.93 of T49.56 and the 94.03 of T43.32 are true Krein quartets: one conjugate pair with equal modulus, both in the A block. All other repeats are symmetry doublets.
- A quartet needs a 4-dimensional block, so in a D2 orbit it can only sit in A. B1, B2, B3 give one real or elliptic pair each.
- The doublets split by at most 8.3e-20; the closest pair of different multipliers in all 108 orbits is 5.3e-3 apart.
- Counting: the 3/5 of T49.56 and of T54.84 are two elliptic angles each, one of them double.

### Space-time group
With r(t + T/2) = g r(t), g maps the shape at t = 0 to the one at T/2.

**None of the five is D2 x Z2. All five are non-abelian of order 8: D2d (T33.33, T43.32, T54.84) or D4 (T33.69, T49.56).** The T/2 elements have orders 2, 2, 4, 4. Time reversal adds a further factor Z2 (order 16). g exchanges two of the three D2 axes, hence two of the B irreps: this is the 2-dimensional irrep E, and it forces the doublet.

### All orbits with the 0 <-> T/2 symmetry
| orbit | spatial group | with the T/2 shift | orders of the T/2 elements | stable_pairs | quartet | doublet |
|---|---|---|---|---|---|---|
| c2_m1_001 | C2 | D2 | 2, 2 | 0/5 | - | - |
| c2_m1_004 | C2 | S4 | 4, 4 | 1/5 | - | -49.670372 |
| c2_m1_005 | C2 | C4 | 4, 4 | 0/5 | - | 51.852709 |
| c2_m1_T35.43691791_d0.05649 | C2 | D2 | 2, 2 | 0/5 | - | - |
| c2_m1_T35.91737845_d0.00737 | C2 | C2v | 2, 2 | 0/5 | - | - |
| c2_m1_T38.91237741_d0.09344 | C2 | C2h | 2, 2 | 1/5 | - | - |
| c2_m1_T36.53709162_d0.05213 | C2 | C4 | 4, 4 | 0/5 | - | -8228.4875 |
| c2_m1_T36.68666655_d0.02776 | C2 | D2 | 2, 2 | 0/5 | - | - |
| c2_m1_T43.39610660_d0.04693 | C2 | C2v | 2, 2 | 0/5 | 1 | - |
| d2_m1_T33.32666184_d0.00894 | D2 | D2d | 2, 2, 4, 4 | 1/5 | - | 18982.057 |
| d2_m1_T33.69275709_d0.00229 | D2 | D4 | 2, 2, 4, 4 | 1/5 | - | 14363814 |
| d2_m1_T43.32138176_d0.00023 | D2 | D2d | 2, 2, 4, 4 | 0/5 | 1 | -2.0773835 |
| d2_m1_T49.56357649_d0.00012 | D2 | D4 | 2, 2, 4, 4 | 3/5 | 1 | elliptic, 61.139 deg |
| d2_m1_T54.83913358_d0.00006 (addendum) | D2 | D2d | 2, 2, 4, 4 | 3/5 | - | elliptic, 64.785 deg |

**Rule, without exception in all 108 orbits: a doublet exists exactly if a T/2 element g has order 4.** Then g^2 is a C2 rotation and the multipliers in the block odd under g^2 are double. T/2 elements of order 2 (C2v, C2h, D2, Cs) give no doublet. This extends the known fact for `c2_m1_004` and `005` to `c2_m1_T36.53709162_d0.05213` and to the D2 orbits. The doublets of the C2 orbits come from the abelian groups C4 and S4, so a non-abelian group is sufficient, not necessary.

### Cross tables, main catalogue (68)
| group | orbits | 0/5 | 1/5 | 2/5 | 3/5 | 4/5 | 5/5 | Krein quartet | multiplicity-2 |
|---|---|---|---|---|---|---|---|---|---|
| **all masses** | 68 | 50 | 17 | 0 | 1 | 0 | 0 | 4/68 (5.9%) | 7/68 (10.3%) |
| all masses, 0<->T/2 YES | 13 | 8 | 4 | 0 | 1 | 0 | 0 | 3/13 (23.1%) | 7/13 (53.8%) |
| all masses, 0<->T/2 NO | 55 | 42 | 13 | 0 | 0 | 0 | 0 | 1/55 (1.8%) | 0/55 (0.0%) |
| **m = 1** | 66 | 49 | 16 | 0 | 1 | 0 | 0 | 4/66 (6.1%) | 7/66 (10.6%) |
| m = 1, 0<->T/2 YES | 13 | 8 | 4 | 0 | 1 | 0 | 0 | 3/13 (23.1%) | 7/13 (53.8%) |
| m = 1, 0<->T/2 NO | 53 | 41 | 12 | 0 | 0 | 0 | 0 | 1/53 (1.9%) | 0/53 (0.0%) |
| **m != 1** | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 0/2 (0.0%) | 0/2 (0.0%) |
| m != 1, 0<->T/2 YES | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | - |
| m != 1, 0<->T/2 NO | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 0/2 (0.0%) | 0/2 (0.0%) |

| group | orbits | 0/5 | 1/5 | 2/5 | 3/5 | 4/5 | 5/5 | Krein quartet | multiplicity-2 |
|---|---|---|---|---|---|---|---|---|---|
| **C1** | 3 | 1 | 2 | 0 | 0 | 0 | 0 | 0/3 (0.0%) | 0/3 (0.0%) |
| C1, no half shift | 3 | 1 | 2 | 0 | 0 | 0 | 0 | 0/3 (0.0%) | 0/3 (0.0%) |
| **C2** | 51 | 38 | 13 | 0 | 0 | 0 | 0 | 2/51 (3.9%) | 3/51 (5.9%) |
| C2, no half shift | 42 | 31 | 11 | 0 | 0 | 0 | 0 | 1/42 (2.4%) | 0/42 (0.0%) |
| C2, half shift, group C2h | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0/1 (0.0%) | 0/1 (0.0%) |
| C2, half shift, group C2v | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 1/2 (50.0%) | 0/2 (0.0%) |
| C2, half shift, group C4 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0/2 (0.0%) | 2/2 (100.0%) |
| C2, half shift, group D2 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0/3 (0.0%) | 0/3 (0.0%) |
| C2, half shift, group S4 | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0/1 (0.0%) | 1/1 (100.0%) |
| **D2** | 14 | 11 | 2 | 0 | 1 | 0 | 0 | 2/14 (14.3%) | 4/14 (28.6%) |
| D2, no half shift | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0/10 (0.0%) | 0/10 (0.0%) |
| D2, half shift, group D2d | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 1/2 (50.0%) | 2/2 (100.0%) |
| D2, half shift, group D4 | 2 | 0 | 1 | 0 | 1 | 0 | 0 | 1/2 (50.0%) | 2/2 (100.0%) |

T54.84, separate:

| group | orbits | 0/5 | 1/5 | 2/5 | 3/5 | 4/5 | 5/5 | Krein quartet | multiplicity-2 |
|---|---|---|---|---|---|---|---|---|---|
| T54.84 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0/1 (0.0%) | 1/1 (100.0%) |

### Cross tables, extended registry (107)
| group | orbits | 0/5 | 1/5 | 2/5 | 3/5 | 4/5 | 5/5 | Krein quartet | multiplicity-2 |
|---|---|---|---|---|---|---|---|---|---|
| **all masses** | 107 | 63 | 30 | 12 | 2 | 0 | 0 | 15/107 (14.0%) | 7/107 (6.5%) |
| all masses, 0<->T/2 YES | 24 | 12 | 8 | 3 | 1 | 0 | 0 | 10/24 (41.7%) | 7/24 (29.2%) |
| all masses, 0<->T/2 NO | 83 | 51 | 22 | 9 | 1 | 0 | 0 | 5/83 (6.0%) | 0/83 (0.0%) |
| **m = 1** | 67 | 49 | 16 | 1 | 1 | 0 | 0 | 4/67 (6.0%) | 7/67 (10.4%) |
| m = 1, 0<->T/2 YES | 13 | 8 | 4 | 0 | 1 | 0 | 0 | 3/13 (23.1%) | 7/13 (53.8%) |
| m = 1, 0<->T/2 NO | 54 | 41 | 12 | 1 | 0 | 0 | 0 | 1/54 (1.9%) | 0/54 (0.0%) |
| **m != 1** | 40 | 14 | 14 | 11 | 1 | 0 | 0 | 11/40 (27.5%) | 0/40 (0.0%) |
| m != 1, 0<->T/2 YES | 11 | 4 | 4 | 3 | 0 | 0 | 0 | 7/11 (63.6%) | 0/11 (0.0%) |
| m != 1, 0<->T/2 NO | 29 | 10 | 10 | 8 | 1 | 0 | 0 | 4/29 (13.8%) | 0/29 (0.0%) |

| group | orbits | 0/5 | 1/5 | 2/5 | 3/5 | 4/5 | 5/5 | Krein quartet | multiplicity-2 |
|---|---|---|---|---|---|---|---|---|---|
| **C1** | 22 | 6 | 11 | 5 | 0 | 0 | 0 | 5/22 (22.7%) | 0/22 (0.0%) |
| C1, no half shift | 17 | 6 | 8 | 3 | 0 | 0 | 0 | 2/17 (11.8%) | 0/17 (0.0%) |
| C1, half shift, group Cs | 5 | 0 | 3 | 2 | 0 | 0 | 0 | 3/5 (60.0%) | 0/5 (0.0%) |
| **C2** | 71 | 46 | 17 | 7 | 1 | 0 | 0 | 8/71 (11.3%) | 3/71 (4.2%) |
| C2, no half shift | 56 | 35 | 14 | 6 | 1 | 0 | 0 | 3/56 (5.4%) | 0/56 (0.0%) |
| C2, half shift, group C2h | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0/1 (0.0%) | 0/1 (0.0%) |
| C2, half shift, group C2v | 8 | 6 | 1 | 1 | 0 | 0 | 0 | 5/8 (62.5%) | 0/8 (0.0%) |
| C2, half shift, group C4 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0/2 (0.0%) | 2/2 (100.0%) |
| C2, half shift, group D2 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0/3 (0.0%) | 0/3 (0.0%) |
| C2, half shift, group S4 | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0/1 (0.0%) | 1/1 (100.0%) |
| **D2** | 14 | 11 | 2 | 0 | 1 | 0 | 0 | 2/14 (14.3%) | 4/14 (28.6%) |
| D2, no half shift | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0/10 (0.0%) | 0/10 (0.0%) |
| D2, half shift, group D2d | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 1/2 (50.0%) | 2/2 (100.0%) |
| D2, half shift, group D4 | 2 | 0 | 1 | 0 | 1 | 0 | 0 | 1/2 (50.0%) | 2/2 (100.0%) |

### How to read them
- The doublet column is exact structure: 7 of 13 with the symmetry, 0 of 55 without.
- Elliptic pairs: 5 of 13 with the symmetry against 13 of 55 without, Fisher p = 0.31. **This is not evidence that the symmetry favours stability.**
- Quartets: 3 of 13 against 1 of 55, p = 0.020. Suggestive only: 4 cases, and several questions were tested on the same data.
- m != 1 has 2 orbits in the main catalogue. The extended rows are samples along mass families, chosen partly because of their spectrum. Their percentages are not frequencies.
- All 10 D2 orbits without the T/2 symmetry have 0/5.

## 4. Checks
- SHA-256: 445/445, 575/575, 627/627 unchanged. `SCAN_REPORT.md` was not edited.
- Spectra from t = 0 and T/2 give the same types in all 108 orbits.
- The split over irreps reproduces the full spectrum in all 108 orbits; largest commutator of a symmetry with M_10: 2.4e-20 relative.
- `solutions/certified/` and the other baseline files still describe 55 orbits, because they are frozen.

## Files
`manifest_main.json`, `registry_extended.json`, `addendum/`, `data/` (distances, groups, multipliers with 25 digits), `step1_dedup.py` to `step4_report.py`.
