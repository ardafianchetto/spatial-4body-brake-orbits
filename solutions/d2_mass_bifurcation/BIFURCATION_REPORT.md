# Mass bifurcation of T49.56 (D4) and T43.32 (D2d): masses (1, 1, m, m), D2 -> C2

## Result in short
- **No 4/5 or 5/5 orbit on any branch, and no useful drop of max_mod.** Best: 3/5 (T49.56, both directions, near m = 1).
- **T49.56, direction 1 (g^2 axis kept): the 61.139 deg doublet does not leave the unit circle.** Both pairs have the same Krein sign, so it splits into two elliptic pairs. 3/5 holds for 0.88725 < m < 1.12708 and ends at +1, not in a Krein collision.
- **T49.56, direction 2: the expected protection does not hold.** The two halves of the doublet do separate into different C2 blocks, but one of them now shares a 4D block with the 78.395 deg pair, which has the *opposite* Krein sign. They collide at m = 1.019925 (and 1/m = 0.980465): 3/5 -> 1/5, a new Krein quartet. 3/5 is kept only within 2% of equal masses.
- **T43.32, direction 2: the -2.0774 doublet splits and one pair passes -1 at m = 1.131898** (period doubling) into an elliptic pair: 0/5 -> 1/5.
- **T43.32, direction 1: no -1 crossing, and none is possible** (section 5). The doublet becomes a Krein quartet at once.
- Lowest max_mod: 91.139 at m = 1.365739 (T43.32, direction 1), 3% below 94.031 at m = 1. The invariant rate ln(max_mod)/T_inv never falls more than 0.12% below its m = 1 value.
- Six orbits with m != 1 are `VALID_3D_BRAKE_HP` by the unchanged `verify_hp.py`; two of them (m = 1.01) with a caveat (section 6).

Branch points are scan points (brake error < 1e-20 in double-double). Only the orbits in section 6 are judged.

## 1. Directions

| orbit | direction | C2 axis kept | equal-mass pairs | T/2 symmetry left for m != 1 | C2-even block | C2-odd block (4D) |
|---|---|---|---|---|---|---|
| T49.56 | 1 | B2 = g^2 | {1,4},{2,3} | yes: two elements of order 2, det +1 | A quartet, B2 (78.395 deg) | B1 + B3 (61.139 deg twice) |
| T49.56 | 2 | B1 | {1,2},{3,4} | none | A quartet, B1 (61.139 deg) | B3 (61.139 deg) + B2 (78.395 deg) |
| T43.32 | 1 | B2 = g^2 | {1,3},{2,4} | yes: two elements of order 2, det -1 | A quartet, B2 (8.604) | B1 + B3 (-2.0774 twice) |
| T43.32 | 2 | B3, equivalent to B1 through g | {1,2},{3,4} | none | A quartet, one -2.0774 | the other -2.0774 + B2 (8.604) |

Checked on the judged orbits: in direction 1 the order-4 T/2 element is gone and the order-2 one survives (residual < 4e-16); in direction 2 no T/2 element survives (smallest residual 0.48 and 0.79).

**m and 1/m are the same orbit.** D2 contains elements that swap the two mass pairs, so (1,1,m,m) and (1,1,1/m,1/m) differ by relabelling and units. Measured on all four branches at one mirror pair each: multiplier traces agree to 2e-15, T_inv to 5e-16. The m < 1 side was still followed separately, over a shorter range; it adds no new physics.

## 2. Method
- `continue_4body.exe` (64 bit) cannot follow these orbits: close encounters (d_min_norm 1.2e-4 and 2.3e-4) amplify round-off, and it failed at s = 0 or stalled at |1 - m| <= 0.002.
- Therefore `src/branch_dd.cpp`: pseudo-arclength in (shape, T/2, m) on top of the unchanged double-double core of `src/polish_dd.cpp`, included as is, with the same D_MIN = 1e-4. No symmetry is imposed.
- Spectra: existing `monodromy_dd.exe` and `stability_hp.py` functions, split into C2-even and C2-odd blocks. Krein sign = sign of i v* J v (only relative signs matter). All 641 branch points were analysed, 0 errors.
- Critical masses: root finding on real block invariants, last step < 1e-9.

## 3. Branches

| branch | m range | stopped by | sequence (stable pairs, quartets) |
|---|---|---|---|
| T49 dir 1 | 1 .. 2.9754 | time limit, no obstacle | 3/5 Q1 -> **1.127077** -> 2/5 Q1 -> **1.422718** -> 1/5 Q1 -> **2.452872** -> 1/5 Q0 |
| T49 dir 1, m < 1 | 1 .. 0.8648 | time limit | 3/5 Q1 -> **0.887251** -> 2/5 Q1 |
| T49 dir 2 | 1 .. 1.1480 | d_min_norm = 1e-4 | 3/5 Q1 -> **1.019925** -> 1/5 Q2 |
| T49 dir 2, m < 1 | 1 .. 0.9637 | time limit | 3/5 Q1 -> **0.980465** -> 1/5 Q2 |
| T43 dir 1 | 1 .. fold **1.508600** .. 1.3334 | time limit | 0/5 Q2 -> **1.301583** -> 0/5 Q1 -> **1.322868** -> 1/5 -> **1.344793** -> 0/5 -> fold -> 1/5 |
| T43 dir 1, m < 1 | 1 .. 0.9476 | time limit | 0/5 Q2 |
| T43 dir 2 | 1 .. 1.2150 | d_min_norm = 1e-4 | 0/5 Q1 -> **1.131898** -> 1/5 Q1 |
| T43 dir 2, m < 1 | 1 .. 0.9637 | time limit | 0/5 Q1 |

All points: `branch_summary.csv`. All runs from m = 1 upwards had 330 s, downwards 55 s.

## 4. Critical points

| m | branch | event |
|---|---|---|
| 1.0199245960 | T49 dir 2 | Krein collision at 71.3 deg, signs + and -, odd block; 3/5 -> 1/5 |
| 1.1270773899 | T49 dir 1 | odd-block pair passes +1; 3/5 -> 2/5 |
| 1.4227176592 | T49 dir 1 | even-block pair (from 78.395 deg) passes +1; 2/5 -> 1/5 |
| 2.4528724147 | T49 dir 1 | the A quartet meets on the real axis (modulus 233.3) and becomes two real pairs; max_mod then grows to 2226 |
| 1.1318978752 | T43 dir 2 | even-block pair passes -1 (period doubling); 0/5 -> 1/5 |
| 1.3015832152 | T43 dir 1 | the quartet born from the doublet meets on the positive real axis (2.083) |
| 1.3228677511, 1.3447929082 | T43 dir 1 | one of these pairs touches the circle: elliptic only between these masses |
| 1.508600 | T43 dir 1 | fold; the even-block pair passes +1 there and is elliptic on the second sheet |

The daughter branches at the +1 and -1 points were not followed.

## 5. What the doublets do
**T49.56, direction 1.** At m = 1 both 61.139 deg pairs have sign +, the 78.395 deg pair has sign -. Equal signs cannot leave the circle (Krein), and the measured splitting is linear in ln m, about +-122 deg per unit of ln m: 61.235 / 61.042 deg at m = 1.00079, 63.952 / 32.790 deg at m = 1.1. The lower angle reaches 0 at m = 1.127077.

**T49.56, direction 2.** The pairs at 61.139 deg move only quadratically at first. In the odd block the + pair rises and the - pair falls until they meet at 71.3 deg.

**T43.32, direction 1.** Let g be a surviving T/2 element, g^2 = 1. Then M = N^2 with the real matrix N = g^-1 M(T/2). If M had a simple eigenvalue -a < 0, N would have both i sqrt(a) and -i sqrt(a), so -a would be double. Hence no simple negative multiplier can exist in direction 1 and no single pair can cross -1. Measured: among the 214 branch points, negative real pairs occur only at m = 1 itself. For m != 1 the modulus stays near 2.0774 while the angle turns from 180 deg to 0 (m = 1.3016).

**T43.32, direction 2.** The even-block pair goes from -2.0774 to -1 at m = 1.131898 and is elliptic up to the d_min limit (118.35 deg at m = 1.2150). The odd-block partner moves away to -4.094, and max_mod rises to 100.1.

**The A quartet.** It lives in the C2-even block in both directions. T49 dir 2: 192.930 -> 192.904. T49 dir 1: grows. T43 dir 1: minimum 91.1393 at m = 1.3657393. It is the obstacle to stability on every branch.

## 6. Judged orbits
All with the unchanged `verify_hp.py` (`DMIN_TOL = 1e-4`): `VALID_3D_BRAKE_HP`, primitive, 3D.

| orbit | m | T_inv | d_min_norm | closure | stable | max_mod | elliptic angles (deg) | route |
|---|---|---|---|---|---|---|---|---|
| T49_dir1_m1.1 | 1.1 | 4.125194 | 6.585e-4 | 2.9e-25 | **3/5** | 193.213 | 74.968, 63.952, 32.790 | standard |
| T49_dir2_m1.005 | 1.005 | 4.130298 | 1.223e-4 | 1.1e-24 | **3/5** | 192.930 | 61.224, 61.532, 78.203 | standard |
| T43_dir2_m1.15 | 1.15 | 3.608343 | 1.308e-4 | 6.7e-26 | 1/5 | 96.294 | 167.854 | standard |
| T43_dir1_m1.335 | 1.335 | 3.587864 | 1.388e-3 | 1.6e-26 | 1/5 | 91.224 | 6.952 | standard |
| T49_dir1_m1.01 | 1.01 | 4.130242 | 1.291e-4 | 3.8e-24 | **3/5** | 192.933 | 78.358, 62.235, 59.805 | direct |
| T49_dir2_m1.01 | 1.01 | 4.130299 | 1.214e-4 | 1.6e-24 | **3/5** | 192.930 | 61.396, 62.758, 77.570 | direct |

Six judged orbits in total: four by the standard route, two by the direct route.

**Route.** "standard" = `polish_dd.exe` (brake error < 1e-26), then `verify_hp.py`. "direct" = `polish_dd.exe` refused the orbit, and the `branch_dd` point was given to `verify_hp.py` as it is. At m = 1.01 the polisher stops at 1.2e-26 (direction 2) and 1.0e-25 (direction 1), a round-off floor caused by the close encounter; 24 relabelled or rescaled copies of each did not pass either. That limit belongs to the polisher, not to the judge, and neither was changed. In direction 1 the copies at m = 1.02 to 1.05 were refused too, so m = 1.1 is the first point tried there that passed the standard route. T49_dir2_m1.005 was accepted for 2 of 8 copies.

## 7. Independent 24x24 check
`followup_d2.cross_check`, unchanged: central differences of the 50-digit GBS integrator, no double-double Taylor code, no variational equations.

| orbit | stable pairs | elliptic angles (deg) | largest rel. difference of the moduli | symplectic error of M_10 (GBS) | confirmed |
|---|---|---|---|---|---|
| T49_dir1_m1.1 | 3/5 | 32.790, 63.952, 74.968 | 0.0e+00 | 1.9e-26 | yes |
| T49_dir2_m1.005 | 3/5 | 61.224, 61.532, 78.203 | 0.0e+00 | 2.5e-26 | yes |
| T43_dir2_m1.15 | 1/5 | 167.854 | 0.0e+00 | 7.6e-27 | yes |
| T43_dir1_m1.335 | 1/5 | 6.952 | 0.0e+00 | 1.1e-27 | yes |
| T49_dir1_m1.01_direct | 3/5 | 59.805, 62.235, 78.358 | 0.0e+00 | 1.9e-25 | yes |
| T49_dir2_m1.01_direct | 3/5 | 61.396, 62.758, 77.570 | 0.0e+00 | 4.3e-26 | yes |

It was needed: the double-double symplectic error of M_10 is above the 1e-24 warning limit for five of the six orbits (largest 1.6e-22, T49_dir2_m1.01), because of the close encounters.

## 8. Limits
- Two of the four branches end at d_min_norm = 1e-4. That is our limit, not an end of the family.
- T49 dir 1 and T43 dir 1 were stopped by the time limit, not by an obstacle. T43 dir 1 is on its second sheet at m = 1.3334, running back towards m = 1; where it ends is open.
- "No 4/5 or 5/5" holds for the followed ranges and the point spacing used (at most about 0.02 in m), not beyond.
- Only (1, 1, m, m) was studied, not general mass splittings.

## 9. Integrity
SHA-256: 445/445, 575/575 and 627/627 files unchanged; `DMIN_TOL = 1e-4`. Everything written for this step is in `solutions/d2_mass_bifurcation/`. During the run, `solutions/publication_gate/` appeared; it is not part of this step and was not touched.

## 10. Files and commands
`axes.py` (directions), `build_branch.bat`, `run_branches.sh <+1|-1> <seconds>`, `analyse.py`, `summarise.py`, `refine.py` (critical masses, m <-> 1/m), `certify_points.py`, `retry_near_one.py`, `judge_direct.py`, `cross_check.py`, `integrity.py`; results in `data/`, branch points in `branches/`, judged orbits in `verified/orbits/` and `points/*_direct.json`.
