# Verified Sub-Threshold Close-Approach Addendum (d_min < 1e-4)

**Not part of the main catalogue. `verify_hp.py` returns INVALID, only because d_min_norm is not > 1e-4.** "Verified" means: all its other conditions hold.

| `d2_m1_T54.83913358_d0.00006` | value | limit |
|---|---|---|
| T* / T_inv | 54.8391335775 / 4.5699277981 | |
| **d_min_norm** | **5.987127e-05** | **> 1e-4: FAILS** |
| closure_pos_err_hp | 5.47e-27 | < 1e-20 |
| closure_vel_err_hp | 1.57e-26 | < 1e-20 |
| brake_err_hp | 1.78e-27 | < 1e-22 |
| energy_rel_drift_hp | 4.88e-30 | < 1e-24 |
| com_err_hp | 1.02e-32 | < 1e-29 |
| 3D / primitive | True / True | |

Spatial group D2, with the T/2 shift D2d. stable_pairs 3/5, max_mod 532.1888921.
Pairs: real 532.18889 and 217.14848; elliptic 64.784860 deg (symmetry doublet) and 92.580937 deg.

Symplectic precision (relative, limit 1e-24):

| source | M | M_10 |
|---|---|---|
| double-double Taylor, t = 0 | 1.7e-24 (above) | 4.1e-24 (above) |
| double-double Taylor, T/2 | 2.0e-24 (above) | |
| 24x24 GBS differences, 50 digits | 1.9e-26 | 1.3e-26 |

The dd run loses digits in the close encounter and carries a warning. The GBS run has none and gives the same pair types and the same moduli to double precision (rel. diff 0.0e+00).

Evidence: `solutions/d2_scan_1024/rescue_T54/` (`RESCUE_REPORT.md`, `record.json`).
