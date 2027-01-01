# Collisionless periodic brake orbits of the spatial four-body problem

Data, programs and paper for a numerical catalogue of 68 periodic orbits of the spatial Newtonian four-body problem in which all four bodies start from rest and come to rest again after half a period. Each orbit is verified over a full period with 50-digit arithmetic and no symmetry assumption; all of them are linearly unstable. The paper also proves that a symmetry of order four between the two rest points forces double Floquet multipliers, and gives a computer-assisted existence proof (CAPD::DynSys) for one collisionless orbit of the catalogue (T* = 33.3267).

- Paper: [paper/main.pdf](paper/main.pdf)
- DOI: [10.5281/zenodo.25804209](https://doi.org/10.5281/zenodo.25804209)
- Repository: https://github.com/ardafianchetto/spatial-4body-brake-orbits
- Showcase in the browser: https://ardafianchetto.github.io/spatial-4body-brake-orbits/ (animated view of all 68 orbits, and of a linearly stable one from a second preprint, [10.5281/zenodo.25844056](https://doi.org/10.5281/zenodo.25844056))
- 3D viewer with measurements for seven of these orbits: https://ardafianchetto.github.io/spatial-4body-brake-orbits/viewer/

## Check the orbits yourself

Needs Python 3.9 or newer and mpmath.

    pip install mpmath
    python verify_standalone.py             # 3 showcase orbits, 2 with unequal masses, the 15 printed initial conditions
    python verify_standalone.py --all       # all 75 orbits
    python verify_standalone.py --theorem   # Theorem 3 on two orbits

On a 12-thread desktop processor the modes take about 10, 25 and 45 seconds; with fewer cores allow a few minutes. Each ends with `PASSED` or `FAILED`. The program shares no code with the programs that found and accepted the orbits.

## Repeat the computations of the existence proof

In `solutions/existence_proof/`, on Ubuntu (also under WSL). The script downloads and builds the CAPD library, version 6.0.0, and stops if the commit is not the recorded one. `sudo bash capd_setup_and_run.sh all` does everything in one command; the single steps are:

    sudo bash capd_setup_and_run.sh deps
    bash capd_setup_and_run.sh build
    bash capd_setup_and_run.sh run      # about 1 minute; expected: ALL_FIVE_CHECKS_PASS and, for the shifted box, NO_ZERO_IN_BOX

`PROOF.md` holds the full argument, `PROOF_ATTEMPT.md` the runs, tests and history. The paper is an unrefereed preprint, and no outside expert has reviewed the proof yet; the reduction argument and the CAPD driver code are included in full for such a review.

## What is counted

| set | orbits | list |
|---|---|---|
| catalogue | 68 | `solutions/catalog_merge/manifest_main.json` |
| addendum, T* = 54.84 | 1 | `solutions/catalog_merge/addendum/subthreshold_close_approach.json` |
| verified points of the mass families (1, 1, m, m) | 6 | `solutions/publication_gate/manifest_bifurcation.json` |

The addendum orbit misses the limit d_min/R > 1e-4 (it has 5.99e-5) and is not part of the 68. `registry_extended.json` lists 39 more verified orbits from trial continuations. They serve only as a control group in Section 3.4 of the paper. One of them, `A_T55_h34_return1`, has equal masses; it is the orbit with T* = 55.40 named under Limitations (`solutions/stability_hunt/stage1_hierarchical/orbits/A_T55_h34_return1.json`).

## Orbit files

JSON with `masses`, `T`, `positions` and `velocities` (all zero), G = 1. The fields `masses_hp`, `T_hp` and `positions_hp` hold the same values as strings with 32 significant digits; use these for any precise integration. Periods of orbits with different masses must be compared through T_inv, not T*.

## Folders

- `paper/` source and PDF. It reads its tables and figures from `solutions/publication_gate/`.
- `src/` C++ programs for search, continuation, polishing and variational equations; `build.bat` compiles them with MSVC on Windows, except the scan of the D2 problem, `search_d2.cpp`, which `build_d2/build_d2.bat` compiles. Both programs for the search need `libomp140.x86_64.dll`; `build.bat` copies it to `build/`, from where it can be copied to `build_d2/`.
- `verifier/` Python programs; `verify_hp.py` is the 50-digit program that accepts or rejects an orbit.
- `solutions/` orbits, manifests, tables, figures and audit results.
- `tests/` tests of the programs. Some need the compiled programs or search output that is not included.
- `AUDIT_v1.md`, `AUDIT_v2.md`, `ASYMMETRY_EXTREME.md` earlier reports. They describe the first 55 orbits, before the scan of the D2 problem.

`solutions/publication_gate/preflight.py` recomputed all results and generated the tables in the working directory of the project. It also compares files that are not included here, such as compiled programs, so it does not pass in this package. `verify_standalone.py` is the check meant for readers.

`SHA256SUMS` lists the checksum of every file (`sha256sum -c SHA256SUMS`).

## License

Programs: MIT (`LICENSE`). Data, figures and paper: CC BY 4.0 (`LICENSE-DATA`). To cite, see `CITATION.cff`.
