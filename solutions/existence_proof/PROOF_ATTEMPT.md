# Existence of the T* = 33.3267 D2 brake orbit: runs, tests and history of the proof

Status: **computer-assisted proof, not refereed. The computation was confirmed with the CAPD library on 2026-12-31; the argument and the programs have not been reviewed by another person yet.** The interval
Newton (Krawczyk) test passed. Nobody other than the author of this code has checked the
argument or the programs.

The full argument, lemma by lemma, is in `PROOF.md`. All numbers below come from the JSON files in this folder; `results.json` collects them.

## 1. Claim

Let h = 3332666184071726067 / 200000000000000000 (= 16.663330920358630335, the 20-digit T/2).
Let c be the 90-digit decimal vector `x0` in `refined_point.json`:

    c = (2.470033107235736039160214918483098749515..., 2.453551592843246670062168047506921627367...,
         1.346501491658508852569875208871866991715...)

and X_r = c + [-r, r]^3. Then:

1. X_r with r = 1e-60 contains a start point x* for which the equal-mass (m = G = 1) D2
   four-body solution started at rest is again at rest at t = h.
2. x* is the only such point in the larger box r = 1e-12.
3. On all of R this solution is collisionless; the smallest pair distance is > 0.05305.
4. It is periodic with minimal period 2h, and not planar.

h is fixed, so the energy of the solution is close to -1 but not exactly -1 (about
-1 + 2.6e-21). Scaling gives the member with E = -1; its period differs from 2h by
about 1.3e-19, below the last printed digit of 33.326661840717260670.

## 2. Reduction (written argument)

Bodies: r1 = (x,y,z), r2 = (x,-y,-z), r3 = (-x,y,-z), r4 = (-x,-y,z).

**Reduced equations.** Two bodies differ in the sign of exactly two coordinates. If these are
(a,b), their squared distance is 4(a^2 + b^2) and their difference vector is -2 times the
(a,b) part of the first position. Summing the three attractions on r1:

    x'' = -(x/4) [ (x^2+y^2)^(-3/2) + (x^2+z^2)^(-3/2) ]     (y, z by permutation).

Each distance type occurs for two pairs and contributes 2 / (2 sqrt(a^2+b^2)), so

    E = 2 (x'^2 + y'^2 + z'^2) - [ (x^2+y^2)^(-1/2) + (x^2+z^2)^(-1/2) + (y^2+z^2)^(-1/2) ].

**Invariance.** The rotations diag(1,-1,-1), diag(-1,1,-1), diag(-1,-1,1), each combined with
the matching double transposition of the equal-mass bodies, are symmetries of the 24D system.
Their common fixed set is the space of configurations above. By uniqueness of solutions, a
solution that starts in it (positions and velocities) stays in it. Conversely, a solution of the
reduced equations gives, by the computation above, a solution of the full 24D equations.

**Periodicity.** Let the start be at rest and v(h) = 0. The equations are invariant under
t -> -t. A solution at rest at t = 0 is therefore even in t, and one at rest at t = h
satisfies q(h+s) = q(h-s). Hence q(t+2h) = q(-t) = q(t). So F(x) := v(h; x) = 0 is enough.

**No collision.** S_xy = x^2+y^2 etc. are bounded below on [0,h] and, by the two reflections,
on R. The pair distances are 2 sqrt(S).

**Not planar.** det(r1-r4, r2-r4, r3-r4) = +-16 xyz, or directly: r1..r4 lie in one plane iff
xyz = 0. All three coordinates of every point of X_r are nonzero, so the bodies are not
coplanar at t = 0.

**Minimal period.** If the minimal period were 2h/k with k >= 3, or k = 2, then v would vanish
at 2h/k, because v(0) = 0. For k >= 3 this time lies in (0,h). The program shows that at the
zero of F some velocity component is nonzero at every time in (0,h). For k = 2 it would require
q(h) = q(0). The enclosure of q(h) is disjoint from X_r.

**Corollary (swap symmetry).** The enclosure of q(h) for the 1e-60 box, with x and z swapped,
lies inside the 1e-12 box (`swapped_end_point_in_uniqueness_box`). By time reversal q(h) is
itself a zero of F, and so is its swap, because the equations are invariant under coordinate
permutations. Uniqueness then gives (z,y,x)(h) = (x,y,z)(0) exactly.

## 3. Rigorous integration (`rigorous_taylor.py`, Arb balls)

One step from t to t+h_k, for all states in a ball box B:

1. **A priori box (Picard).** For radii Rq, Rv let E = {|q-q0| <= Rq, |v-v0| <= Rv} in C^6.
   The program checks, with certain ball comparisons, that S is nonzero on E, and that
   rho(|v0|+Rv) < Rq and rho sup_E|f| < Rv. The Picard operator then maps analytic functions
   on |s| < rho with values in E into the same set. The solution therefore exists, is analytic
   and stays in E on the COMPLEX disc |s| < rho.
2. **Truncation.** Cauchy's estimate on that disc bounds the k-th coefficient by R/rho^k. The
   tail after degree N is at most R theta^(N+1)/(1-theta), theta = h_k/rho.
3. **Variational equations.** a >= sup_E ||Df||_inf, w = sqrt(a). In the norm
   max(|dq|, |dv|/w) the linear field has norm <= w, so Gronwall bounds the solution on the
   disc by exp(w rho) times its start. Cauchy's estimate bounds the tail as in 2.
4. **Rounding** is enclosed by ball arithmetic. Times are exact rationals.

**Dependence on the box.** y(t; X) is enclosed by y(t; c) + V(t; X)(X - c) (mean value theorem,
X convex), where V(t; X) encloses the derivative for every start in X. V is the product of the
6x6 step matrices, each computed over the whole enclosure of y(t; X). No QR/Lohner frame was
needed: a 40-digit, order-40 run ended with radii of 1e-28 to 1e-27, a loss of about 13 digits.

Floats are used only to guess rho and the radii. A bad guess can make a check fail, never pass.

**Krawczyk test.** Y is an approximate inverse of DF (any exact matrix is allowed),

    K(X) = c - Y F(c) + (I - Y DF(X)) (X - c).

K(X) in int X gives exactly one zero of F in X.

## 4. Second verifier (`independent_check.py`)

It uses only the Python standard library: fixed-point balls on integers, no Arb, no shared code.
It integrates the three columns of dy/dx0 directly, uses its own step control and computes the
Krawczyk image in exact fractions. It uses the same theorem (complex Picard box plus Cauchy
estimate) and was written by the same author, so it guards against library and coding errors,
not against an error in the argument of section 3.

### Third check: another truncation bound (`real_remainder.py`)

This run does not use the complex disc or Cauchy's estimate. It proves a real Picard box E for
each step and bounds the truncation error by the classical Lagrange remainder: the
(n+1)-th Taylor coefficient evaluated in ball arithmetic over all of E, for the state and for the
variational equations. It shares Arb, the coefficient recurrences and the Picard inequality check
with `rigorous_taylor.py`.

    real_remainder_r1e-20            order 30, 1628 steps: CONTAINED, image 2.45e-29, contraction 2.45e-9
    real_remainder_negative_shift10  order 30, 1628 steps: NO_ZERO_IN_BOX

An error specific to the Cauchy estimate would therefore not explain the positive result.

### Attack on the bounds (`real_remainder.py --audit`, `bound_audit.json`)

- 186480 computed Taylor coefficients at 148 states of the orbit were compared with the claimed
  Cauchy and Gronwall bounds: 0 violations, largest ratio 0.994.
- 8 start points in the 1e-12 box, 5 of them corners, ended inside the published enclosure.
- 2000 random radii: the ball constructor always enclosed them.

These are spot checks, not proofs.

Step sizes: `rigorous_taylor.py` often rejects its first guess of rho and shrinks it (by a factor
1.25 to 169, mean 9.3). This costs steps but not rigor. It also explains why the third check needs
only 1628 steps although its nominal theta is smaller.

## 5. Results

| run | verifier | r | order | theta | precision | image | contraction | steps | verdict |
|---|---|---|---|---|---|---|---|---|---|
| `main_r1e-60` | Arb | 1e-60 | 90 | 0.13 | 90 digits | 2.42e-70 | 2.45e-49 | 1768 | CONTAINED |
| `repeat_r1e-60` | Arb | 1e-60 | 76 | 0.08 | 100 digits | 5.12e-74 | 2.44e-49 | 2874 | CONTAINED |
| `box_r1e-20` | Arb | 1e-20 | 42 | 0.13 | 45 digits | 8.47e-28 | 2.45e-09 | 1768 | CONTAINED |
| `box_r1e-12` | Arb | 1e-12 | 36 | 0.13 | 40 digits | 2.45e-13 | 2.45e-01 | 1768 | CONTAINED |
| `box_r1e-9` | Arb | 1e-9 | 36 | 0.13 | 40 digits | 2.45e-07 | 2.45e+02 | 1778 | INCONCLUSIVE |
| `negative_shift10_r1e-20` | Arb | 1e-20 | 42 | 0.13 | 45 digits | 1.00e-19 | 2.45e-09 | 1768 | NO_ZERO_IN_BOX |
| `independent_r1e-60` | integers | 1e-60 | 86 | 0.125 | 320 bits | 5.28e-68 | 1.12e-27 | 656 | CONTAINED |
| `independent_r1e-20` | integers | 1e-20 | 40 | 0.125 | 170 bits | 1.88e-26 | 4.08e-08 | 656 | CONTAINED |
| `independent_r1e-12` | integers | 1e-12 | 40 | 0.125 | 170 bits | 4.08e-12 | 4.08e+00 | 656 | INCONCLUSIVE |
| `independent_r1e-13` | integers | 1e-13 | 40 | 0.125 | 170 bits | 4.08e-14 | 4.08e-01 | 656 | CONTAINED |
| `independent_negative_shift10` | integers | 1e-20 | 40 | 0.125 | 170 bits | 1.00e-19 | 4.08e-08 | 656 | NO_ZERO_IN_BOX |

In the two shifted runs the centre is moved by 10 r in each coordinate.

"image" is the largest upper bound of |K(X) - c|; the test needs image < r in every coordinate.
"contraction" is an upper bound of ||I - Y DF(X)||_inf.

- Certified lower bounds: S_xy > 0.000931035, S_xz > 0.000703685, S_yz > 0.000931045
  (r = 1e-60 run). They give pair distances > 0.061025, 0.053054, 0.061026.
- At r = 1e-9 the test is inconclusive. The reason is the width of DF(X): its radius is about 6
  while DF has the smallest singular value 0.07. This is a limit of the unpreconditioned ball
  product for V, not evidence against the zero.
- The second verifier fails at r = 1e-12 for the same reason and passes at r = 1e-13. The
  uniqueness radius 1e-12 rests on the Arb run and on the CAPD run `capd_r1e-12.txt`.

Numerical data (not rigorous): det DF = -119.407, singular values 3750.2, 0.4539, 0.0702,
condition number about 7e4 (infinity norm). Newton residuals: 5.9e-13, 9.6e-25, 9.8e-42,
2.8e-63, 3.1e-86, 6.4e-108. The first one is 5.9e-13 because `refine.py` reads the 20-digit
table at double precision; the later steps remove this.

## 6. Tests (`test_integrator.py`, `tests.json`): all passed

| test | what it checks |
|---|---|
| kepler | e = 0.9, two revolutions: exact solution (70 digits) inside the ball after each of 2626 steps |
| kepler_box | start box: exact solutions from 4 corners inside the enclosure after each of 781 steps |
| homothetic | x = y = z, exact cycloid solution of the D2 system itself, 188 steps (overlap test) |
| identities | V f(y0) = f(y(t)), scaling tangent, V^T J V = J, energy; t = 9, past the close approach |
| full24 | raw 24D equations, no symmetry, t <= 3: difference 3.0e-36 |
| full24_half | same up to t = h: difference 2.0e-28, final 24D speed components < 1e-41 |
| accel | reduced forces = 24D forces in exact rational arithmetic, 50 random points |
| fixedpoint | integer ball primitives of the second verifier, 15000 random cases |
| arb_semantics | 22 library properties the verdicts rely on, against exact fractions (`test_arb_semantics.py`): 0 violations |
| broken | removing the truncation bound is detected (13 of 466 steps inside) |
| shifted box | centre moved by 10 r: both verifiers report NO_ZERO_IN_BOX, no existence claim |

Changes made to tests while developing, for the record:
- kepler: the reference solution was first computed too coarsely (93 of 2626 steps failed).
  The reference now uses 70 digits and the containment criterion became stricter. In the same
  edit a side limit on the ball radius was relaxed from 1e-25 to 1e-15: the balls grow to 1.1e-19
  in two revolutions at e = 0.9. That limit only checks that the balls are not uselessly wide.
- kepler_box: start box reduced from 1e-6 to 1e-12 and order raised from 25 to 40, because no a
  priori box was found with the first choice.
- broken: order and time span were changed twice, because the first settings either failed to
  integrate or had a true truncation error too small to be detected.
- krawczyk.py: the first nonzero-velocity check failed on steps 1 and 1766 (velocity close to
  zero next to a brake point). It now also uses the constant sign of an acceleration component.
  All runs in the table use the final code.
- full24_half: failed at 1.5e-19 against a limit of 1e-20 with order 32. The difference includes
  the radius of the reference ball. Order 42 passes; the limit was not changed.

## 7. What is rigorous and what is not

Rigorous, if the argument, the code, Arb/python-flint, Python and the hardware are correct:
the inclusions K(X) in int X, the bounds on S, nonzero velocity on (0,h), q(h) not in X,
xyz != 0. The steps of section 2 are written proofs.

Numerical only: the Newton refinement (it only supplies the centre c), the 24D comparison runs,
det DF and the condition number as printed in section 5, the Floquet value max|lambda| = 2.3e9.

## 8. Open points

- Review of sections 2 and 3 and of the code by another person.
- The check with an established validated integrator was run on 2026-12-31: CAPD 6.0.0 (commit
  693998cd6d73a0c4e1b141bfb79fcad1c40c3cbe), g++ 15.2.0 with -O2, CMake 4.2.3, GMP 6.3.0, MPFR 4.2.2, Ubuntu 26.04 under WSL, 200 bits, order 40, 228 steps, about 50 s. `capd_check.cpp` repeats all five checks: Krawczyk image, nonzero velocity
  on (0,h), no collision, q(h) != q(0), xyz != 0. Box r = 1e-20: ALL_FIVE_CHECKS_PASS, image 4.01e-27, distances > 0.0532.
  Box shifted by 10 r: NO_ZERO_IN_BOX. All nine entries of DF from `main_r1e-60.json` lie inside the CAPD enclosures.
  Further CAPD runs, same five checks:

  | file | r | bits | order | tolerance | steps | image | verdict |
  |---|---|---|---|---|---|---|---|
  | `capd_r1e-20.txt` | 1e-20 | 200 | 40 | 1e-35 | 228 | 4.01e-27 | ALL_FIVE_CHECKS_PASS |
  | `capd_repeat_r1e-20.txt` | 1e-20 | 300 | 28 | 1e-38 | 580 | 2.52e-29 | ALL_FIVE_CHECKS_PASS |
  | `capd_r1e-30.txt` | 1e-30 | 260 | 50 | 1e-48 | 276 | 4.30e-40 | ALL_FIVE_CHECKS_PASS |
  | `capd_r1e-12.txt` | 1e-12 | 200 | 40 | 1e-35 | 228 | 1.99e-13 | ALL_FIVE_CHECKS_PASS |
  | `capd_r1e-10.txt` | 1e-10 | 200 | 40 | 1e-35 | 228 | 1.99e-9 | INCONCLUSIVE (box too large) |

  The driver program `capd_check.cpp` has the same author as the other programs.
- No statement is made about stability, about other orbits, or about uniqueness outside the
  1e-12 box.
- A QR (Lohner) frame would enlarge the uniqueness box. It is not needed for existence.

## 9. Reproduce

Python 3.15.2, venv `%USERPROFILE%\.venvs\existence-proof`: python-flint 0.9.0, mpmath 1.4.1.

    python refine.py                                  # about 4 min, writes refined_point.json
    python krawczyk.py --radius 1e-60 --dps 90 --order 90 --theta 0.13 --out main_r1e-60.json
    python independent_check.py --radius-exp 20 --out independent_r1e-20.json   # about 10 s
    python test_integrator.py                         # about 45 s
    python real_remainder.py --out real_remainder_r1e-20.json   # about 1 min
    python real_remainder.py --audit --out bound_audit.json     # about 1.5 min
    python summarize.py
