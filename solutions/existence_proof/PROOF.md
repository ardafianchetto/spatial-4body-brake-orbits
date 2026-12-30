# Full written argument: a collisionless periodic brake orbit of the D2 four-body problem

Status: **computer-assisted proof, not refereed. The computation was confirmed with the CAPD library on 2026-12-31; the argument and the programs have not been reviewed by another person yet.** Every step is written
out so that a reader can check it line by line. Lemma 7 rests on computer output; everything else
is ordinary mathematics. Runs, tests and history: `PROOF_ATTEMPT.md`.

Notation. |.| is the max norm on vectors, ||.|| the induced matrix norm (largest absolute row sum).
q = (x,y,z), v = q', S_xy = x^2+y^2, S_xz = x^2+z^2, S_yz = y^2+z^2, G = 1, all masses 1.

    f_x(q) = -(x/4)(S_xy^(-3/2) + S_xz^(-3/2)),  f_y, f_z by permutation.          (1)
    q'' = f(q),  q(0) = xi,  q'(0) = 0.                                            (2)

h = 3332666184071726067/200000000000000000. c = the vector `x0` of `refined_point.json`, read as
three exact 90-digit decimals. X_r = c + [-r,r]^3. F(xi) = q'(h; xi).

## Statement

There is xi* in X_r, r = 1e-60, with F(xi*) = 0, and it is the only zero of F in X_{1e-12}.
The four-body motion r1 = (x,y,z), r2 = (x,-y,-z), r3 = (-x,y,-z), r4 = (-x,-y,z) built from it
solves Newton's equations for all t, has no collision (all distances > 0.05305), is not planar,
is at rest at t = 0 and t = h, and is periodic with minimal period 2h.

## Lemma 1 (reduction)

*If q solves (2) with all S > 0, then r1..r4 solve the four-body equations.*

Proof. For two bodies exactly two coordinates (a,b) have opposite signs and the third agrees. For
r1 and the partner body, r_partner - r1 has entries -2a, -2b and 0, and length 2 sqrt(a^2+b^2). The
force on r1 is the sum over (a,b) in {(x,y),(x,z),(y,z)} of -2(a,b)/(8 (a^2+b^2)^(3/2)). Its
x-entry is -(x/4)(S_xy^(-3/2)+S_xz^(-3/2)) = f_x; y and z likewise. Each other body is the image of
r1 under a diagonal rotation g in {diag(1,-1,-1), diag(-1,1,-1), diag(-1,-1,1)}. g permutes the
four positions, so the force on g r1 is g times the force on r1, that is g f(q) = (g q)''. QED

## Lemma 2 (two rest times give periodicity)

*Let q solve (2) on [0,h] with S > 0 and q'(h) = 0. Then q extends to all of R, with
q(-t) = q(t) and q(t+2h) = q(t), and the lower bounds of S on [0,h] hold on R.*

Proof. (1) is unchanged under t -> -t. q(-t) and q(t) have the same data at 0, so they agree.
q(h+s) and q(h-s) have the same data at s = 0, so they agree. This extends q to [-h,2h] and, by
repetition, to R. Then q(t+2h) = q(h+(h+t)) = q(h-(h+t)) = q(-t) = q(t). QED

## Lemma 3 (minimal period)

*Suppose also v(t) != 0 for 0 < t < h and q(h) != q(0). Then the minimal period is 2h.*

Proof. q is not constant, so its periods form a group pZ with p > 0, and 2h = kp with k >= 1. As
v(0) = 0, also v(p) = 0. If k >= 3 then 0 < p < h, a contradiction. If k = 2 then p = h and
q(h) = q(0), a contradiction. So k = 1. The same holds for the four labelled bodies, since r1 = q. QED

## Lemma 4 (one step: existence and truncation)

Let B be a box of states (q0,v0), rho > 0, and Rq, Rv positive vectors. Let E be the set of complex
(q,v) with |q_i - q0_i| <= Rq_i, |v_i - v0_i| <= Rv_i for some (q0,v0) in B. *Suppose*

    |S| >= m > 0 on E for each S,   rho(|v0_i| + Rv_i) < Rq_i,   rho sup_E |f_i| < Rv_i.     (3)

*Then for every start in B the solution exists and is analytic for complex |t| < rho, stays in E,
and for 0 <= t = theta rho < rho its Taylor polynomials of degree N in q and v have errors at most
Rq_i theta^(N+1)/(1-theta) and Rv_i theta^(N+1)/(1-theta).*

Proof. Fix the start. |S - S(q0)| <= sum(2|a0|R_a + R_a^2) < S(q0) keeps S in a disc of the right half
plane, where S^(-3/2) is analytic. So f is analytic and Lipschitz on the convex set of (q,v) around
the start. The Picard map (q,v) -> (q0 + int_0^t v, v0 + int_0^t f(q)) along straight segments sends
continuous functions on |t| < rho, analytic inside, with values in that set, to functions of the
same kind, by (3). Its iterates converge uniformly (factorial bound from the Lipschitz constant),
and the limit is the analytic solution. By Cauchy's estimate applied to q - q0 and v - v0, the k-th
coefficients (k >= 1) are at most Rq_i/rho^k and Rv_i/rho^k. Sum the geometric series. QED

The program uses for sup_E|f_i| the bound (|q0_i|+Rq_i)/4 times the sum of the two m^(-3/2).

## Lemma 5 (one step: derivative)

*In Lemma 4 let a >= sup_E ||Df|| and w = sqrt(a) > 0. Let (dq,dv) solve dq' = dv, dv' = Df(q(t))dq,
and N0 = max(|dq(0)|, |dv(0)|/w). Then on |t| < rho: |dq| <= N0 e^(w rho), |dv| <= w N0 e^(w rho), and
the truncation errors are at most these bounds times theta^(N+1)/(1-theta).*

Proof. In the norm n = max(|dq|, |dv|/w): |dq'| <= w n and |dv'|/w <= (a/w) n = w n. Gronwall along
the segment from 0 to t gives n <= N0 e^(w|t|). The equation is linear with analytic coefficients,
so the solution is analytic on the disc. Cauchy's estimate as before. QED

The program uses ||Df|| <= max_i (1/4)[ sum_p m_p^(-3/2) + 3|q_i| sum_p m_p^(-5/2) sum_{l in p} |q_l| ], p running over the two
pairs that contain i, |q_i| replaced by its upper bound on E. This follows from
d f_i/d q_l = -(1/4)[ delta_il sum_p S_p^(-3/2) - 3 q_i q_l sum_{p contains i,l} S_p^(-5/2) ].

## Lemma 6 (many steps)

Let y(t; xi) = (q,v). The program keeps balls P_k containing y(t_k; c) and matrices V_k containing
D_xi y(t_k; xi) for every xi in X. *They stay valid, and y(t_k; xi) lies in B_k = P_k + V_k (X - c).*

Proof. The last claim is the mean value theorem: y(xi) - y(c) = [int_0^1 D y(c + s(xi-c)) ds](xi-c), X is
convex, and an average of matrices in V_k (entrywise intervals) lies in V_k. Induction: Lemma 4 is
applied with B = B_k, which contains P_k's true state as well. So the Taylor polynomial from P_k plus the
error ball contains y(t_{k+1}; c). By the chain rule D y(t_{k+1}) = Phi(y(t_k)) D y(t_k). The step matrix
Phi is enclosed for all states in B_k by Taylor coefficients computed over B_k plus the errors of
Lemma 5, and ball matrix multiplication preserves inclusion. Step ends are exact rationals and the
last one is exactly h. QED

During a step of length s every solution also satisfies |v_i - v_i(t_k)| <= s sup|f_i| and
|q_i - q_i(t_k)| <= s(|v_i(t_k)| + s sup|f_i|). These boxes ("tubes") give the bounds on S for ALL
t in [0,h], not only at the grid points, and the sign checks for v:
- a component v_i whose tube avoids 0 is nonzero on the step;
- if q_i has constant sign on the tube, v_i is strictly monotone there, because
  v_i' = -q_i (positive). If then v_i moves away from 0 after the start of the step, or has not yet
  reached 0 at its end, v_i is nonzero on the step;
- on the first step v(0) = 0, and on the last step v(h) = 0 at a zero of F. Strict monotonicity of some
  v_i gives v != 0 on the rest of that step.

## Lemma 7 (computer output)

*For r = 1e-60 (`main_r1e-60.json`, `repeat_r1e-60.json`) and r = 1e-12 (`box_r1e-12.json`):*

1. all steps satisfy (3), so F is defined and C^1 on a neighbourhood of X_r;
2. with an exact matrix Y and the enclosures of F(c) and DF(X_r),
   K = c - Y F(c) + (I - Y DF(X_r))(X_r - c) lies in the interior of X_r;
3. S_xy > 0.000931035, S_xz > 0.000703685, S_yz > 0.000931045 on [0,h] for every start in X_r;
4. at a zero of F in X_r, v(t) != 0 for 0 < t < h;
5. the enclosure of q(h) for X_r is disjoint from X_r, and x, y, z are nonzero on X_r.

(Neighbourhood in 1: the solution exists on the compact interval [0,h] for every start in the compact
set X_r, and existence and smoothness of the flow are open conditions.)

For r = 1e-60, item 2 is confirmed by `independent_check.py` (own integer arithmetic, no Arb). For
r = 1e-20 it is also confirmed by `real_remainder.py`, which replaces the truncation bounds of
Lemmas 4 and 5 by the real Lagrange remainder.

For r = 1e-20 and r = 1e-12, items 2 to 5 are also confirmed by `capd_check.cpp` with the CAPD library 6.0.0
(`capd_r1e-20.txt`, `capd_r1e-12.txt`), whose integrator does not use Lemmas 4 to 6.

## Lemma 8 (Krawczyk)

*If K is in the interior of X = X_r, then F has exactly one zero in X.*

Proof. Let g(xi) = xi - Y F(xi). As in Lemma 6, F(xi) - F(eta) = M (xi - eta) with M in DF(X), so
g(xi) = c - Y F(c) + (I - Y M)(xi - c) lies in K. So g maps X into X and, by Brouwer, has a fixed point xi*:
Y F(xi*) = 0. Since K is in the interior, for each M in DF(X) and each row i, r times the absolute row sum of
I - YM is < r, so ||I - YM|| < 1. Hence YM and therefore Y are invertible, and F(xi*) = 0. If xi, eta in X are
both zeros, then xi - eta = (I - YM)(xi - eta), so xi = eta. QED

## Proof of the statement

Lemma 7.2 and Lemma 8 give xi* in X_{1e-60} and uniqueness in X_{1e-12}, which contains X_{1e-60}.
By Lemma 7.3 and Lemma 2 the solution is global and 2h-periodic, with S bounded below on R. Lemma 1
gives the four-body solution; its distances are 2 sqrt(S) > 2 sqrt(0.000703685) > 0.05305. Lemmas 7.4,
7.5 and 3 give the minimal period 2h. The vectors r1-r4 = (2x,2y,0), r2-r4 = (2x,0,-2z) and
r3-r4 = (0,2y,-2z) have determinant 16xyz, nonzero at t = 0 by 7.5. So the bodies are not coplanar at
t = 0 and the motion is not planar. QED (subject to Lemma 7)

## What a reviewer has to trust or check

1. Lemmas 1 to 6 and 8: by reading.
2. Lemma 7: that the programs implement (3), Lemma 5 and Lemma 6. Start with `independent_check.py`,
   which needs only the Python standard library (`apriori`, `series`, `evaluate`, `run`). It covers
   items 1 and 2. Items 4 and 5 are checked by `krawczyk.py` and by `capd_check.cpp`. Item 3: `independent_check.py`
   gives its own, weaker bound S > 6.8e-4 (distance > 0.0522).
3. The inclusion property of Arb, python-flint, Python integers and the hardware. `arb_semantics.json`
   records random tests of each operation used, against exact fractions, with 0 violations.
