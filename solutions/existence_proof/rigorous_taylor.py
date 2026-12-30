"""Validated C^1 Taylor integrator in ball arithmetic (python-flint / Arb).

Systems handled (q in R^d, "pairs" p = sets of coordinate indices):

    q_i'' = -c * q_i * sum_{p contains i} S_p^(-3/2),   S_p = sum_{i in p} q_i^2

  D2 four-body problem : d = 3, pairs (0,1),(0,2),(1,2), c = 1/4
  planar Kepler problem: d = 2, pairs (0,1),             c = GM = 1

One step from t to t + h, for every start point in a ball box B:

 1. A priori enclosure (Picard, in the COMPLEX time disc |s| <= rho). Radii Rq, Rv
    are accepted only if, with E = {|q-q0| <= Rq, |v-v0| <= Rv} in C^(2d),
        S_p != 0 on E,  rho (|v0| + Rv) < Rq,  rho sup_E |f| < Rv.
    The Picard operator then maps the functions with values in E into themselves,
    so the solution exists, is analytic and stays in E for |s| < rho.
 2. Truncation. Cauchy: the k-th Taylor coefficient of q is <= Rq / rho^k (k >= 1),
    likewise v. Hence |tail after degree N| <= R theta^(N+1)/(1-theta), theta = h/rho.
 3. Variational equation. a >= sup_E ||Df||_inf, w = sqrt(a). In the norm
    max(|dq|, |dv|/w) the linear field has norm <= w, so by Gronwall
    |dq| <= e^(w rho), |dv| <= w e^(w rho) for a unit dq start, and
    |dq| <= e^(w rho)/w, |dv| <= e^(w rho) for a unit dv start. Cauchy again.
 4. The polynomial part is evaluated in ball arithmetic (rounding is enclosed).

Everything that decides acceptance is a certain comparison of Arb balls.
Floats are used only to GUESS rho and the radii.
"""
from operator import mul

from flint import arb, arb_mat, ctx, fmpq


class EnclosureError(RuntimeError):
    pass


class System:
    def __init__(self, dim, pairs, c):
        self.dim = dim
        self.pairs = pairs
        self.c = c  # fmpq
        self.of = [[j for j, p in enumerate(pairs) if i in p] for i in range(dim)]


D2 = System(3, [(0, 1), (0, 2), (1, 2)], fmpq(1, 4))
KEPLER = System(2, [(0, 1)], fmpq(1))


def ball(r):
    """[-r, r] for a nonnegative arb r."""
    return arb(0, r.abs_upper())


def conv(a, b, k):
    return sum(map(mul, a[: k + 1], b[k::-1]), arb(0))


def taylor(sysm, q0, v0, n, columns=False):
    """Taylor coefficients q[i][0..n+1] and, optionally, dq[col][i][0..n+1] for
    the 2d unit start vectors (dq_1..dq_d, dv_1..dv_d)."""
    d, pairs = sysm.dim, sysm.pairs
    c = arb(sysm.c)
    q = [[q0[i], v0[i]] for i in range(d)]
    np_ = len(pairs)
    S = [[] for _ in pairs]
    W = [[] for _ in pairs]
    U = [[] for _ in pairs]
    G = [[] for _ in range(d)]
    ncol = 2 * d if columns else 0
    dq = [[[arb(int(m == i)), arb(int(m == i + d))] for i in range(d)] for m in range(ncol)]
    dS = [[[] for _ in pairs] for _ in range(ncol)]
    dG = [[[] for _ in range(d)] for _ in range(ncol)]
    inv0 = [None] * np_
    three_half = arb(3) / 2
    for k in range(n):
        sq = [conv(q[i], q[i], k) for i in range(d)]
        for j, p in enumerate(pairs):
            S[j].append(sum((sq[i] for i in p), arb(0)))
            if k == 0:
                s0 = S[j][0]
                if not s0 > 0:
                    raise EnclosureError("S_p not certainly positive")
                inv0[j] = 1 / s0
                root = inv0[j].sqrt()
                W[j].append(inv0[j] * root)
                U[j].append(inv0[j] * inv0[j] * root)
            else:
                # P = S^a, a = -A/2 : 2 k S_0 P_k = -sum_{l=1..k} (A l + 2(k-l)) S_l P_{k-l}
                sl = S[j]
                f = inv0[j] / (2 * k)
                w3 = [(3 * l + 2 * (k - l)) * sl[l] for l in range(1, k + 1)]
                W[j].append(-f * sum(map(mul, w3, W[j][k - 1 :: -1]), arb(0)))
                if columns:
                    w5 = [(5 * l + 2 * (k - l)) * sl[l] for l in range(1, k + 1)]
                    U[j].append(-f * sum(map(mul, w5, U[j][k - 1 :: -1]), arb(0)))
        den = (k + 1) * (k + 2)
        for i in range(d):
            G[i].append(sum((W[j][k] for j in sysm.of[i]), arb(0)))
            q[i].append(-c * conv(q[i], G[i], k) / den)
        for m in range(ncol):
            x = dq[m]
            cr = [conv(q[i], x[i], k) for i in range(d)]
            dW = []
            for j, p in enumerate(pairs):
                dS[m][j].append(2 * sum((cr[i] for i in p), arb(0)))
                dW.append(-three_half * conv(U[j], dS[m][j], k))
            for i in range(d):
                dG[m][i].append(sum((dW[j] for j in sysm.of[i]), arb(0)))
                x[i].append(-c * (conv(x[i], G[i], k) + conv(q[i], dG[m][i], k)) / den)
    return q, dq


def horner(co, h, top):
    r = co[top]
    for k in range(top - 1, -1, -1):
        r = r * h + co[k]
    return r


def horner_d(co, h, top):
    """Derivative series: v_k = (k+1) q_{k+1}, k = 0..top."""
    r = (top + 1) * co[top + 1]
    for k in range(top - 1, -1, -1):
        r = r * h + (k + 1) * co[k + 1]
    return r


# ---------------------------------------------------------------- step guess (floats)
def _guess_radii(sysm, q, v, rho):
    c = float(int(sysm.c.p)) / float(int(sysm.c.q))
    d = sysm.dim
    Rv = [0.0] * d
    Rq = [rho * abs(v[i]) for i in range(d)]
    s0 = [sum(q[i] ** 2 for i in p) for p in sysm.pairs]
    for _ in range(60):
        m = []
        for j, p in enumerate(sysm.pairs):
            ms = s0[j] - sum(2 * abs(q[i]) * Rq[i] + Rq[i] ** 2 for i in p)
            if ms <= 1e-3 * s0[j]:
                return None
            m.append(ms ** -1.5)
        nv = [rho * c * (abs(q[i]) + Rq[i]) * sum(m[j] for j in sysm.of[i]) for i in range(d)]
        nq = [rho * (abs(v[i]) + nv[i]) for i in range(d)]
        # absolute slack relative to the largest component: a coordinate or velocity
        # component may pass through zero
        ev, eq = 1e-5 * max(nv), 1e-5 * max(nq)
        done = all(a <= 1.0005 * b + 0.1 * ev for a, b in zip(nv, Rv)) and all(
            a <= 1.0005 * b + 0.1 * eq for a, b in zip(nq, Rq))
        Rv, Rq = nv, nq
        if done:
            return ([1.01 * r + 2 * rho * ev + eq for r in Rq],
                    [1.005 * r + ev for r in Rv])
    return None


def guess_rho(sysm, q, v):
    c = float(int(sysm.c.p)) / float(int(sysm.c.q))
    smin = min(sum(q[i] ** 2 for i in p) for p in sysm.pairs)
    hi = 4.0 * smin**0.75 / c**0.5
    lo = 0.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if _guess_radii(sysm, q, v, mid) is None:
            hi = mid
        else:
            lo = mid
    return 0.95 * lo


# ---------------------------------------------------------------- a priori enclosure
def apriori(sysm, q, v, rho, Rq, Rv):
    """Rigorous check of step 1; returns a >= sup ||Df||_inf and sup|f_i| on E."""
    d = sysm.dim
    c = arb(sysm.c)
    aq = [q[i].abs_upper() + Rq[i] for i in range(d)]
    i32, i52 = [], []
    for p in sysm.pairs:
        s = sum((q[i] * q[i] for i in p), arb(0))
        ds = sum((2 * q[i].abs_upper() * Rq[i] + Rq[i] * Rq[i] for i in p), arb(0))
        m = s - ds
        if not m > 0:
            return None
        r = 1 / m
        i32.append(r * r.sqrt())
        i52.append(r * r * r.sqrt())
    f = [c * aq[i] * sum((i32[j] for j in sysm.of[i]), arb(0)) for i in range(d)]
    for i in range(d):
        if not (rho * (v[i].abs_upper() + Rv[i]) < Rq[i] and rho * f[i] < Rv[i]):
            return None
    a = arb(0)
    for i in range(d):
        row = sum((i32[j] for j in sysm.of[i]), arb(0))
        for j in sysm.of[i]:
            row += 3 * aq[i] * i52[j] * sum((aq[l] for l in sysm.pairs[j]), arb(0))
        a = a.max(c * row)
    return a.abs_upper(), [x.abs_upper() for x in f]


def find_enclosure(sysm, q, v):
    d = sysm.dim
    qf = [float(x.mid()) for x in q]
    vf = [float(x.mid()) for x in v]
    rho = guess_rho(sysm, qf, vf)
    for _ in range(40):
        g = _guess_radii(sysm, qf, vf, rho)
        if g is not None:
            Rq = [arb(x) for x in g[0]]
            Rv = [arb(x) for x in g[1]]
            res = apriori(sysm, q, v, arb(rho), Rq, Rv)
            if res is not None:
                return rho, Rq, Rv, res[0], res[1]
        rho *= 0.8
    raise EnclosureError("no a priori enclosure found (box too wide?)")


def step_guess_h(rho, theta):
    """Dyadic step with a short mantissa, so that time bookkeeping is exact."""
    m, e = (rho * theta).hex().split("p")
    m = float.fromhex(m + "p0")
    m = int(m * 2**20)
    e = int(e) - 20
    return fmpq(m) * (fmpq(2) ** e if e >= 0 else 1 / fmpq(2) ** (-e))


def integrate(sysm, q0, t_end, n, theta, box=None, rigorous=True, variational=True,
              on_step=None, max_steps=20000):
    """Integrate from rest or from (q0, v0) = q0 (2d list) to t_end (fmpq).

    q0  : 2d arbs, the start point (or a tiny ball around it)
    box : None, or 2d arbs giving X - x0 (ball deviations, zero-centred). The state of
          every start in x0 + box is enclosed by the mean value form
          y(t; X) in y(t; x0) + V(t; X) (X - x0), V over the whole (convex) box.
    rigorous=False strips all radii after every step (plain high precision numerics).
    Returns dict(point, V, steps, min_S, ...).
    """
    d = sysm.dim
    D = 2 * d
    y = list(q0)
    V = arb_mat(D, D, [arb(int(i == j)) for i in range(D) for j in range(D)])
    dev = arb_mat(D, 1, box) if box is not None else None
    t = fmpq(0)
    steps = 0
    min_S = [None] * len(sysm.pairs)
    while t < t_end:
        if steps >= max_steps:
            raise EnclosureError("too many steps")
        if dev is not None:
            w = V * dev
            B = [y[i] + w[i, 0] for i in range(D)]
        else:
            B = y
        rho, Rq, Rv, a, fsup = find_enclosure(sysm, B[:d], B[d:])
        h = step_guess_h(rho, theta)
        last = t + h >= t_end
        if last:
            h = t_end - t
        H = arb(h)
        th = H / arb(rho)
        if not th < 1:
            raise EnclosureError("theta >= 1")
        tail = th ** (n + 1) / (1 - th)
        # --- point
        if dev is not None or not variational:
            qs, _ = taylor(sysm, y[:d], y[d:], n)
            dqs = None
        else:
            qs, dqs = taylor(sysm, y[:d], y[d:], n, columns=True)
        ynew = [horner(qs[i], H, n) for i in range(d)] + [horner_d(qs[i], H, n) for i in range(d)]
        # --- derivative over the box
        if variational:
            if dqs is None:
                _, dqs = taylor(sysm, B[:d], B[d:], n, columns=True)
            P = [[None] * D for _ in range(D)]
            for m in range(D):
                for i in range(d):
                    P[i][m] = horner(dqs[m][i], H, n)
                    P[i + d][m] = horner_d(dqs[m][i], H, n)
        if rigorous:
            for i in range(d):
                ynew[i] += ball(Rq[i] * tail)
                ynew[i + d] += ball(Rv[i] * tail)
            if variational:
                w = a.sqrt()
                g = (w * arb(rho)).exp() * tail
                for i in range(d):
                    for m in range(d):
                        P[i][m] += ball(g)
                        P[i + d][m] += ball(g * w)
                        P[i][m + d] += ball(g / w)
                        P[i + d][m + d] += ball(g)
        # --- real-time bounds on the whole step [t, t+h]
        rq = [H * (B[i + d].abs_upper() + H * fsup[i]) for i in range(d)]
        tube_q = [B[i] + ball(rq[i]) for i in range(d)]
        tube_v = [B[i + d] + ball(H * fsup[i]) for i in range(d)]
        for j, p in enumerate(sysm.pairs):
            s = sum((tube_q[i] * tube_q[i] for i in p), arb(0)).lower()
            min_S[j] = s if min_S[j] is None else min_S[j].min(s)
        info = dict(k=steps, t0=t, t1=t + h, last=last, box0=B, tube_q=tube_q, tube_v=tube_v)
        if not rigorous:
            ynew = [x.mid() for x in ynew]
        y = ynew
        if variational:
            V = arb_mat(D, D, [x for r in P for x in r]) * V
            if not rigorous:
                V = arb_mat(D, D, [x.mid() for x in V.entries()])
        t = t_end if last else t + h
        steps += 1
        if on_step is not None:
            box1 = y
            if dev is not None:
                w = V * dev
                box1 = [y[i] + w[i, 0] for i in range(D)]
            info.update(point=y, V=V, box1=box1)
            on_step(info)
    out = dict(point=y, V=V, steps=steps, min_S=min_S)
    if dev is not None:
        w = V * dev
        out["box"] = [y[i] + w[i, 0] for i in range(D)]
    return out
