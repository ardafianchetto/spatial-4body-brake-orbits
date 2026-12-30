"""Checks the python-flint behaviour that the verdicts rely on, against exact fractions.

Every ball is read back exactly (mid and rad as dyadic rationals), so a wrong rounding
direction or a "maybe" comparison that returns True would be seen.
"""
import json
import os
import random
import sys
from fractions import Fraction as Fr

from flint import arb, arb_mat, ctx, fmpq

from rigorous_taylor import ball, conv, horner

HERE = os.path.dirname(os.path.abspath(__file__))


def dy(x):
    m, e = x.man_exp()
    return Fr(int(m)) * Fr(2) ** int(e)


def ends(x):
    m, r = dy(x.mid()), dy(x.rad())
    return m - r, m + r


def has(x, f):
    a, b = ends(x)
    return a <= f <= b


def main():
    ctx.dps = 20
    rnd = random.Random(11)
    bad = {}
    cnt = {}

    def chk(name, ok):
        cnt[name] = cnt.get(name, 0) + 1
        bad[name] = bad.get(name, 0) + (not ok)

    def rq(small=False):
        return Fr(rnd.randint(-10**25, 10**25), rnd.randint(1, 10**25)) * (Fr(1, 10**rnd.randint(0, 12)) if small else 1)

    def rb():
        """random ball and a point of it"""
        c, r = rq(), abs(rq(True))
        x = arb(fmpq(c.numerator, c.denominator)) + ball(arb(fmpq(r.numerator, r.denominator)))
        return x, c + r * Fr(rnd.randint(-100, 100), 100)

    for _ in range(4000):
        c = rq()
        q = fmpq(c.numerator, c.denominator)
        chk("arb(fmpq) encloses", has(arb(q), c))
        s = f"{rnd.randint(0, 9)}." + "".join(rnd.choice("0123456789") for _ in range(60))
        chk("arb(str) encloses", has(arb(s), Fr(s)))
        (x, p), (y, z) = rb(), rb()
        (xa, xb), (ya, yb) = ends(x), ends(y)
        if rnd.random() < 0.3:                      # force overlaps and near ties
            y, z = x + ball(arb(2) ** -rnd.randint(5, 60)), p
            ya, yb = ends(y)
        chk("x < y only if certain", not (x < y) or xb < ya)
        chk("x > y only if certain", not (x > y) or xa > yb)
        chk("x < fmpq only if certain", not (x < q) or xb < c)
        chk("x > fmpq only if certain", not (x > q) or xa > c)
        chk("x > 0 only if certain", not (x > 0) or xa > 0)
        chk("abs(x) < fmpq only if certain", not (abs(x) < q) or max(abs(xa), abs(xb)) < c)
        chk("overlaps False only if disjoint", x.overlaps(y) or xb < ya or yb < xa)
        chk("abs_upper is an upper bound", ends(x.abs_upper())[0] >= max(abs(xa), abs(xb)))
        chk("lower is a lower bound", ends(x.lower())[1] <= xa)
        chk("max encloses", has(x.max(y), max(p, z)))
        chk("min encloses", has(x.min(y), min(p, z)))
        chk("mid is exact", dy(x.mid().rad()) == 0)
        chk("+ - * enclose", has(x + y, p + z) and has(x - y, p - z) and has(x * y, p * z))
        if y > 0 or y < 0:
            chk("/ encloses", has(x / y, p / z))
        if x > 0:
            a, b = ends(x.sqrt())
            chk("sqrt encloses", b >= 0 and max(a, 0) ** 2 <= p <= b * b)
        chk("int power encloses", has(x ** 5, p ** 5))
        t, u = Fr(rnd.randint(1, 3000), 1000), Fr(0)
        term = Fr(1)
        for k in range(1, 60):
            u += term
            term = term * t / k
        lo, hi = ends(arb(fmpq(t.numerator, t.denominator)).exp())
        chk("exp encloses", lo <= u + 2 * term and hi >= u)
    for _ in range(300):
        A, B = [rb() for _ in range(9)], [rb() for _ in range(9)]
        M = arb_mat(3, 3, [a[0] for a in A]) * arb_mat(3, 3, [b[0] for b in B])
        chk("matrix product encloses", all(
            has(M[i, j], sum(A[3 * i + k][1] * B[3 * k + j][1] for k in range(3))) for i in range(3) for j in range(3)))
        chk("conv encloses", has(conv([a[0] for a in A], [b[0] for b in B], 8), sum(A[i][1] * B[8 - i][1] for i in range(9))))
        h, hp = rb()
        chk("horner encloses", has(horner([a[0] for a in A], h, 8), sum(A[i][1] * hp**i for i in range(9))))
    ok = not any(bad.values())
    with open(os.path.join(HERE, "arb_semantics.json"), "w") as f:
        json.dump(dict(passed=ok, cases=cnt, violations=bad), f, indent=1)
    for k in cnt:
        print("ok  " if not bad[k] else "FAIL", k, cnt[k], bad[k])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
