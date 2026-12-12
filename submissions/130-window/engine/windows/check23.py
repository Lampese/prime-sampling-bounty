"""Alternate full rectangle prices and prime main term. Independent of older terminal tables.
T+ and T- are separate upper estimates. C includes the full correction for repeated factors.
"""

from rect23 import *
import arithmetic as ar
import json
from math import comb

HERE = Path(__file__).resolve().parent


def prime(a, b):
    # Four moments, using rational exponent intervals. Eps also covers the wide case.
    wide = b <= 131
    hl = ar.ll(6) if wide else ar.ll(32) / 3
    hu = ar.lu(6) if wide else ar.lu(32) / 3
    m = 1 - ar.el(-hu)
    t = ar.zu(b)
    u = ar.zl(a)

    def moments(x):
        exp = ar.eu(-x)
        v = [1 - exp]
        for j in range(1, 5):
            v.append(j * v[-1] - x**j * exp)
        assert min(v) > 0
        return v

    I0, J = moments(hl), moments(3 * hl)
    val = sum(sum(comb(n, k) * I0[k] * J[n - k] for k in range(n + 1)) / t**n for n in range(5))
    return floor(U * (2 * val / m - 4 * ar.EPS * t / (u - 4 * hu)))


@cache
def plain(r):
    return tuple(
        sorted({(ceil(a / density(r)) - I, ceil(b / density(r))) for a, b in tag.plain(tag.P[:34])})
    )


def three(a, b, r, dc):
    # The first coordinate is the log of the actual short endpoint.
    y0 = Z(a)[0]
    y1 = Z(b)[1]
    z = ar.zu(b)
    assert z >= F(y1) and dc in (375, 376)
    w = F(dc, 1200) * z
    assert w > 40 and 4 * w > z and w + 4 * F(H) < F(y0) and 3 * w < z
    cost = ct = 0
    for u, v in gridded(w, z - 2 * w, F(1, 20)):
        x = lo(u)
        y = sub(y0, hi(v))
        Y = z - u
        assert 2005 < 129 * exp_dn(x) and y > 77
        alpha = count(x, hi(min(F(H), v - w)))
        beta = ordered(y, Y, w, Y, w) + exp_up(negate(div(y, 2)))
        rate = sq(
            (D(1000) / 999) * (1001 / mul(exp_dn(x), alpha) + 2 * exp_up(hi(a / 2) - y)) / beta
        )
        value = min(delta + norm * rate for delta, norm in plain(r))
        assert value >= 0
        cost += ceil(U * 2 * y1 * hi(v - u) * alpha * beta * value / mul(3 * I, DLO))
        ct += 1
    squares = ceil(2 * U * H * y1 * hi(1 / density(r) - 1) / mul(DLO, sub(exp_dn(lo(w)), 1)))
    return ct, cost + squares


def read(f):
    return json.loads((HERE / f).read_bytes())


def schedule():
    at = F(130)
    items = []
    for l, h, r in read("bands23.json"):
        assert at == F(l) < F(h) <= 150 and 34 <= r <= 38 and prod(tag.P[: r + 1]) > ar.eu(F(h))
        items.append((F(l), F(h), r))
        at = F(h)
    assert at == 150 and len(items) == 60
    return items


def evalrow(i, a, b, r):
    if b <= 131:
        from first23 import early

        return early(i, a, b, r)
    dc = 400 if b <= 134 else 375 if b <= 140 else 376
    step = F(1, 64) if b <= 132 else F(1, 48) if b <= 134 else F(1, 32) if b <= 136 else F(1, 24)
    n, t1, t2 = ordinary(a, b, r, dc, step)
    if b <= 134:
        m, c = mixed(a, b, r, F(1, 120))
    else:
        m, c = three(a, b, r, dc)
    return n, t1, t2, m, c


def build(indices):
    items = schedule()
    R = read("rough23.json")
    result = []
    for i in indices:
        a, b, r = items[i]
        p = prime(a, b)
        n, t1, t2, m, c = evalrow(i, a, b, r)
        diff = p - R[i] - max(t1, t2) - c
        line = (i, str(a), str(b), r, n, m, p, R[i], t1, t2, c, diff)
        print("B23", *line, flush=True)
        result.append(line)
    x = min(q[-1] for q in result)
    print(
        "Alternative certificate",
        len(result),
        sum(q[4] for q in result),
        sum(q[5] for q in result),
        "min",
        x,
        flush=True,
    )
    assert x > 0
    return result


if __name__ == "__main__":
    assert __debug__
    build(list(map(int, sys.argv[1:])) if len(sys.argv) > 1 else range(60))
