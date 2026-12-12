"""The first eight rows, from the reduced grid description with no former charges."""

from direct19 import *
import json
from pathlib import Path


def grid(data):
    for a, n, d, *opts in data:
        x = F(a)
        step = F(d)
        assert step > 0 and type(n) == int and n >= 1
        for j in range(n):
            yield x, x + step, *opts
            x += step


def early(i, l, h, r):
    assert 0 <= i < 8 and 130 <= l < h <= 131 and r == 34
    t, m = json.loads(Path(__file__).with_name("grids23.json").read_bytes())[i]
    slab = Slab(l, h)
    n = lo1 = hi1 = 0
    at = F(0)
    idx = 1
    for a, b, j, k in grid(t):
        if j != idx:
            assert j == idx + 1 and a <= F(Hlow) * idx / 2 and at >= F(H) * idx / 2
            idx = j
        else:
            assert a == at
        assert 1 <= j <= 3 and 0 <= k < len(tag.rows())
        x, y = cost(Cell(slab, a, b, j), k)
        hi1 += x
        lo1 += y
        n += 1
        at = b
    assert idx == 3 and at >= F(slab.last) / 6
    Y = F(ceil(slab.last * 10**22), 10**22)
    assert Y == F(ceil(Z(h)[0] * 10**22), 10**22)
    w = F(326, 1200) * Y
    z = Y / 3
    assert w > 33 and 4 * w > Y and 2 * z + 4 * F(H) < F(slab.z)
    at = w
    slab.pad = exp_up(2 * (slab.h - slab.l))
    pay = cnt = 0
    fees = tag.mixed_menu()
    for a, b in grid(m):
        assert at == a < b
        at = b
        cell = Marked(slab, a, b, w, z)
        price = cell.d14(select_odd(cell))
        val = min(s * cell.beta1 + t * price for s, t in fees)
        pay += ceil(U * 2 * slab.last * hi(b - a) * cell.alpha * val / (I * vlow))
        cnt += 1
    assert at >= z + F(H)
    squares = ceil(2 * U * H * slab.last * hi(1 / tag.allg - 1) / mul(vlow, sub(exp_dn(lo(w)), 1)))
    return n, hi1, lo1, cnt, pay + squares
