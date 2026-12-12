"""Alternative certificate of the ordinary and marked rectangles on [130,131].

Evaluate (9), (D8)/(D17) and (D14) before the cancellations in (19).
The input polynomials, kernels, step profiles, averaged Farey moments,
L18 and z partitions are shared with the main proof. Cell charges, rates,
limits and grouped coefficients are not used.
Only Python's standard library is required.
"""

from decimal import Decimal as D, Context, setcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from functools import cache
from math import ceil, floor, gcd, prod, comb, log
from collections import Counter
import tags19 as tag
from tags19 import A, B, C, load, I

up = Context(prec=52, rounding=ROUND_CEILING)
down = Context(prec=52, rounding=ROUND_FLOOR)
setcontext(up)


def lo(x):
    a = F(x)
    return down.divide(D(a.numerator), D(a.denominator))


def hi(x):
    a = F(x)
    return D(a.numerator) / a.denominator


def exp_up(x):
    return x.exp().next_plus()


def exp_dn(x):
    return x.exp().next_minus()


def log_dn(x):
    assert x > 0
    return x.ln().next_minus()


def sq(x):
    assert x >= 0
    return x.sqrt().next_plus()


def root(x, n):
    assert x > 0 and n in (2, 4, 6)
    if n == 2:
        return sq(x)
    if n == 4:
        return sq(sq(x))
    return exp_up(x.ln().next_plus() / 6)


def sub(x, y):
    return down.subtract(x, y)


def mul(x, y):
    return down.multiply(x, y)


def div(x, y):
    return down.divide(x, y)


def pw(x, k):
    return down.power(x, k)


def negate(x):
    return x.copy_negate()


def lam(n):
    return F(1) - F(1, 6**n)


H = D(6).ln().next_plus()
Hlow = D(6).ln().next_minus()
V = hi(F(5, 6))
vlow = lo(F(5, 6))
two = lo(F(17, 6))
den = lo(F(85, 36))
eps = D("4.977e-8")
Q = 10**16
U = 10**13
assert H < D("1.792")
# DIFF and SUM are the two rows in (L18), independently indexed by floor(U).
DIFF = {
    i: a
    for i, a in enumerate(
        (
            56,
            51,
            48,
            44,
            40,
            37,
            32,
            31,
            28,
            27,
            28,
            27,
            26,
            22,
            20,
            19,
            18,
            18,
            17,
            17,
            17,
            17,
            17,
            17,
            17,
        ),
        5,
    )
}
SUM = {
    i: a
    for i, a in enumerate(
        (
            183,
            97,
            64,
            49,
            44,
            44,
            41,
            38,
            35,
            41,
            29,
            27,
            25,
            25,
            26,
            31,
            30,
            31,
            37,
            44,
            45,
            45,
            59,
            68,
        ),
        6,
    )
}


def count(x, h):
    # Integrate 1/(x-t) on [0,h], with a quadratic remainder.
    assert 0 < h <= 3 * H and x - h >= 33
    error = eps if sub(x, h) >= 35 else D("6.076e-7")
    u = exp_dn(negate(h))
    y = sub(x, h)
    a = 1 - u
    b = 1 - mul(down.add(1, h), u)
    c = 2 - mul(down.add(down.add(2, mul(2, h)), mul(h, h)), u)
    assert min(a, b, c) > 0
    return a / x + b / pw(x, 2) + c / mul(pw(x, 2), y) + 2 * error / y


@cache
def shapes(j):
    return [tuple(map(hi, a[str(j)])) for a in load("shapes19.json")]


@cache
def menu(key):
    d, cs = tag.polynomial_packet(key)
    return hi(d), tuple((r, *map(hi, v)) for r, *v in cs)


@cache
def plan(key):
    d, cs = menu(key)
    return float(d), [(r, *map(float, v)) for r, *v in cs]


@cache
def wheels():
    def ratio(W):
        return F(sum(gcd(k, W) == 1 for k in range(W)), W)

    out = []
    for W, D0 in [(1, 6), (2, 1), (2, 3), (3, 2), (6, 1), (6, 5), (10, 3), (30, 1), (210, 1)]:
        assert gcd(W, D0) == 1 and W * D0 in (6, 2, 30, 210)
        out.append((W, D0, ratio(W), ratio(D0)))
    return out


@cache
def steps():
    data = {}
    profiles = load("w17.json")
    for J, lines in load("slope17.json"):
        assert 65536 <= J <= 2**26
        for i, (gi, _) in enumerate(profiles):
            assert 100 <= gi <= 150
            data[J, i] = (hi(F(gi, 100)), *(hi(F(v, 10**25)) for v in lines[i]))
    return data


@cache
def moments():
    return {J: tuple(hi(F(v, 10**6)) for v in m) for J, *m in load("moments12.json")}


def Z(t):
    # The endpoints are terminating decimals in [130,131].
    x = lo(t)
    assert x == hi(t)
    return sub(sub(x, (x - 1).ln().next_plus()), D("1e-10")), x - log_dn(x - 1) - D("1e-10")


class Slab:
    def __init__(self, l, h):
        self.l = lo(l)
        self.h = hi(h)
        assert 130 <= l < h <= 131 and self.l == hi(l) and self.h == lo(h)
        self.z, self.Z = Z(l)
        self.last = Z(h)[1]
        self.X = exp_dn(self.z)
        self.p = exp_up(self.l)
        self.plo = exp_dn(self.l)
        self.margin = div(self.h - self.l, 4)
        assert self.margin == (self.h - self.l) / 4 and self.z > 125
        self.pad = D("1.1")
        assert (self.h - 1) / (self.l - 1) < self.pad
        self.plans = {}
        self.hits = Counter()


class Cell:
    def __init__(self, b, u, v, j):
        self.slab = b
        self.u = lo(u)
        self.v = hi(v)
        assert 0 <= self.u < self.v <= 22 and j in (1, 2, 3)
        self.j = j
        self.w = hi(lam(j))
        self.wlow = lo(lam(j))
        self.x = sub(div(b.z, 2), self.v)
        self.y = down.add(div(b.z, 2), self.u)
        self.xx = b.Z / 2 - self.u
        self.yy = b.Z / 2 + self.v
        self.a = exp_dn(self.x)
        self.A = exp_up(self.xx)
        self.b = exp_dn(self.y)
        self.B = exp_up(self.yy)
        assert self.y > 62 and self.x > 40 and 6 * 351 < self.a
        self.y0 = sub(self.y, j * H)
        width = min(H, max(D(".0001"), b.last / 6 - self.u))
        self.alpha = count(self.x, width)
        self.beta = count(self.y, j * H)
        self.s = mul(self.a, self.alpha)
        self.p = b.p
        self.plo = b.plo
        self.t = self.A**3 / self.plo
        # U(L)-U(l) in [0,(h-l)/4]. For the sum use the full M_+.
        a = div(sub(mul(3, self.x), b.l), 2)
        d = (3 * self.xx - b.l) / 2

        def cap(tbl, old):
            k = range(floor(a), floor(d + b.margin) + 1)
            if k.start < min(tbl) or k.stop > 30:
                return old
            return min(old, exp_up(d) * max(tbl[i] for i in k))

        self.minus = cap(DIFF, 1 + 5 * self.t)
        self.plus = cap(SUM, 2 + 10 * self.t)
        self.mixed = False
        self.phys = {}
        self.alt = {}

    def incidence(self, radius):
        # (15) on the entire log slab. Its RHS grows at most xi^5 rho.
        assert 16 * radius < mul(den, self.plo)
        target = 16 * self.slab.pad * self.A**2 * self.p * radius / den
        z = div(self.a, 6)
        f = 2
        while pw(z, 2 * (f + 1)) <= target:
            f += 1
        gamma = 4 * f * self.A * sq(radius * V / mul(self.plo, two)) / 3
        return f, gamma

    def kernel(self, k):
        if k in self.phys:
            return self.phys[k]
        c0, radio, a, b, c, sigma, omega, v2, v3 = shapes(self.j)[k]
        assert sigma <= omega <= 100 and 0 < radio < 200 and self.b > exp_up(D(62))
        f, t = self.incidence(radio * self.B)
        near = f - 1 + t
        canon = 1 + self.minus * near / self.s
        refl = (canon + self.plus * (1 + near) / self.s) / 2
        prob = c0 * min(canon, refl) / mul(mul(self.s, self.alpha), self.slab.X)
        front = (a / self.y + b / mul(self.y, self.y0) + c / self.y0) / pw(self.beta, 2)
        sig = sigma / self.b
        # Direct p-sized products. No powers of Lambda or their analytic
        # cancellation with Z. Add the complete variance and pairing reserve.
        scaled = (1 + D("1e-10")) * prob
        vec = []
        for r, v in ((2, v2), (3, v3)):
            vec.append(
                (
                    scaled * self.p,
                    scaled * self.p**r * sq(self.p) * v / pw(self.b, 2 * r - 1),
                    scaled * self.p**2 * sig**r,
                    scaled * 10**8 * self.p / pw(self.b, r - 1),
                )
            )
        data = (front, sig, vec)
        self.phys[k] = data
        return data

    def nine(self, k, line):
        r, phy, freq, pair, h, d = line
        front, sigma, vec = self.kernel(k)
        a, b, c, e = vec[r - 2]
        raw = min(phy * a, freq * b) + pair * c + e
        return sq(h * front * (1 / self.s + sq(d * sigma) + root(raw, 2 * r)))

    def d17(self, witness):
        if witness in self.alt:
            return self.alt[witness]
        J, i, idx = witness
        gamma, a, b, c, h, k, E, D0 = steps()[J, i]
        W, U0, g, g0 = wheels()[idx]
        assert self.v <= 11 and exp_dn(self.y0) > W * U0 * J
        R0 = div(mul(self.wlow, self.b), W)
        R = D("1.00001") * gamma * self.w * self.B / W
        assert R >= R0 > 10**17 and (4 * U0 * J + 3) * 10**13 < R0
        ell = div(mul(33, mul(self.wlow, self.b)), 20 * U0 * J)
        assert ell > 10**14 * W and 2 * W * R * J < self.plo and 10 * R < self.plo
        m = mul(lo(g), sub(ell, 2 * W))
        front = (
            D("1.00000001")
            * hi(g0 * g)
            * self.w
            * (self.w * E * (1 / self.y + 1 / self.y0) / 2 + eps * D0 / self.y0)
            / pw(self.beta, 2)
        )
        f, add = self.incidence(R)
        L = f + add
        rootdiff = self.minus * L / self.s
        same = min(a + b * rootdiff, (a + b * (self.minus + self.plus) * L / self.s) / 2)
        different = c + self.minus * (k * R / self.plo + h * (134 - log_dn(R0)) * L / self.s)
        co = D("1.00002") * (same + different) / mul(mul(lo(g0), R0), pw(self.s, 2))
        single = 1 / m + (2 * sq(self.p) + 2) * sq(co)
        pair = self.p / mul(pw(m, 2), self.s)
        out = front**2 * single, front**2 * pair
        self.alt[witness] = out
        return out

    def d14(self, witness):
        if witness in self.alt:
            return self.alt[witness]
        J, L = witness
        assert 1 <= J <= 2**22 and self.j == 3 and 0 < D(".625") <= L <= 32
        assert (
            12 * J < self.a
            and 2 * J * self.A < self.plo
            and exp_up(D(131)) * max(self.A, exp_up((self.slab.last / 2) - self.u)) * J
            < exp_dn(D(220))
        )
        c = J * L / 2
        assert mul(c, self.b) > 10**29
        c *= D("1.00000000000000000001")
        assert c * self.B * 10**10 < self.plo
        f, add = self.incidence(c * self.B)
        m1, m2, m4 = moments()[J]
        t = self.t
        rt = sq(t)
        qt = sq(rt)
        farey = D(1) / (2 * J) + V * t * ((5 + D(1) / 36) * m1 / 8 + 3 * (1 + D(1) / 36) / (8 * J))

        def det(a, b, d):
            a = D(a)
            return max(D(1112), (1 + a / 3) * (b + d * sq(3 * t)), b + d * qt) + a * rt * (
                b * m2 + d * qt * m4
            )

        M = min(farey, (det(".903", 65, 38) + det(".834", 260, 62)) / 2)
        c0 = D("1.2800001")
        gamma = c0 / (2 * J) + M * (f * c0 + D("1.16") * add) / self.s
        s6 = D("40.001") * D(".13074") * self.p**3 * sq(self.p) / pw(self.b, 6)
        pp = D("15.001") * D(".5725") ** 3 * c**2 * self.p**2 / pw(self.b, 4)
        scale = D(".7322")
        w = D((J + 1) * (2 * J + 1)) / (6 * J * J) * D("1.152") / scale * (self.w / (2 * L)) ** 2
        assert 0 < w < 1
        avg = sum(w**k / (2 * k + 1) for k in range(1, 11)) + w**11 / 23 / sub(1, w)
        extra = self.w * avg * (1 / self.y + 1 / self.y0) / 2 + 4 * eps * w / sub(1, w) / self.y0
        front = (self.beta + extra) / mul(pw(self.beta, 2), scale)
        if self.mixed:
            front = (self.beta2 + self.c2 * w / sub(1, w) + extra) / scale
        out = sq(front * (c / self.s + root(gamma * (s6 + pp) / pw(self.s, 2), 6)))
        self.alt[witness] = out
        return out


# Floating point chooses finitely many admissible witnesses. No price or
# side condition from this part is used without re-evaluation above.
@cache
def choice_steps():
    return [(J, i, *map(float, data)) for (J, i), data in steps().items()]


def select_step(c):
    p = float(c.p)
    s = float(c.s)
    M = float(c.minus)
    P = float(c.plus)
    low = float(c.b)
    high = float(c.B)
    w = float(c.w)
    x = float(c.A)
    beta = float(c.beta)
    y = float(c.y)
    z = float(c.y0)
    ans = []
    for idx, (W, U0, g, g0) in enumerate(wheels()):
        g, g0 = float(g), float(g0)
        r0 = w * low / W
        rf = 1.00001 * w * high / W
        shape = (1 / y + 1 / z) * w / 2
        outer = g0 * g * w / beta**2
        d = 2 * p**0.5 * (1.00002 / (g0 * r0)) ** 0.5 / s
        for J, i, rad, a, b, e, h, k, E, tv in choice_steps():
            R = rad * rf
            f = max(2, int(log(22 * x**2 * p * R / (85 / 36)) / (2 * log(float(c.a) / 6))))
            L = f * (1 + 4 * x / 3 * (R * 5 / (17 * p)) ** 0.5)
            m = g * (1.65 * w * low / (U0 * J) - 2 * W)
            F0 = (outer * (shape * E + float(eps) * tv / z)) ** 2
            same = min(a + b * M * L / s, (a + b * (M + P) * L / s) / 2)
            other = e + M * (k * R / p + h * (134 - log(r0)) * L / s)
            ans.append(
                (F0 * (1 / m + d * (same + other) ** 0.5), F0 * p / (m * m * s), (J, i, idx))
            )
    return ans


def select_odd(c):
    p = float(c.p)
    s = float(c.s)
    B0 = float(c.b)
    b1 = float(c.B)
    a1 = float(c.A)
    t = float(c.t)
    y = float(c.y)
    low = float(c.y0)
    w = float(c.w)
    beta = float(c.beta)
    tr = 40.001 * 0.13074 * p**3.5 / B0**6
    pp = 15.001 * 0.5725**3 * p**2 / B0**4
    best = 1
    key = None
    for J, tab in moments().items():
        m1, m2, m4 = map(float, tab)

        def cost(v, n, d):
            return max(
                1112, (1 + v / 3) * (n + d * (3 * t) ** 0.5), n + d * t**0.25
            ) + v * t**0.5 * (n * m2 + d * t**0.25 * m4)

        M = min(
            0.5 / J + 5 * t / 6 * ((5 + 1 / 36) * m1 / 8 + 3 * (1 + 1 / 36) / (8 * J)),
            (cost(0.903, 65, 38) + cost(0.834, 260, 62)) / 2,
        )
        for l in (
            0.625,
            0.75,
            0.875,
            1,
            1.125,
            1.25,
            1.5,
            1.75,
            2,
            2.5,
            3,
            4,
            5,
            6,
            8,
            12,
            16,
            24,
            32,
        ):
            mod = (J + 1) * (2 * J + 1) / (6 * J * J) * 1.152 / 0.7322 * (w / (2 * l)) ** 2
            if mod > 0.98:
                continue
            av = sum(mod**i / (2 * i + 1) for i in range(1, 6)) + mod**6 / 13 / (1 - mod)
            front = (
                beta + w * av * (1 / y + 1 / low) / 2 + 4 * float(eps) * mod / (1 - mod) / low
            ) / (0.7322 * beta**2)
            if c.mixed:
                front = (
                    float(c.beta2)
                    + float(c.c2) * mod / (1 - mod)
                    + w * av * (1 / y + 1 / low) / 2
                    + 4 * float(eps) * mod / (1 - mod) / low
                ) / 0.7322
            Cw = J * l / 2
            if Cw * b1 * 1e10 >= p:
                continue
            f = max(
                2, int(log(17.6 * a1 * a1 * p * Cw * b1 / (85 / 36)) / (2 * log(float(c.a) / 6)))
            )
            gamma = (
                0.6400001 / J
                + M * f * (1.2800001 + 1.16 * 4 / 3 * a1 * (Cw * b1 / p * 5 / 17) ** 0.5) / s
            )
            val = front * (Cw / s + (gamma * (tr + Cw * Cw * pp) / s**2) ** (1 / 6))
            if val < best:
                best = val
                key = (J, D(l))
    assert key is not None
    return key


class Selector:
    def __init__(self, c):
        self.small = c.v <= 11
        self.records = {}
        if self.small:
            self.poss = select_step(c)
        else:
            self.poss = select_odd(c)
        self.variants = {2: [], 3: []}
        self.inv = 1 / float(c.s)
        for i in range(len(shapes(c.j))):
            front, sigma, axis = c.kernel(i)
            for r in (2, 3):
                self.variants[r].append((i, float(front), float(sigma), *map(float, axis[r - 2])))

    def get(self, key):
        if key in self.records:
            return self.records[key]
        d, cs = plan(key)
        if self.small:
            choice = min(self.poss, key=lambda r: r[0] + d * r[1])[2]
        else:
            choice = self.poss
        best = 10**40
        kernel = None
        for z, (r, u, v, t, h, g) in enumerate(cs):
            for i, front, si, ph, fr, pr, extra in self.variants[r]:
                fee = (
                    h
                    * front
                    * (
                        self.inv
                        + (g * si) ** 0.5
                        + (min(u * ph, v * fr) + t * pr + extra) ** (0.5 / r)
                    )
                )
                if fee < best:
                    best = fee
                    kernel = (i, z)
        self.records[key] = (choice, kernel)
        return choice, kernel


def cost(cell, poly):
    b = cell.slab
    sl = (cell.j, cell.v <= 11, int(32 * cell.u))
    if sl not in b.plans:
        b.plans[sl] = Selector(cell)
    pick = b.plans[sl]

    @cache
    def rate(key):
        special, (k, i) = pick.get(key)
        ds, cs = menu(key)
        one = cell.nine(k, cs[i])
        if cell.v <= 11:
            a, t = cell.d17(special)
            new = root(a + ds * t, 4)
        else:
            new = cell.d14(special)
        val = ceil(Q * min(one, new, 1))
        if val < Q:
            b.hits["9" if one < new else "D17" if cell.v <= 11 else "D14"] += 1
        if key in (B, C):
            val = min(val, rate(A))
        elif key != A:
            if len(key) == 3 and key[1] == 0:
                n = 1 << key[0]
                val = min(val, (3 * rate(C) + (n - 4) * rate(B) + n - 2) // (n - 1))
            else:
                val = min(val, rate(B))
        return val

    discount, inner, groups = tag.rows()[poly]
    high = (I - discount) * Q + inner * rate(C) + sum(z * rate(key) for key, z in groups)
    low = min(a * Q + c * rate(A) for a, c in tag.plain(tag.no7))

    def charge(f, g):
        x = hi(F(f, I * Q) / g) - 1
        assert x >= 0
        return ceil(2 * U * b.last * (cell.v - cell.u) * cell.alpha * cell.beta * x / vlow)

    return charge(high, tag.allg), charge(low, tag.g7)


def ordered(y, Y, left, right, other):
    # A direct upper bound on ordered products with weight log d/log(cd).
    # The second-order remainder uses the integral of v^2 exp(-v).
    error = D("6.076e-7")
    assert left > 33 and other > 33 and y > 77
    r = Y - other
    e = min(r, right)
    if e <= left:
        return D(0)
    h = F(3 * H)
    s = max(r - h, left)
    u = exp_dn(negate(3 * H))
    cut = D(0)
    if e > s:
        loss = sub(exp_dn(lo(e - r)), exp_up(hi(s - r)))
        loss = sub(loss, exp_up(negate(3 * H)) * hi(e - s))
        cut = max(D(0), div(loss, hi(e)))
    total = (1 + error) * hi(e / left).ln().next_plus() + 2 * error / lo(left)
    j0 = 1 - u + 2 * error
    j1 = 1 - mul(lo(1 + h), u) + 2 * error * hi(h)
    j2 = 2 - mul(lo(2 + 2 * h + h * h), u) + 2 * error * hi(h * h)
    leading = total * j0 - mul(1 + error, cut)
    assert min(j0, j1, j2, leading) > 0
    return leading / y + total * (j1 / pw(y, 2) + j2 / mul(pw(y, 2), sub(y, 3 * H)))


class Marked(Cell):
    def __init__(self, b, u, v, w, z):
        self.slab = b
        self.j = 3
        self.mixed = True
        self.u = lo(u)
        self.v = hi(v)
        self.w = hi(F(215, 216))
        self.x = self.u
        self.xx = self.v
        self.a = exp_dn(self.x)
        self.A = exp_up(self.xx)
        self.y = sub(b.z, self.xx)
        self.yy = b.Z - self.x
        self.y0 = sub(self.y, 3 * H)
        self.b = exp_dn(self.y)
        self.B = exp_up(self.yy)
        self.p = b.p
        self.plo = b.plo
        h = min(v - w, F(H), z + F(H) - u, z - w)
        a = min(u, z)
        assert h > 0 and a - h >= 33 and self.y0 > 70
        self.alpha = count(lo(a), hi(h)) * exp_up(hi(a - u))
        self.s = mul(self.alpha, self.a)
        self.t = self.A**3 / self.plo
        self.beta = count(self.y, 3 * H)
        Y = F(b.last) - u
        A0 = ordered(self.y, Y, w, z, w)
        A1 = ordered(self.y, Y, w, z, z)
        B0 = ordered(self.y, Y, z, Y, w)
        B1 = ordered(self.y, Y, z, Y, z)
        square = exp_up(negate(div(self.y, 2)))

        def pop(i):
            a = F(1, 2**i)
            b = F(1, 3**i)
            return hi(b) * A0 + hi(a - b) * A1 + hi(a) * B0 + hi(1 - a) * B1 + square

        self.c2 = pop(2)
        self.beta2 = self.beta + self.c2
        self.beta1 = self.beta + pop(1)
        self.alt = {}
