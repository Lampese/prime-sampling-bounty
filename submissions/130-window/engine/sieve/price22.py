"""Direct integrated estimate with 15 cofactor intervals and short Selberg supports."""

from arith22 import *


def J(x, s):
    # Integral of the decreasing ramp from 0 to x.
    assert 0 <= x <= 1
    if s == 0:
        return R(0)
    if s == 1:
        return x
    a = s - R(1, 300)
    b = s + R(1, 300)
    if x <= a:
        return x
    if x >= b:
        return s
    return x - (x - a) ** 2 * 75


def value(x, s):
    if s == 0:
        return R(0)
    if s == 1:
        return R(1)
    return min(R(1), max(R(0), R(1, 2) + (s - x) * 150))


def peak(a, b, l, r):
    if l >= r:
        return R(0)
    return min(1 - value(r, a), value(l, b))


def bottom(a, b, l, r):
    return min(value(l, b) - value(l, a), value(r, b) - value(r, a))


@cache
def boxes(u, v):
    q = []
    a = u
    while a < v:
        b = min(v, a + R(1, 64 if a < 16 else 16))
        _, hh, k, _ = block(a, b)
        x = R(el(low(u - b)))
        y = R(eu(high(u - a))) if a > u else R(1)
        count = D(k) * eu(neg(low(u)))
        assert 0 < x < y <= 1
        q.append((x, y, min(count, D(hh) / V * eu(high(b - u))), D(hh) / V))
        a = b
    return q


class Window:
    def __init__(self, wide):
        self.H = lu(6) if wide else lu(32) / 3
        self.h = ll(6) if wide else div(ll(32), 3)
        self.L = R(1, 216 if wide else 32)
        self.m = 1 - self.L
        self.d = sub(1, eu(neg(self.h)))
        self.pk = self.H / self.d
        assert self.pk < D("2.16")

    @cache
    def geo(self, u, v, n, a, b):
        eps = R(1, 300)
        assert 0 <= a < b <= 1 and b - a > 2 * eps
        assert not a or a - eps > self.L
        assert n >= 2
        eta = self.H / n
        elo = div(self.h, n)
        T = eta / sub(1, eu(neg(elo)))
        d = R(el(neg(eta)))
        c = self.L * d
        floor_x = c * R(el(low(u - v)))
        width = b - a - J(floor_x, b) + J(floor_x, a)
        assert 0 < width <= b - a and self.H / n < 1

        @cache
        def fee(peak, k):
            if not peak:
                return D(0)
            assert 0 < peak <= 1
            B = 2 * k * (1 + (self.L.denominator if not a else 0)) * eu(eta) / elo + 600
            return high(peak) * (D("1.19") + D(".406") * lu(D(".4") * B / low(peak)))

        di = lin = off = D(0)
        prev = []
        for x, y, k, h in boxes(u, v):
            r = peak(a, b, c * x, y)
            if not r:
                continue
            lin += k * fee(r, 1)
            # Upper bound on the normalized diagonal for a single prime.
            z = (J(x, b) - J(c * x, b)) / x - (J(y, a) - J(c * y, a)) / y
            z -= R(2, 3) * (1 - R(eu(neg(elo)))) * bottom(a, b, x * d, y)
            z -= R(2, 3) * c * R(elo) * bottom(a, b, c * x, self.L * y)
            assert z >= 0
            a0 = J(y, b) - J(c * x, b) - J(y, a) + J(c * x, a)
            di += min(k * high(a0), h * high(z))
            off += k * k * fee(r, 2)
            for xx, kk in prev:
                off += 2 * kk * k * fee(peak(a, b, c * xx, y), 2)
            prev.append((x, k))
        return T, width, di, lin, off


@cache
def soft_weights():
    # Smaller Selberg filters with linear totient taper.
    ans = [(D(1), D(1), D(1))]
    for i in range(1, 32):
        t = ceil(eu(D(i) / 4))
        K = 5 * t
        assert K < el(10)
        phi = list(range(K + 1))
        squarefree = bytearray([1]) * (K + 1)
        for q in range(2, K + 1):
            if phi[q] != q:
                continue
            for k in range(q, K + 1, q):
                phi[k] -= phi[k] // q
            for k in range(q * q, K + 1, q * q):
                squarefree[k] = 0
        G = H = N = 0
        for m in range(1, K + 1):
            if not squarefree[m] or phi[m] >= t:
                continue
            z = t - phi[m]
            G += z * UNIT // phi[m]
            H += up(z * z * UNIT, phi[m])
            N += z
        assert G and H and lu(K) < 20
        ans.append((high(R(H * UNIT, G * G)), D((25 * K) ** 2), high(R(N * UNIT, G))))
    return tuple(ans)


class Inputs:
    def __init__(self, count, selberg, polys):
        self.p = count
        self.s = selberg
        self.data = polys

    @cache
    def choices(self, u):
        opts = list(soft_weights())
        for i in range(30, 57):
            k = R(i, 4)
            g, c = self.s.bounds(u, k)
            opts.append((1 / g, D(ceil(eu(high(k))) ** 2), D(c) / g))
        return opts

    @cache
    def mean(self, r, bit):
        sc, t, rows = self.data[r, bit]
        x = R(t, sc) / ar.g(r) - 1
        assert x >= 0
        return high(x)

    @cache
    def inner(self, r, bit, u, tune):
        sc, t, rows = self.data[r, bit]
        A = B = N = D(0)
        for j, n, w, k in rows:
            f = high(R(n, sc))
            z = high(R(w, sc**2))
            x, y, b = min(self.choices(u), key=lambda q: q[0] * z * D(2) ** tune + q[2] * f)
            A += z * x
            B += z * y
            N += f * b
        return A, B, N

    @cache
    def outer(self, u, v, k, mark):
        if not mark:
            G, count = self.s.bounds(u, k)
            return 1 / G, D(ceil(eu(high(k)))), D(count) / G
        assert k >= v and mark == 1
        a = u
        J = S = N = D(0)
        while a < v:
            b = min(v, a + R(1, 32))
            _, H, n, _ = block(a, b)
            g = self.s.bounds(u, k - b)[0]
            total = self.s.bounds(u, k - a)[1]
            J += D(H) / V / g
            S += D(n) * 2 * ceil(eu(high(k - a)))
            N += D(n) * total / g
            a = b
        return J, S, N


class Interval:
    def __init__(self, L, H, r, win, inputs):
        self.inp = inputs
        self.w = win
        self.r = r
        a = low(L)
        b = high(H)
        xx = D("1e-10")
        assert a == L and b == H and 130 <= a < b <= 150 and prod(ar.ps[: r + 1]) > eu(b)
        self.z = sub(sub(a, lu(a - 1)), xx)
        self.Z = b - ll(b - 1) - xx
        self.rho = (a - 1) * eu(xx - a / 2)
        self.g = low(ar.g(r))

    def primal(self, u, v, bit):
        # Rough population difference and repeated factors, with no signed cancellations.
        p = self.inp.p
        pk = self.w.pk
        mass = high(self.w.m)
        U = D(Vbounds(u)[1]) / V
        B = div(Vbounds(v)[0], V)
        moved = (U - B) * mass + pk * (p.errors(u, self.z)[0] + p.errors(v, self.z)[1])
        assert moved > 0
        square = mass * U + pk * p.errors(u, sub(self.z, high(2 * v)))[0]
        cube = mass * U + pk * p.errors(u, sub(self.z, high(3 * v)))[0]
        m2 = D(segment(u, v)[3]) / V
        return (
            self.inp.mean(self.r, bit) * moved
            + (1 / self.g - 1) * m2 * (square + cube * eu(neg(low(u)))) / 2
        )

    def pieces(self, u, v, bit, ngroup, a, b, tune, keys):
        p = self.inp.p
        T, I, di, lin, off = self.w.geo(u, v, ngroup, a, b)
        y = sub(sub(self.z, self.w.H), high(u))
        inv = eu(neg(y))
        rate = self.rho * eu(high(u)) * self.w.pk
        assert eu(neg(low(u))) / 129 < D("1e-6") and y > 85
        A, B, N = self.inp.inner(self.r, bit, u, tune)
        h, H, n, _ = segment(u, v)
        # V diagonal and lcm endpoint sum; n is an upper bound on #q.
        ctr = eu(neg(low(u)))
        E = T * T * (A * min(di, D(H) / V * high(self.w.m)) * ctr + B * D(n) * ctr * ctr * inv)
        E += 3 * N * N * T * off * rate
        penalty = 2 * N * lin * rate
        inside = p.strata(u, v, y, low(I))
        first = high(I) * D(Vbounds(u)[1]) / V + p.errors(u, y)[0]
        lc = div(h, V)
        prices = [self.inp.outer(u, v, k, f) for k, f in keys]
        return E, penalty, I, inside, first, lc, prices, inv

    def one(self, settings, vec):
        u, v, bit, n, a, b, tune = settings
        assert len(vec) > 0 and all(type(f) == int and f in (0, 1) and t >= 0 for k, f, t in vec)
        x = sum(t for k, f, t in vec if not f)
        y = sum(t for k, f, t in vec if f)
        assert x + y >= R(1, 2)
        comp = self.pieces(u, v, bit, n, a, b, tune, [(k, f) for k, f, t in vec])
        E, penalty, I, strata, first, H, W, inv = comp
        S = M = ang = D(0)
        for (k, f, t), (g, s, norm) in zip(vec, W, strict=True):
            S += high(t) * s
            ang += high(t) * norm
            for (k2, f2, t2), (g2, *_) in zip(vec, W, strict=True):
                if f2 == f:
                    M += high(t * t2) * min(g, g2)
        cost = high(I) * M + S * S * inv + 2 * first * high(y)
        cf = mul(D(2), add(low(x), mul(add(1, H), low(y))))
        for j, r in enumerate(strata, 1):
            bnd = high(R(1, j * j)) - div(cf, j)
            assert bnd <= 0
            cost += r * bnd
        assert cost >= 0
        return (rt(cost * E) + penalty * ang) / self.g

    def price(self, edges, verbose=False):
        expected = 10
        charge = 0
        pieces = []
        for u, v, bit, rows in edges:
            assert expected == u < v <= 25
            expected = v
            edge = self.primal(u, v, bit)
            corr = D(0)
            at = R(0)
            groups = set()
            for (n, a, b, tune), vec in rows:
                assert a == at < b <= 1
                at = b
                groups.add(n)
                c = self.one((u, v, bit, n, a, b, tune), vec)
                corr += c
            assert at == 1 and len(groups) == 1
            cost = ceil(2 * self.Z * (edge + corr) * 10**13)
            charge += cost
            pieces.append(cost)
            if verbose:
                print(
                    "single step",
                    u,
                    v,
                    bit,
                    float(2 * self.Z * edge),
                    float(2 * self.Z * corr),
                    cost,
                    flush=True,
                )
        return expected, charge, pieces


def example():
    ns = {R(10): 100, R(13): 55, R("15.5"): 30, R("17.5"): 12}
    e = {}
    for raw in (ROOT / "common/method16.dat").read_text().splitlines():
        left, right, digits, start, stop, tuning, weights = raw.split()
        u, v, a, b = map(R, (left, right, start, stop))
        bit, t = int(digits), int(tuning)
        v0 = [(R(k), int(f), R(x)) for k, f, x in (m.split(":") for m in weights.split(","))]
        e.setdefault((u, v, bit), []).append(((ns[u], a, b, t), v0))
    return [(*key, vals) for key, vals in e.items()]
