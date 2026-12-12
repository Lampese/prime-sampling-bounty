"""Ordinary two-factor and three-factor rectangles."""

from number20 import *


def count(x, w):
    assert 0 < w <= 3 * H and sub(x, w) >= 35
    t = el(neg(w))
    c = 1 - t
    a = 1 - mul(add(1, w), t)
    b = 2 - mul(add(add(2, mul(2, w)), mul(w, w)), t)
    assert min(c, a, b) > 0
    return c / x + a / powlo(x, 2) + b / mul(powlo(x, 2), sub(x, w)) + 2 * eps / sub(x, w)


def triangle(b, x, y, alpha, beta):
    # For fixed z in an ordinary cell the square-root term grows with sqrt(L/l).
    # For a fixed short log in a triple cell it decreases. Pay for both here.
    return rt(
        (D(1000) / 999) * (1001 / mul(el(x), alpha) + 2 * rt(b.h / b.l) * eu(b.l / 2 - y)) / beta
    )


def multiplicity(b, x, X):
    t = (3 * X - b.l) / 2
    A = eu(t)
    ans = 1 + 2 * A * A
    w = div(sub(mul(3, x), b.l), 2)
    if w >= 3:
        # (L2) in the wider parameter range, the determinant is unchanged.
        u = D("7.2") * eu(3 * b.h / 520)
        a = rt(A)
        ans = min(ans, 65 * (1 + D(".686") * A) + u * (D("2.2") * A + D(".686") * a * A + a))
    if b.h <= 168 and w >= 10 and t + (b.h - b.l) / 4 <= 40:
        ans = min(ans, 203 * A)
    return ans


def ind(A0, A, p0, p, R):
    # (15), V/A=2/3. The ratio v/(2+v) is exactly 1/4.
    assert 10 * R < p0
    target = 9 * A * A * p * R
    f = 2
    while powlo(div(A0, 3), 2 * f + 2) <= target:
        f += 1
    return f, f * A * rt(R / p0) * 2 / 3


def bystep(b, x, X, y, Y, s, beta, j):
    A0 = el(x)
    A = eu(X)
    B0 = el(y)
    B = eu(Y)
    M = multiplicity(b, x, X)
    p = b.p
    w = high(1 - R(1, 3**j))
    w0 = low(1 - R(1, 3**j))
    y0 = sub(y, j * H)
    assert el(y0) > 6
    # W=6, U=1. d in (J/8,J], proportional to log d.
    N0 = div(mul(B0, w0), 6)
    N = mul(D(".999999"), N0)
    Rmax = K0 * w * B / 6
    f, t = ind(A0, A, b.p0, p, Rmax)
    logcost = b.h + 3 - ll(N)
    # integer-radius bound R<=Rmax. The finite set of shifts is in (D4).
    K = Rmax / b.p0
    T = (f + t) / s
    new = D(1)
    pair = 2 * p / s
    u = (2 * y - x) / 5
    for step in (-6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6):
        lj = max(D(11), u + step)
        J = eu(lj)
        jmin = el(lj)
        if 2 * Rmax * J >= b.p0 or 10**7 * (J + 3) >= N0:
            continue
        kappa = 1 / mul(D(".85"), jmin)
        b0 = kappa * lj
        b1 = b0 + 8 / jmin
        prob = Rmax / mul(powlo(N, 2), powlo(s, 2)) * (b1 + M * (K + T * (b0 + kappa * logcost)))
        rest = (2 * rt(p) + 2) * rt(prob)
        for delta in (D(".35"), D(".6"), D(".85")):
            raw = div(mul(mul(w0, delta), B0), J)
            if raw < 6 * 10**14:
                continue
            m = div(sub(raw, 12), 3)
            # 2*(log 2-1/2)<.3863
            front = (
                D("1.00001")
                * w
                / mul(3, beta)
                * (1 + (delta * w * D(".3863") + 4 * eps) / mul(beta, y0))
            )
            cost = front**2 * (1 / m + pair / powlo(m, 2) + rest)
            new = min(new, cost)
    return rt(rt(new))


@cache
def d14table():
    out = []
    for j in range(0, 23, 2):
        J = 1 << j
        for L in (D(1), D("1.5"), D("2.5")):
            C = J * L / 2
            w = (
                D((J + 1) * (2 * J + 1))
                / (6 * J * J)
                * D("1.152")
                / D(".7322")
                * (W / (2 * L)) ** 2
            )
            assert 0 < w < 1 and L >= 1
            peak = w / sub(1, w)
            area = w / (3 * sub(1, w))
            out.append((J, C, C * D("1.0000000001"), peak, area))
    return out


def odd(b, x, X, y, Y, s, beta):
    p = b.p
    A0 = el(x)
    A = eu(X)
    B0 = el(y)
    B = eu(Y)
    fac = 1 / powlo(s, 2)
    u = D("40.001") * D(".13074") * p**3 * rt(p) / powlo(B0, 6)
    v = D("15.001") * D(".5725") ** 3 * p**2 / powlo(B0, 4)
    t = A**3 / b.p0
    y0 = sub(y, 3 * H)
    best = D(1)
    for J, c, C, peak, area in d14table():
        if 6 * J >= A0 or 2 * J * A >= b.p0 or mul(c, B0) <= 10**29 or C * B * 10**10 >= b.p0:
            continue
        f, t1 = ind(A0, A, b.p0, p, C * B)
        # Only the spacing argument is needed, no estimate involving p*A*J.
        M = 2 * J * t + (1 + 2 * t) / (2 * J)
        gamma = D("1.2800001") / (2 * J) + M * (f * D("1.2800001") + D("1.16") * t1) / s
        E = (1 / y + 1 / y0) * W * area / 2 + 4 * eps * peak / y0
        F = (beta + E) / mul(D(".7322"), powlo(beta, 2))
        a = F * (C / s + sixth(gamma * fac * (u + C * C * v)))
        best = min(a, best)
    return rt(best)


def grids(b, w):
    edge = b.Z * (600 - b.d) / 1200
    for j, lo, hi in [(1, D(0), H / 2), (2, div(Hlo, 2), H), (3, Hlo, edge)]:
        u = lo
        for i in range(ceil((hi - lo) / w)):
            t = min(hi, lo + w * (i + 1))
            if u < t:
                yield u, t, j
            u = t
        assert u == hi


def Tcost(b, w, verbose=False):
    cost = 0
    uses = [0] * 3
    for l, h, j in grids(b, w):
        x = sub(div(b.z, 2), h)
        X = b.Z0 / 2 - l
        y = add(div(b.z, 2), l)
        Y = b.Z0 / 2 + h
        assert x > 38 and y > 70
        alpha = count(x, min(H, b.Z * (600 - b.d) / 1200 - l))
        beta = count(y, j * H)
        s = mul(alpha, el(x))
        rates = [triangle(b, x, y, alpha, beta), D(1), D(1)]
        if j == 3 and l >= 9 and b.h <= 300:
            rates[2] = odd(b, x, X, y, Y, s, beta)
        if l < 27 or b.h > 300 and l < 55:
            rates[1] = bystep(b, x, X, y, Y, s, beta, j)
        best = min(rates)
        uses[rates.index(best)] += 1
        cost += upint(3 * b.Z * (h - l) * alpha * beta * tariff(b.menu, best))
    if verbose:
        print("Rectangles:", uses)
    return cost


def Ccost(b, w):
    if b.d == 400:
        return 0
    # Unordered product columns via log weighting of both orders.
    cost = 0
    end = b.Z - mul(3, b.y)
    u = D(0)
    while u < end:
        v = min(end, u + w)
        x = add(b.y, u)
        X = b.y + v
        y = sub(b.z, X)
        Y = b.Z - x
        den = sub(y, 3 * H)
        assert den > 35 and x >= 35
        alpha = count(x, min(H, v))
        m = (Y - b.y) / b.y
        if m <= 1:
            break
        beta = ((1 + eps) * lu(m) + 2 * eps / b.y) * (W + 2 * eps) / den + eu(neg(y) / 2)
        G = triangle(b, x, y, alpha, beta)
        cost += upint(b.Z * (v - u) * alpha * beta * tariff(b.menu, G))
        u = v
    return cost


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        a, h, d, s = arg.split(",")
        b = Band(a, h, int(d))
        print(
            "A",
            a,
            h,
            b.rank,
            valstr(b.A),
            "T",
            valstr(Tcost(b, D(s), True)),
            "C",
            valstr(Ccost(b, D(s))),
            flush=True,
        )
