"""Uniform lattice constants, scaling up to H=log(6)."""

from line14 import deterministic, nextS, BASE, primes
from linecode import *
from functools import cache


@cache
def gain(n):
    m = n * (n - 1) // 2
    Q = n * n // 4

    def calc(p):
        return min(
            2 * local(n, p, p - 1),
            min(Q - (n - t) * t + 4 * local(n - t, p, p - 1) for t in range(n + 1)),
        )

    return sum(calc(p) * ll(p) for p in primes if p <= n) / m


@cache
def base(n, kind):
    m = n * (n - 1) // 2
    Q = n * n // 4
    c = F(m, Q)
    h = (n * lu(n) + 2 * (n - 1) * lu(2)) / m - gain(n)
    span, al = (F(5, 6), F(1, 6)) if kind else (F(".686"), F(".3149"))
    return c, cut(ll(4) - h, 7), cut(ll(16 * al / span**2) - h, 7), cut(ll(16 / span**2) - h, 7)


@cache
def tops(kind):
    return tuple(
        (n, *base(n, kind))
        for n in (
            2,
            3,
            4,
            5,
            7,
            9,
            11,
            13,
            15,
            17,
            19,
            21,
            23,
            25,
            29,
            33,
            37,
            41,
            45,
            51,
            57,
            65,
            73,
            85,
            97,
            111,
            125,
            141,
            161,
            181,
            201,
            231,
            261,
            301,
            351,
        )
    )


def dcap(q1, u1, rh, Qr, kind):
    ans = 10**45
    for n, c, d, h, j in tops(kind):
        top = (4 - 2 * c) * q1 + 2 * u1 + (2 * c - 2) * rh + F("1.114") - c * h
        T = floor(4 * c * (Qr + h))
        if T < 1:
            continue
        w = nextS(T)
        a = bisect_left(w, top + F("1e-10"))
        if a >= 80:
            continue
        ans = min(ans, (n - 1) << (a + 1))
    return ans


@cache
def coef(k, n, kind):
    c, h, d, hh = base(n, kind)
    return c, h, d, hh


@cache
def solve(u0, u1, r0, r1, kind):
    # coefficients round outwards in each cell
    q0 = (130 - u1) / 3
    q1 = (131 - u0) / 3
    rh = r1 + F(".508")
    lam = F(".503") if kind else F(".414")
    Qr = 2 * (q0 - rh)
    Y = floor(2 * (u0 - r1 + ll(lam)))
    alpha = lam * eu(-r0)
    single = ceil(BASE * eu(-u0))
    gross = ceil(BASE * alpha) + single
    cap = ceil(65 + (35 if kind else 24) * eu((u1 + rh) / 2))
    cap = min(cap, dcap(q1, u1, rh, Qr, kind))
    if cap * gross <= 10 * BASE:
        return cap * gross
    opts = []

    def ev(H, z):
        if H < 1:
            return gross
        if z < 2 or F(z, 2) < deterministic(2 * H):
            return 0
        if z > 80 or z > Y + 9:
            return gross
        return min(gross, ceil(alpha * event(H, z, Y)))

    for n, c, d, h, hh in tops(kind):
        if n > 73 or n > 2 * cap:
            break
        if n in (4, 15, 19, 23, 29, 37, 41, 51, 57, 73):
            continue
        top = (4 - 2 * c) * q1 + 2 * u1 + (2 * c - 2) * rh
        zt = 2 * (top + F("1.114") - c * h)
        ht = floor(2 * c * (Qr + h))
        for k in range(1, 24):
            hh1 = (n - 1) << (k - 1)
            if hh1 >= cap:
                break
            if 2 * hh1 < cap:
                val = ev(ht, ceil(zt / k))
                if val < gross:
                    opts.append((2 * hh1, val))
            if r0 > 5:
                continue
            for a in (2, 4, 6, 8, 10, 12, 14, 16, 20, 24) if k < 14 else (4, 8, 14, 20, 26):
                H = floor(2 * c * (Qr + d - a))
                z = ceil(2 * (top + (c - 1) * a - c * d) / k)
                if H < 1:
                    break
                x = ev(H, z)
                if x >= gross:
                    break
                exc = ceil(F(".71") * BASE * eu(-r0 - a)) + single
                val = x + exc
                if val < gross:
                    opts.append((hh1, val))
                if x > 4 * exc:
                    break
    cost = 0
    last = gross
    for h, b in sorted(opts):
        if b < last:
            cost += h * (last - b)
            last = b
    return cost + last * cap


def chk(u0, u1, r0, r1, kind, target=20, dep=0, depth=2):
    if r0 > u1 + F(".881"):
        return 0
    v = solve(u0, u1, r0, min(r1, u1 + F(".881")), kind)
    if dep >= depth or v <= target * BASE:
        return v
    m = (u0 + u1) / 2
    h = (r0 + r1) / 2
    return min(
        v,
        max(
            chk(a, b, c, d, kind, target, dep + 1, depth)
            for a, b in ((u0, m), (m, u1))
            for c, d in ((r0, h), (h, r1))
        ),
    )


@cache
def solv(u0, u1, r0, r1, kind):
    q0 = (130 - u1) / 3
    q1 = (131 - u0) / 3
    rh = r1 + (F(".987") if kind else F("1.085"))
    a, b = (F(".294"), F(".293")) if kind else (F(".389"), F(".388"))
    span = F(".417") if kind else F(".343")
    lam = F(".312") if kind else F(".233")
    Qr = 2 * (q0 - rh)
    Y = floor(2 * (u0 - r1 + ll(lam)))
    alpha = lam * eu(-r0)
    single = ceil(BASE * eu(-u0))
    gross = ceil(BASE * alpha) + single
    t0 = max(-F("1.39"), u0 - rh)
    t1 = u1 - r0 - b
    if t1 < t0:
        return 0
    C = (
        64
        * (F("1.07") if kind else F(".875"))
        / 11
        * F("1.012")
        * eu((2 * q1 + t1) / 130 + lu(4) / 260)
    )
    cap = ceil(53000 + C * eu((u1 + rh) / 2))
    caps = []

    def wide(a, b, c):
        a = max(a, -F("1.39"))
        if b < a:
            return
        cost = 53000 * gross
        if c * eu(b) < 1:
            caps.append(cost + ceil(BASE * C * eu(-a / 2)))
        else:
            caps.append(cost + ceil(BASE * C * max(eu(-t / 2) + c * eu(t / 2) for t in (a, b))))

    wide(u0 - r1 - a, t1, span)
    wide(t0, t1 - F(".693"), 2 * span)
    pure = max(caps)
    if pure <= 23 * BASE:
        return pure + single
    opts = []
    for n, c, _, _, d in tops(kind):
        if n > 59 or n > cap:
            break
        if n in (4, 15, 19, 23, 29, 37, 41, 51, 57):
            continue
        top = (4 - 2 * c) * q1 + 2 * u1 + (2 * c - 2) * rh
        for k in range(1, 24):
            h = (n - 1) << k
            if cap <= h:
                break
            for w in (2, 4, 6, 8, 10, 12, 14, 16, 20, 24) if k < 14 else (4, 8, 14, 18, 24, 30):
                H = floor(2 * c * (Qr + d - w))
                z = ceil(2 * (top + (c - 1) * w - c * d) / k)
                if H < 1:
                    break
                if z < 2 or F(z, 2) < deterministic(2 * H):
                    x = 0
                elif z > 80 or z > Y + 8:
                    break
                else:
                    x = ceil(alpha * event(H, z, Y))
                if x >= gross:
                    break
                exc = ceil((F(".25") if kind else F(".186")) * BASE * eu(-r0 - w)) + single
                val = x + exc
                if val < gross:
                    opts.append((h, val))
                if x > 6 * exc:
                    break
    cost = 0
    last = gross
    for h, b in sorted(opts):
        if b < last:
            cost += h * (last - b)
            last = b
    return min(pure, cost + cap * last) + single


def check(u0, u1, r0, r1, kind, target=24, dep=0, depth=2):
    if r0 > u1 + F("1.10"):
        return 0
    v = solv(u0, u1, r0, min(r1, u1 + F("1.10")), kind)
    if dep >= depth or v <= target * BASE:
        return v
    m = (u0 + u1) / 2
    h = (r0 + r1) / 2
    return min(
        v,
        max(
            check(a, b, c, d, kind, target, dep + 1, depth)
            for a, b in ((u0, m), (m, u1))
            for c, d in ((r0, h), (h, r1))
        ),
    )


def constants():
    assert det() == 65
    a = F(2) / F("1.315")
    assert 4 * (1 + (a - 1) * (3 - a) / 2) * F("1.205") ** 2 > 8
    assert a < F("1.522") and F("1.315") > 1 + F(1, 6)
    assert 2 * F("1.205") * F(5, 6) / 4 < F(".503")
    assert lu(F("2.41")) < F(".881") and lu(2 / F("1.205")) < F(".508")
    assert 2 * F("1.205") / (4 * (1 - eu(-2))) < F(".71")
    assert lu(F("3.044")) < F("1.114")
    assert 64 * F(5, 6) * ru(6) / 11 * eu(F(100, 130) + F(33, 130) * lu(F("3.044"))) < 35
    c = F(".746")
    v = F(".417")
    assert v > F(5, 12) and 6 * c * c / v > 8
    assert lu(c) < -F(".293") and ll(c) > -F(".294")
    assert lu(2 / c) < F(".987") and lu(2) > F(".693")
    assert lu(4 * c) < F("1.10") and lu(4) < F("1.39") and 5 * c * 36 < el(6)
    assert F(".55") / v < 2 and v * c < F(".312") and v * c / (2 * (1 - eu(-1))) < F(".25")
    assert 4 * v / (el(ll(F("1.95")) / 2) + el(ll(F(".05")) / 2)) < F("1.07")
    assert 4 * v * ru(2) * eu(-1) * max(1 / F(".95"), (1 + ru(2)) / 2) < F("1.07")
    assert F("1.012") > 2 * (eu(F(1, 4)) - el(F(-1, 4)))
    assert 130 + 128 * 2 * (200 + lu(4)) < 53000
    assert 199 < 32 * ll(503) and primes[-1] > 503
    assert F("1.205") * 36 < el(5)
    return True


def row(i, plus=False, depth=2):
    assert (6 if plus else 5) <= i <= 29
    a, b = F(i), F(i + 1)
    if plus:
        vs = [
            check(a, b, F(j), F(j + 1), 1, 25 if i >= 16 else 45, depth=depth) for j in range(i + 3)
        ]
    else:
        vs = [
            chk(a, b, F(j), F(j + 1), 1, 16 if i >= 18 else 28, depth=depth) for j in range(i + 2)
        ]
    return ceil(F(max(vs), BASE))


def verify():
    assert constants()
    for plus, data in enumerate((DIFF, SUM)):
        for i, v in enumerate(data, 5 + plus):
            assert row(i, plus) == v, (i, plus)
    return True


DIFF = (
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
)
SUM = (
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
)
if __name__ == "__main__":
    print(constants())
    if len(sys.argv) == 1:
        print(verify())
    else:
        p = int(sys.argv[1])
        arr = []
        for i in range(5 + p, 30):
            arr.append(row(i, p))
            print(i, arr[-1], flush=True)
        print(tuple(arr))
