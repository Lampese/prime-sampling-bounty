"""Independent sieve transfers based on (I20), (W3) and a short rough census."""

from number20 import *


@cache
def trunc(r):
    # Exact numerator distribution of the number of failures outside the head
    # (common denominator equals the product of the remaining primes).
    den = 1
    a = [1]
    raw = set()
    for h in range(r, 0, -1):
        if h <= 42:
            for d in range(0, min(9, len(a)), 2):
                m = v = 0
                for i, t in enumerate(a):
                    w = comb(i - 1, d) if i > d else int(i == 0)
                    m += t * w
                    v += t * w * w
                mu = g(h) * m / g(r) / den
                var = g(h) * v / g(r) ** 2 / den - mu * mu
                mass = (1 << h) * g(h) * sum(comb(r - h, i) for i in range(d + 1)) / g(r) - mu
                assert mu >= 1 and mass > 0 and var > 0
                raw.add((high(mu - 1), high(mass), high(var)))
        q = ps[h - 1]
        den *= q
        a = [u * (q - 1) + v for u, v in zip(a + [0], [0] + a)]
        assert sum(a) == den
    ans = []
    for d, m, v in sorted(raw):
        if all(m < t or v < w for _, t, w in ans):
            ans.append((d, m, v))
    return tuple(ans)


I = (D(1), W, D("1.281"))
am = (D(1), D("1.65"), D("2.7225"))


def theta(u):
    assert u >= 13
    if u >= 35:
        return eps
    if u >= 25:
        return D("7.44e-6")
    return max(D("7.44e-6"), D("1.95") * eu(neg(u) / 2))


def census(b, u, v, et):
    y = sub(b.z, v)
    Y = b.Z - u
    assert y > 70
    # Use D' = exp(min(u,(y-12)/2)); G>=log D'.
    k = min(u, div(sub(y, 12), 2))
    assert k > 1
    err = eu(2 * k - y)
    pop = [a / k + q * err for a, q in zip(I, am)]
    if Y < 7 * u:
        # (W1), majorize the convolution by the enclosing simplex.
        total = D(1)
        for j in range(1, 7):
            t = Y - (j + 1) * u
            if t < 0:
                break
            atom = 2 * et / u
            cub = ((1 + et) * lu(1 + t / u) + atom) ** j
            sim = sum(
                comb(j, h) * atom ** (j - h) * (((1 + et) * t / u) ** h if h else D(1)) / fac(h)
                if t or not h
                else D(0)
                for h in range(j + 1)
            )
            total += min(cub, sim) / fac(j)
        bot = sub(y, 4 * H)
        sq = 1 / sub(el(u), 1)
        pop = [min(a, w * sq + total * (m + 2 * et * w) / bot) for a, w, m in zip(pop, am, I)]
    return pop


@cache
def options():
    return [(D(a) + D("1.000000000001"), rt(1 + 1 / D(a))) for a in (".03", ".20", "1", "4")]


def cap(b, u, v, detail=False):
    assert 13 <= u < v <= b.y and v - u <= 1
    # All cuts except possibly the right endpoint are exact terminating decimals.
    eta = theta(u)
    H0 = (1 + eta) * lu(v / u) + 2 * eta / u
    w = v - u
    c = eu(w) * H0
    rho = K0 * b.l * eu(neg(b.l) / 2)
    a, t, q = census(b, u, v, eta)
    mu = H0 * t
    shift = w * rt(2 * a) * D(".75")
    plans = [(rt(q) + shift, D(0))]
    if u < 55:
        for offset in (0, 3, 7, 10, 15, 20):
            k = u - offset
            if k <= 1:
                continue
            C = rt(I[2] / k + am[2] * eu(2 * k + v - b.z)) / 2
            if C >= rt(q):
                continue
            plans.append((C + shift, 4 * c * rho * eu(u + k)))
    base = c * eu(neg(u))
    cost = c * c * eu(u) * rho
    assert (1 + 2 * D("4")) * eu(neg(u)) < K0 * b.l and v - b.z < -70
    choices = []
    for m in (0, 5, 7, 9, 11, 13):
        for b0, A0 in options():
            if m and (u >= 32 or b0 > D("1.21")):
                continue
            if not m and u < 17 and b0 > 2:
                continue
            F = base * (b0 / max(m, 1) + (eu(2 * m + v - b.z) if m else D(0)))
            G = cost * A0 * (ex(m) / max(m, 1)) ** 2
            choices.append((F, G))
    best = 1000
    pick = None
    for i, (d, M, V) in enumerate(trunc(b.rank)):
        floorcost = d * mu
        if floorcost >= best:
            break
        mm = M * M
        power = min(F * V + G * 3 * mm for F, G in choices)
        # Joint method only.
        y = rt(power)
        val = floorcost + min(w0 * y + c0 * M for w0, c0 in plans)
        if val < best:
            best = val
            pick = i
    assert pick != None
    if detail:
        print(u, upint(2 * b.Z * best), pick)
    return upint(2 * b.Z * best)


def Rcost(b, y0=13, verbose=False):
    res = 0
    count = 0
    u = D(y0)
    while u < b.y:
        if u < 26:
            w = D(".5")
        elif u < 34:
            w = D(".25")
        elif u < 60 and b.l < 190:
            w = D(".10")
        elif u < 100 and b.l < 260:
            w = D(".25")
        else:
            w = D(".5")
        v = min(b.y, u + w)
        count += 1
        res += cap(b, u, v, verbose and count % 50 == 1)
        u = v
    assert u == b.y
    return res, count


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        a, h, d = arg.split(",")
        b = Band(a, h, int(d))
        x, c = Rcost(b)
        print(
            a,
            h,
            b.rank,
            c,
            "R",
            valstr(x),
            "sq",
            valstr(b.reserve(13)),
            "left for T C seed",
            valstr(b.A - x - b.reserve(13)),
            flush=True,
        )
