"""A log-size bound for a reciprocal prime difference. All costs rounded upward."""

from arithmetic import *
from bisect import bisect_left
from time import monotonic

BASE = 10**24
DENS = 10**20
alpha = F(3149, 10000)
span = F(686, 1000)


def div(a, b):
    return -(-a // b)


@cache
def expgrid(i):
    return ceil(eu(F(i, 2)) * BASE)


def classes(n, f):
    h, r = divmod(n, f)
    return h * ((h - 1) * f + 2 * r) // 2


@cache
def local(n, p, f):
    total = 0
    while f < n:
        total += classes(n, f)
        f *= p
    return total


@cache
def det():
    # Vandermonde gain in the proof for odd n=65.
    n = 65
    k = n // 2
    f = 0
    for p in range(2, n + 2):
        if any(p % i == 0 for i in range(2, isqrt(p) + 1)):
            continue
        # possible states of N at p. k(k+1) for a pair of even factors.
        x = (
            k * (k + 1)
            if p == 2
            else min((s - k) * (s - k - 1) // 2 + 2 * local(n - s, p, p - 2) for s in range(n + 1))
        )
        f += ll(p) * min(x, local(n, p, p - 1))
    C = 4 * el((f - n * lu(n) / 2 - (n - 1) * lu(2)) / (n * k))
    assert C > 11 and ru(1 / alpha) < F("1.783")
    # log G <= 103, g/130 rounding.
    assert (n - 1) * span * ru(1 / alpha) * eu(F(103, 130)) / 11 < 16
    return n


@cache
def weights():
    # Supported on primes l<=exp(z/2), powers l^a<=exp(z), z<=80.
    # The index 0 is unused. Cells of log width 1/2.
    cap = 80
    Z = 9
    stops = [ceil(eu(F(i, 2))) for i in range(2 * cap + 1)]
    assert all(k - 1 <= el(F(i, 2)) for i, k in enumerate(stops) if i) and eu(40) < 10**19
    assert el(Z) > 1423
    last = stops[Z * 2] - 1
    primes = [q for q in range(2, last + 1) if all(q % i for i in range(2, isqrt(q) + 1))]
    logs = [(q, ceil(lu(q) * DENS)) for q in primes]
    tab = [[0] * (2 * cap + 1) for _ in range(cap + 1)]
    for q, d in logs:
        h = bisect_left(stops, q + 1)
        x = q
        while x < stops[-1]:
            b = bisect_left(stops, x + 1)
            tab[h][b] += div(d, x)
            x *= q
    for i in range(2 * Z + 1, cap + 1):
        x = F(i - 1, 2)
        # By summation by parts and Büthe, theorem 2
        E = F(1, 2) + F("1.95") * eu(-x / 2)
        for a in range(1, 2 * cap // (i - 1) + 1):
            # If a*i > 2*z, shift to 2*z at lookup time.
            tab[i][min(2 * cap, i * a)] += ceil(DENS * E * eu(-(a - 1) * x))
    table = [()]
    for z in range(1, cap + 1):
        row = [0] * (2 * z + 1)
        for i in range(1, min(z, 2 * Z) + 1):
            for k in range(1, 2 * z + 1):
                row[k] += tab[i][k]
        for i in range(2 * Z + 1, z + 1):
            for a in range(1, (2 * z - 1) // (i - 1) + 1):
                k = min(i * a, 2 * cap)
                # a<=9 in this branch and i(a-1) < 2*cap
                assert i * (a - 1) < 2 * cap
                row[min(2 * z, k)] += tab[i][k]
        table.append(tuple((j, v) for j, v in enumerate(row) if v))
    return tuple(table)


@cache
def event(h, z, Y):
    # Y/2 <= log(progression length upper bound); mark divisors recursively.
    # Expected cost relative to the actual upper bound, not the discretized one.
    if z < 2:
        return 0
    if h < 1:
        return BASE + expgrid(-Y)
    W = weights()[z]
    depth = min(h, Y + 11)
    E = [BASE + expgrid(i - Y) for i in range(depth + 2 * z + 1)]
    for i in range(depth - 1, -1, -1):
        assert h > i
        x = div(2 * sum(E[i + j] * v for j, v in W), DENS * (h - i))
        E[i] = min(E[i], x)
    return E[0]


@cache
def dist(n):
    # |x_i-x_j|/sqrt(x_i*x_j) with a logarithmic parameter.
    m = n * (n - 1) // 2
    c = F(m, n * n // 4)
    z = ll(16 * alpha / span**2) - (n * lu(n) + 2 * (n - 1) * lu(2)) / m
    return c, cut(z, 10)


# Numbers of classes 2^k and target size n.
def schedule():
    for k in range(2, 10):
        for n in (2, 3, 4, 5, 7, 9, 11, 13):
            yield k, n
    for k in (10, 11, 12, 13, 14, 16, 18, 20, 22, 24, 26, 28, 30, 34, 38, 42):
        for n in (3, 7, 13, 17):
            yield k, n


@cache
def cases():
    return tuple((k, n, *dist(n)) for k, n in schedule())


def onebox(u0, u1, r0, r1):
    # u in [u0,u1], r in [r0,r1], t=u-r.
    # log p in [130,136], hence q=(log p-u)/3
    t0 = u0 - r1
    t1 = u1 - r0
    q0 = (130 - u1) / 3
    q1 = (136 - u0) / 3
    assert t1 >= F("-0.53") and r0 >= 0
    n = det()
    ampl = F(64, 11) * span * ru(1 / alpha) * eu((2 * q1 + t1) / 130)
    assert ampl <= 16
    cap = ceil(n + ampl * eu((u1 + r1) / 2))
    # at most span exp(t) + 1 admissible lines
    gross = (span * eu(-r0) + eu(-u0)) * BASE
    fallback = n * gross + ampl * BASE * max(
        span * eu(t / 2) + eu(-t / 2) for t in (max(t0, F("-.53")), t1)
    )
    if fallback <= 32 * BASE:
        return ceil(fallback)
    # N'=N or N/4 over a progression of width at most span exp(t).
    yy = span * eu(-r0)
    Y = floor(2 * (t0 + ll(span)))
    opts = []
    for k, j, c, d in cases():
        h = (j - 1) << k
        if h >= cap:
            continue
        mass = c * (2 * (q0 - r1) + d)
        z = ceil(2 * ((4 - 2 * c) * q1 + 2 * u1 + (2 * c - 2) * r1 + F(".34") - c * d) / k)
        H = floor(2 * (mass - lu(4)))
        if z > 80 or z > Y + 7 or H < 1:
            continue
        w = event(H, z, Y)
        opts.append((h, ceil(w * yy)))
    cost = 0
    last = ceil(gross)
    for h, e in sorted(opts):
        if e < last:
            cost += h * (last - e)
            last = e
    cost += last * cap
    return min(cost, ceil(fallback))


def constant(u):
    assert 16 <= u <= 31
    return 36 if u >= 21 else 49


def clipped(u, v, hi, old):
    # x = (3 log A - log p)/2 = x_anchor + (log xi - log rho)/2.
    # xi >= rho >= 1 and 2 log xi <= hi - ANCH.
    if hi > 136 or not old:
        return old
    x0 = F(3, 2) * (Z0 / 2 - v) - ANCH / 2
    x1 = F(3, 2) * (Z1 / 2 - u) - ANCH / 2
    if x0 < 16 or x1 + (hi - ANCH) / 4 > 31:
        return old
    return min(old, ceil(constant(x0) * eu(x1)))


def run(debug=False):
    assert 1 - span < alpha and el(-hu) > alpha  # second implies width < span
    assert lu(1 + span) < F("0.53")
    assert lu((1 + alpha) ** 2 / (4 * alpha)) <= F(".34")
    worst = 0
    rows = []
    for i in range(32, 62):
        u0 = F(i, 2)
        u1 = F(i + 1, 2)
        r0 = F(0)
        vals = []
        while r0 < u1 + F(".53"):
            r1 = min(u1 + F(".53"), r0 + (F(1, 2) if r0 < 2 or r0 >= u0 - 8 else 1))
            x = onebox(u0, u1, r0, r1)
            if x > 36 * BASE and r0 > 3:

                def chop(a, b, l, h):
                    return max(
                        onebox(
                            a + (b - a) * i / 4,
                            a + (b - a) * (i + 1) / 4,
                            l + (h - l) * j / 4,
                            l + (h - l) * (j + 1) / 4,
                        )
                        for i in range(4)
                        for j in range(4)
                        if l + (h - l) * j / 4 <= a + (b - a) * (i + 1) / 4 + F(".53")
                    )

                x = min(x, chop(u0, u1, r0, r1))
            vals.append((x, str(r0), str(r1)))
            r0 = r1
        b, l, r = max(vals)
        rows.append((str(u0), b, l, r))
        assert b <= constant(u0) * BASE
        worst = max(worst, b)
        if debug:
            print(float(u0), b / BASE, l, r, "head", vals[0][0] / BASE, flush=True)
    print("Worst bound", worst, "/", BASE, "Inputs", event.cache_info(), flush=True)
    return worst


if __name__ == "__main__":
    st = monotonic()
    run(True)
    print(monotonic() - st)
