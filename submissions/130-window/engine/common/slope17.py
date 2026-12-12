"""Step-dependent density profiles. Every scalar in the final table is rounded upward."""

from arithmetic import *
from splitsteps import items

T = 24
K = 792
N = 960
SC = 10**12
LOG = 10**6
OUT = 10**25
assert K * 40 == N * 33 and N % T == K % T == 0


def js():
    return [x for x in items() if x >= 2**16] + [k * 2**23 for k in range(5, 9)]


def allrows():
    ma = max(js())
    sb = bytearray([1]) * (ma + 1)
    sb[:2] = bytes(2)
    for z in range(2, isqrt(ma) + 1):
        if sb[z]:
            sb[z * z :: z] = bytes((ma - z * z) // z + 1)
    for J in js():
        assert J // 24 > 200 and J <= 2**26
        data = []
        for l in range(K // T, K):
            a, b = J * l // K, J * (l + 1) // K
            c = sb[a + 1 : b + 1]
            n = c.count(1)
            idx = c.find(1)
            inv = 0
            while idx != -1:
                inv += SC * J // (a + 1 + idx)
                idx = c.find(1, idx + 1)
            w = floor(LOG * (ll(F(l, K)) + ll(J)))
            assert w > 0
            data.append((l, w, n, inv))
        yield J, data


@cache
def shapes():
    shapes = []
    for gi, rows in read(HERE / "w17.json"):
        assert 100 <= gi <= 150 and len(rows) == T - 1
        st = []
        for row in rows:
            r = row[::-1] + row
            assert len(r) == T and min(r) >= 1 and max(r) <= 10000
            jmp = [
                (j * (N // T), v - u) for j, (u, v) in enumerate(zip([0] + r, r + [0])) if v != u
            ]
            avg = F(sum(r), T)
            C = [F(sum(a * b for a, b in zip(r, r[j:])), T) for j in range(T)]
            q = max(t * F(gi * T, gi * T - 100 * j) for j, t in enumerate(C))
            assert q >= C[0] > 0
            st.append((jmp, avg, C[0], q, max(r), sum(abs(x) for h, x in jmp)))
        shapes.append((gi, st))
    return shapes


def calc(J, data, gi, st):
    # Piecewise affine profiles on j/N. Half-width of displacement falls in (l/N,(l+1)/N].
    # Accumulate numerator sum_d w_d integral f_d via integer slope differences (on centered ramp).
    x0 = [0] * (N + 2)
    x1 = [0] * (N + 2)
    A = B = V = C = H = E = D = TV = err = mx = L = 0
    for l, w, n, inv in data:
        if not n:
            continue
        jmp, avg, I, q, z, tv = st[l * T // K - 1]
        V += w * n * avg
        A += w * w * n * I
        B += w * w * n * q
        H += w * n * q
        C += w * n
        D += w * z * (inv + n)
        TV += 2 * w * tv * (inv + n)
        E += w * (inv + n)
        L += w * n * I
        err += w * tv * n
        mx += w * z * n
        base = w * n * SC * 33 * N
        slope = 40 * w * inv
        for j, df in jmp:
            left = max(0, j - l)
            right = j + l + 1
            a0 = (base - j * slope) * df
            a1 = slope * df
            x0[left] += a0
            x1[left] += a1
            if right <= N:
                x0[right] += 2 * base * df - a0
                x1[right] -= a1
    # Normalize by V. The slope error is <= sum w*n*tv/(SC V).
    assert V > 0
    lower = []
    aa = bb = 0
    den = V * 2 * SC * 33 * N
    for i in range(N + 1):
        aa += x0[i]
        bb += x1[i]
        p = floor(SC * (aa + bb * i) / den - err / V)
        assert p > 0
        lower.append(p)
    lip = D * F(20, 33 * SC) / V
    tv = TV * F(20, 33 * SC) / V
    lo = F(min(lower), SC) - lip / (2 * N)
    assert lo > F(1, 4) and mx <= T * V
    traps = sum(ceil(F(SC**2, x)) * (1 if i in (0, N) else 2) for i, x in enumerate(lower))
    exposure = F(traps, 2 * SC * N) + tv / (8 * N * N * lo**2)
    theta = 2 / lo + lip / lo**2
    assert 1 <= exposure <= 4 and 1 <= theta <= 10**4
    # B for equal slopes, H for different slopes. No prime weight exceeds LOG log d.
    Z = V**2
    return [
        ceil(OUT * x)
        for x in (A / Z, B / Z, L * E / (SC * J * Z), H * LOG / Z, H * C / Z, exposure, theta)
    ]


def gen():
    return [[J, [calc(J, dat, gi, st) for gi, st in shapes()]] for J, dat in allrows()]


@cache
def menu():
    out = {}
    for J, vals in read(HERE / "slope17.json"):
        for i, ((gi, _), v) in enumerate(zip(shapes(), vals, strict=True)):
            out[J, i] = (F(gi, 100), *[F(x, OUT) for x in v])
    return out


if __name__ == "__main__":
    save(HERE / "slope17.json", gen())
