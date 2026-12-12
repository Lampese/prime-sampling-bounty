"""Build a pointwise Brun majorant and its Fourier transform in a single recursion."""

from arith22 import *


def roots():
    a = []
    for k in range(16):
        low = 2**20
        top = 2 * low
        while top - low > 1:
            t = (top + low) // 2
            if t**16 <= 1 << (320 + k):
                low = t
            else:
                top = t
        a.append(low)
    return tuple(a)


DYADIC = roots()


def make(r, bits):
    primes = ar.ps[:r]
    D = prod(primes)
    assert 24 < r <= 38 and 18 <= bits <= 36
    costs = [(v**16 - 1).bit_length() for v in primes]
    radix = list(accumulate(primes, lambda a, b: a * b, initial=1))

    @cache
    def node(i, j, above):
        # The terminal constant or either continuation is certified by induction.
        if j >= bits * 16:
            return (radix[i], 1, 1) if above else (0, 0, 0)
        if not i:
            return 1, 1, 1
        m, a, _ = node(i - 1, j, above)
        n, b, _ = node(i - 1, j + costs[i - 1], not above)
        main = m * primes[i - 1] - n
        size = a + b
        W = radix[i] * DYADIC[j % 16] << (20 + j // 16)
        if above:
            if ((main - radix[i]) << (bits + 40)) + (size - 1) * W >= 0:
                return radix[i], 1, 1
        elif main << (bits + 40) <= size * W:
            return 0, 0, 0
        return main, size, 2

    t, n, _ = node(r, 0, True)

    # Tensor expansion of y_i=(1+sum of nonconstant characters)/v_i.
    # The denominator D is common to every leaf. The signed multiplier
    # includes all parent variables. The two pieces share lower coordinates.
    def expand(i, j, above, factor):
        val, number, how = node(i, j, above)
        if how < 2:
            assert how == number and val == how * radix[i]
            return {0: factor} if how else {}
        m = i - 1
        a = expand(m, j, above, factor)
        assert factor % primes[m] == 0
        b = expand(m, j + costs[m], not above, -factor // primes[m])
        bit = 1 << m
        for k, z in b.items():
            a[k] = a.get(k, 0) + z
            a[k + bit] = z
        return a

    tab = expand(r, 0, True, D)
    assert tab.pop(0) == t and t * ar.g(r).denominator >= D * ar.g(r).numerator
    tables = []
    for k in (0, 12, 24):
        x = [1]
        for p in primes[k : (k + 12 if k != 24 else r)]:
            x.extend([v * (p - 1) for v in x])
        tables.append(x)
    a, b, c = tables
    rows = {}
    for mask, z in tab.items():
        if not z:
            continue
        m = a[mask & 4095] * b[(mask >> 12) & 4095] * c[mask >> 24]
        j = (D // abs(z)).bit_length()
        w = rows.setdefault(j, [0, 0, 0])
        w[0] += abs(z) * m
        w[1] += z * z * m
        w[2] += 1
    data = [[k, *rows[k]] for k in sorted(rows)]
    del tab
    node.cache_clear()
    print("P22", r, bits, n, len(data), sum(x[-1] for x in data), t, flush=True)
    return D, t, data


def make_all(outfile=None, ranks=range(34, 39)):
    tab = {}
    for r in ranks:
        for bit in (27, 29, 32, 35):
            tab[r, bit] = make(r, bit)
        if r == 34:
            old = json.loads((ROOT / "common/tree16.json").read_bytes())
            assert {k: (sc, t, w) for k, s, sc, t, n, w in old} == {
                b: tab[r, b] for b in (27, 29, 32, 35)
            }
            print("All four dyadic expansions at r=34 agree.", flush=True)
        if outfile:
            outfile.write_text(
                json.dumps([[r, b, *vals] for (r, b), vals in tab.items()], separators=(",", ":"))
            )
    return tab


def read_table(f):
    return {(r, b): (d, t, rows) for r, b, d, t, rows in json.loads(f.read_bytes())}


if __name__ == "__main__":
    assert __debug__
    make_all(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
