"""Independent ordinary-rectangle polynomial and character calculation for [130,131].
Construct centered coefficients by adding each monomial to all of its submasks.
No Orbit, grouped coefficient bank, Cauchy or packet code is used by this module.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import ceil, floor, comb, prod, isqrt
from functools import cache
from itertools import combinations, product
from pathlib import Path
from json import loads


def load(name):
    return loads((Path(__file__).resolve().parent / name).read_text())


P = tuple(p for p in range(2, 169) if all(p % i for i in range(2, isqrt(p) + 1)))
assert len(P) >= 35
I = 10**10
A = (0, 1)
B = (0, 2)
C = (0, 3)


def density(seq):
    return prod(F(p - 1, p) for p in seq)


allg = density(P[:34])
no7 = tuple(p for p in P if p != 7)[:34]
g7 = density(no7)


@cache
def tag(mask):
    seq = [q for i, q in enumerate(P) if (mask >> i) & 1]
    n = len(seq)
    assert 1 <= n <= 10 and min(seq) >= 5
    d = prod(q - 1 for q in seq)
    if n == 1:
        return (1, d)
    stride = 2 ** max(0, d.bit_length() - 4)
    ratio = ceil(F(20 * prod(seq), d))
    bound = min(10**6, (d // stride) * stride)
    assert bound <= d and F(prod(seq), d) <= F(ratio, 20)
    return min(3, n), ratio * 2**40 + bound


def expand(o):
    h = o["h"]
    sizes = o["sizes"]
    n = sum(sizes) + h
    top = o["degree"]
    assert tuple(o["active"]) == P[:n] and h >= 2 and n <= 34
    unit = o["unit"]
    co = o["coeff"][:]
    assert type(unit) == int and unit > 0 and all(type(v) == int for v in co)
    multi = list(product(*(range(k + 1) for k in sizes)))
    powers = [m for m in multi if sum(m) <= top]
    assert not any(powers[0]) and len(co) == len(powers)
    # Pointwise majorization on all failure-count tuples.
    required = 0
    for x in multi:
        value = sum(a * prod(comb(w, v) for w, v in zip(x, t)) for a, t in zip(co, powers) if a)
        required = max(required, (0 if any(x) else unit) - value)
    co[0] += required
    # The complete denominator is the same for every centered mask.
    prim = prod(P[h:n])
    base = density(P[:h]) / (unit * prim)
    bins = []
    start = h
    for sz in sizes:
        bins.append(tuple(range(start, start + sz)))
        start += sz
    z = defaultdict(int)
    for a, t in zip(co, powers):
        if a == 0:
            continue
        for ss in product(*(combinations(ids, k) for ids, k in zip(bins, t))):
            picks = sum(ss, ())
            coef = a * (prim // prod(P[i] for i in picks))
            m = sum(1 << i for i in picks)
            k = m
            while True:
                z[k] += coef
                if k == 0:
                    break
                k = (k - 1) & m
    assert z[0] > 0 and allg <= base * z[0] <= 1
    amounts = {}
    for m, u in z.items():
        if u:
            amt = abs(u) * prod(q - 1 for i, q in enumerate(P) if (m >> i) & 1)
            for j in range(1 << (h - 2)):
                amounts[m + 4 * j] = amt
    return amounts, base


def pack(head, src, unit):
    # Each entry stands for four equally large masses on coordinates 2 and 3.
    extra = defaultdict(int)
    left = src.copy()
    for h in range(head, 2, -1):
        for t in sorted({q >> h << h for q in left}):
            faces = [t + i for i in range(0, 1 << h, 4)]
            amount = min(left.get(i, 0) for i in faces)
            if amount:
                for i in faces:
                    left[i] -= amount
                key = (h,) + (tag(t) if t else (0, 0))
                extra[key] += amount * (4 * len(faces) - int(not t))
    inner = left.pop(0) * 3
    for x, n in left.items():
        if n:
            extra[tag(x)] += 4 * n
    assert sum(extra.values()) + inner == 4 * sum(src.values()) - src[0]
    return (
        floor(I * (1 - unit * src[0])),
        ceil(I * unit * inner),
        tuple((k, ceil(I * v * unit)) for k, v in sorted(extra.items())),
    )


@cache
def rows():
    out = []
    for item in load("polys.json"):
        data, base = expand(item)
        for h in (2, 3, 4):
            row = pack(h, data, base)
            if row not in out:
                out.append(row)
    for k in (2, 3, 4):
        for h in range(2, k + 1):
            z = {4 * i: 1 for i in range(1 << (k - 2))}
            row = pack(h, z, density(P[:k]))
            if row not in out:
                out.append(row)
    assert len(out) == 39
    return tuple(out)


@cache
def plain(ps):
    # Ordinary Bonferroni polynomial with a short exact head. Form derivatives
    # explicitly at every singleton and every unordered pair in the tail.
    out = []
    for head in range(1, 13):
        H = density(ps[:head])
        for k in range(head, 35):
            q = tuple(F(1, p) for p in ps[head:k])
            m = sum(q)
            if m > 1:
                break
            mu = 1 - m + sum(a * b for a, b in combinations(q, 2))
            d = sum((1 - m + t) * (1 - t) for t in q)
            e = sum((1 - a) * (1 - b) for a, b in combinations(q, 2))
            norm = 2**head * H * (mu + d + e) - H * mu
            out.append((ceil(I * H * mu), ceil(I * norm)))
    return tuple(sorted(set(out)))


@cache
def head(seq, inner, pm, r):
    assert seq[0] == 2
    # Sum over *all* exponent choices. Aggregate by zero/nonzero odd coordinates.
    target = {2: 500, 3: 442, 5: 387, 7: 355}
    T = {q: F(1, 2) + F(pm * (target[q] - 500), 4000) for q in seq}
    wt = defaultdict(F)
    v = F(0)
    b = F(0)
    d = F(0)
    p = F(0)
    for record in product(*(range(q) for q in seq)):
        if inner and not any(record):
            continue
        a = prod(F(1, 2 * (q - 1)) if e else F(1, 2) for q, e in zip(seq, record))
        u = prod((1 - T[q]) / (q - 1) if e else T[q] for q, e in zip(seq, record))
        v += a
        b += u
        d += u * u
        p += a * a / u
        wt[tuple(e != 0 for e in record[1:])] += u
    H = p * b / (v * v)
    D = d / (b * b)
    C0 = F(0)
    for cell in product(*[range(q) for q in seq[1:]]):
        x = sum(
            u * prod(F(-1, q - 1) for q, e, y in zip(seq[1:], cell, t) if e and y)
            for t, u in wt.items()
        )
        C0 += (x / b) ** (2 * r)
    return D, D * prod(seq[1:]), C0, H


def outer(n, code, r):
    if n == 0:
        return F(1), F(1), F(1)
    tag_ratio, prodlo = divmod(code, 1 << 40)
    d = F(1, prodlo)
    if n == 1:
        return d, 1 + d, 1 + d ** (2 * r - 1)
    maximum = 2 if n == 2 else 10
    primes = P[2 : 2 + maximum]
    md = min(F(tag_ratio, 20), 1 / density(primes))
    C0 = min(prod(1 + F(1, q - 1) ** (2 * r - 1) for q in primes), 1 + (md - 1) / 4 ** (2 * r - 2))
    return d, md, C0


@cache
def polynomial_packet(key):
    if key == A:
        headsize = 0
        count = code = 0
        variants = [("single", 0)]
        ds = F(2)
    elif key == B:
        headsize = 2
        count = code = 0
        variants = [("free", 0)]
        ds = F(1, 2)
    elif key == C:
        headsize = 2
        count = code = 0
        variants = [("inside", 0)]
        ds = F(8, 9)
    else:
        headsize = key[0] if len(key) == 3 else 2
        count, code = key[-2:]
        if len(key) == 2:
            variants = [("single", 0), ("free", 0), ("odd", 0)]
        elif count:
            variants = [("free", j) for j in (0, 3)]
        else:
            variants = [("inside", j) for j in (0, 2, 3, 4)]
        if count:
            d, md, _ = outer(count, code, 2)
            ds = d * md * F(2, 2**headsize)
        else:
            ds = F(2 * 2**headsize, (2**headsize - 1) ** 2)
    choices = []
    for r in (2, 3):
        a, b, c = outer(count, code, r)
        for kind, pm in variants:
            if kind == "single":
                D = MD = lab = H = F(1)
            elif kind == "odd":
                D, MD, lab, H = F(3, 8), F(9, 8), 1 + F(2, 4 ** (2 * r)), F(1)
            else:
                D, MD, lab, H = head(P[:headsize], kind == "inside", pm, r)
            D *= a
            MD *= b
            lab *= c
            assert D <= 1 and MD <= 10 and lab <= 100 and H <= 3
            free = int(kind in ("free", "inside"))
            physical = lab * ((2 * r - 2) ** 2 - 1 + F(free * (4 * r - 3), 2))
            frequency = lab * (4**r - 2 - comb(2 * r, r) - 2 + free)
            paired = (2 if r == 2 else 15) * D ** (r - 1) * MD
            choices.append((r, physical, frequency, paired, H, D))
    return ds, tuple(choices)


def mixed_upper(o):
    """Exact L1 mass for a 34-coordinate majorant via a sparse subset expansion."""
    h = o["h"]
    sizes = o["sizes"][:]
    sizes[-1] = 34 - h - sum(sizes[:-1])
    unit = o["unit"]
    assert min(sizes) > 0 and h >= 1 and type(unit) == int and unit > 0
    if "terms" in o:
        terms = tuple(map(tuple, o["terms"]))
    else:
        allowed = product(*(range(min(x, o["degree"]) + 1) for x in sizes))
        terms = tuple(t for t in allowed if sum(t) <= o["degree"])
    coefficients = {k: n for k, n in zip(terms, o["coeff"], strict=True)}
    zero = (0,) * len(sizes)
    assert len(coefficients) == len(terms) and zero in coefficients
    assert all(
        type(a) == int and len(k) == len(sizes) and all(0 <= n <= m for n, m in zip(k, sizes))
        for k, a in coefficients.items()
    )
    # At every step retain the exact integral value, in units of 1/unit,
    # in the processed coordinates. The other coordinates stay in binomial basis.
    work = {k: v for k, v in coefficients.items() if v != 0}
    for width in sizes:
        tab = defaultdict(int)
        for t, c in work.items():
            k = t[0]
            for i in range(k, width + 1):
                tab[t[1:] + (i,)] += comb(i, k) * c
        work = tab
    shift = max(0, -min(work.values()), unit - work[zero])
    coefficients[zero] += shift
    assert work[zero] + shift >= unit
    # Expand products directly. All nonzero exponents of a fixed support
    # have equal absolute value. Weight each after cancellation.
    z = defaultdict(int)
    d = prod(P[h:34])
    q = h
    ids = []
    for w in sizes:
        ids.append(range(q, q + w))
        q += w
    for t, c in coefficients.items():
        if c == 0:
            continue
        for sel in product(*(combinations(U, i) for U, i in zip(ids, t))):
            faces = sum(sel, ())
            a = c * (d // prod(P[j] for j in faces))
            mask = sum(1 << j for j in faces)
            b = mask
            while True:
                z[b] += a
                if b == 0:
                    break
                b = (b - 1) & mask
    norm = sum(
        abs(v) * prod(p - 1 for i, p in enumerate(P[:34]) if b >> i & 1) for b, v in z.items()
    )
    q = density(P[:h]) / (d * unit * allg)
    avg = z[0] * q
    non = (2**h * norm - z[0]) * q
    assert avg >= 1 and non > 0
    return ceil(I * (avg - 1)), ceil(I * non)


@cache
def mixed_menu():
    lab = Path(__file__).resolve().parents[1] / "witnesses"
    orbit = loads((lab / "orbit36.json").read_text())["witnesses"]
    sparse = [loads(s) for s in (lab / "bank36.jsonl").read_text().splitlines() if s]
    column = load("col-bank.json")
    bank = [orbit[i] for i in (6, 25, 32)] + [sparse[15]] + [column[i] for i in (0, 2, 4, 5, 9)]
    precise = [mixed_upper(o) for o in bank]
    choices = precise + [(ceil(a / allg) - I, ceil(b / allg)) for a, b in plain(P[:34])]
    used = [
        v
        for v in sorted(set(choices))
        if not any(z != v and z[0] <= v[0] and z[1] <= v[1] for z in choices)
    ]
    # Verify all 15 tariff pairs by coordinatewise domination.
    reference = [
        (1873652562, 35651620727896),
        (2147765029, 27246908246137),
        (2277364156, 24188711259898),
        (2849194189, 14257675688016),
        (3045601773, 12269228946836),
        (3261025780, 10386349327228),
        (3492803857, 8590204491676),
        (3657161701, 7402595086255),
        (4069314412, 5363255797649),
        (4438903785, 4278637930569),
        (4880137519, 3195831009615),
        (5125202747, 2650954997975),
        (5892957357, 1797568229037),
        (6571122240, 1276166375585),
        (7432640488, 855000746858),
    ]
    for a, b in reference:
        assert any(u <= a and v <= b for u, v in used), (a, b)
    print(
        "Tags19 mixed-rectangle checks",
        len(bank),
        "exact expansions;",
        len(reference),
        "tariffs covered",
    )
    return tuple(used)
