"""Compute every individual support of the polynomials actually used in (W3).
Only the integer witnesses are input."""

from pathlib import Path
from fractions import Fraction as F
from functools import cache
from collections import defaultdict
from itertools import product, combinations
from math import ceil, comb, prod, isqrt
import json

root = Path(__file__).resolve().parents[1]
proof = root / "common"
other = root / "witnesses"
here = Path(__file__).resolve().parent


def read(p):
    return json.loads(p.read_bytes())


@cache
def sources():
    return {
        "o": read(other / "orbit36.json")["witnesses"],
        "s": [json.loads(t) for t in (other / "bank36.jsonl").read_text().splitlines()],
        "c": read(proof / "col-bank.json"),
    }


P = tuple(p for p in range(2, 170) if all(p % q for q in range(2, isqrt(p) + 1)))
DEN = 10**18


def density(k):
    return prod((F(p - 1, p) for p in P[:k]), start=F(1))


@cache
def masks(a, b, k):
    # Product of reference primes, mask of its indices.
    return tuple(
        (sum(1 << i for i in s), prod(P[i] for i in s)) for s in combinations(range(a, b), k)
    )


@cache
def weights():
    ans = []
    for u in (0, 12, 24):
        tmp = [1]
        for i in range(u, 38 if u == 24 else u + 12):
            tmp.extend([x * (P[i] - 1) for x in tmp])
        ans.append(tmp)
    return ans


@cache
def table_counts(ps):
    counts = [1]
    for q in ps:
        counts = [(q - 1) * u + v for u, v in zip(counts + [0], [0] + counts)]
    assert sum(counts) == prod(ps)
    return counts


def exact(r, which, idx):
    doc = sources()[which][idx]
    unit = doc["unit"]
    h = doc["h"]
    sizes = doc["sizes"][:]
    sizes[-1] = r - h - sum(sizes[:-1])
    assert (
        type(unit) == int and unit > 0 and h >= 0 and all(type(w) == int and w >= 0 for w in sizes)
    )
    if which == "o":
        d = doc["degree"]
        keys = [s for s in product(*(range(n + 1) for n in sizes)) if sum(s) <= d]
    else:
        keys = [tuple(t) for t in doc["terms"]]
    assert len(keys) == len(set(keys))
    cols = {s: c for s, c in zip(keys, doc["coeff"], strict=True) if c}
    zero = (0,) * len(sizes)
    assert zero in cols
    assert all(
        all(type(i) == int and 0 <= i <= m for i, m in zip(k, sizes, strict=True))
        and type(c) == int
        for k, c in cols.items()
    )
    # Ordinary integer values on every failure-count tuple.
    tmp = cols
    offset = h
    blocks = []
    probs = []
    for n in sizes:
        blocks.append((offset, offset + n))
        probs.append(table_counts(P[offset : offset + n]))
        offset += n
        work = defaultdict(int)
        for (l, *tail), c in tmp.items():
            for j in range(l, n + 1):
                work[(*tail, j)] += c * comb(j, l)
        tmp = work
    assert len(tmp) == prod(n + 1 for n in sizes) and offset == r
    shift = max(0, unit - tmp[zero], -min(tmp.values()))
    cols[zero] += shift
    one = two = 0
    for a, v in tmp.items():
        t = v + shift
        assert t >= (unit if a == zero else 0)
        weight = prod(f[i] for i, f in zip(a, probs))
        one += t * weight
        two += t * t * weight
    del tmp, work
    # Expand monomial by monomial and enumerate all submasks. All nonzero
    # exponents on one support are equal in the reference group.
    den = prod(P[h:r])
    z = defaultdict(int)
    terms = 0
    for key, c in cols.items():
        for items in product(*(masks(a, b, k) for (a, b), k in zip(blocks, key))):
            terms += 1
            value = c * (den // prod(i[1] for i in items))
            start = sum(i[0] for i in items)
            sub = start
            while True:
                z[sub] += value
                if not sub:
                    break
                sub = (sub - 1) & start
    assert z[0] == one
    q0, q1, q2 = weights()
    norm = energy = 0
    for mask, coef in z.items():
        w = q0[mask & 4095] * q1[(mask >> 12) & 4095] * q2[mask >> 24]
        norm += w * abs(coef)
        energy += w * coef * coef
    assert energy == two * den
    den *= unit
    head = density(h)
    base = density(r)
    c = head / (base * den)
    mu = c * one
    val = (mu - 1, head * energy / (den * base) ** 2 - mu * mu, c * ((1 << h) * norm - one))
    assert val[0] >= 0 and min(val[1:]) > 0
    return tuple(ceil(k * DEN) for k in val), terms, len(z)
