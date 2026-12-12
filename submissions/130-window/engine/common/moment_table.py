"""First moments of max(d,e)/gcd(d,e) for 1<=d,e<=J."""

from arithmetic import *


def rows(maxk=22):
    from array import array

    n = 1 << maxk
    phi = array("I", range(n + 1))
    for k in range(2, n + 1):
        if phi[k] == k:
            for j in range(k, n + 1, k):
                v = phi[j]
                phi[j] = v - v // k
    # Prefix sums of phi(t)*t^a on a 10^-7 upper grid.
    ids = {0, 1}
    for i in range(maxk + 1):
        J = 1 << i
        k = 1
        while k <= J:
            k = J // (J // k) + 1
            ids.add(k - 1)
    sums = {0: (0, 0, 0, 0)}
    n0 = n1 = n2 = n4 = 0
    for k in range(2, n + 1):
        v = 2 * phi[k]
        r = isqrt(k * 10**28)
        n0 += v
        n1 += v * k
        n2 += v * (isqrt(k * 10**14) + 1)
        n4 += v * (isqrt(r) + 1)
        if k in ids:
            sums[k] = (n0, n1, n2, n4)
    sums[1] = sums[0]
    ans = []
    for i in range(maxk + 1):
        J = 1 << i
        k = 2
        h = [J, J, J * 10**7, J * 10**7]
        while k <= J:
            f = J // k
            v = J // f
            for j in range(4):
                h[j] += f * (sums[v][j] - sums[k - 1][j])
            k = v + 1
        assert h[0] == J * J
        ans.append(
            [J, ceil(F(h[1] * 10**6, h[0])), ceil(F(h[2], 10 * h[0])), ceil(F(h[3], 10 * h[0]))]
        )
    return ans


if __name__ == "__main__":
    save(sys.argv[1], rows())
