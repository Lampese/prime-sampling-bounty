"""Uniform bins of prime slopes, exact endpoints and rational overlap upper bounds."""

from arithmetic import *
from math import gcd

U = 10**17
K = 16
Ls = (0, 4, 8)
J0 = 10


def items():
    return sorted({k * 2**n for n in range(10, 23) for k in (4, 5, 6, 7)} | {2**25})
