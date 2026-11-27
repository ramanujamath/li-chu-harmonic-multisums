"""Definitions of the nine harmonic sums S1..S9 (kernels and weights) and their
direct numerical values, shared by the check scripts."""
from nlib import harmonic_series_sum

wP = (3, 3, 0)                 # P_k = 3H_{3k} - H_k           (period 3)
wA = (3, 3, 0, 3, 3, 0)        # A_k = 3H_{6k} - H_{2k}        (period 6)
wB = (3, 0, 0, 0, 3, 0)        # B_k = 3O_{3k} - O_k
wC = (3, -3, 0, -3, 3, 0)      # C_k = 3Hbar_{6k} - Hbar_{2k}

# (numerator coefficients, [(alpha, beta, exponent)], weight, period)
SUMS = {
    1: ([1, 2], [(3, 1, 2), (3, 2, 2)], wP, 3),
    2: ([0, 1], [(3, -1, 2), (3, 1, 2)], wP, 3),
    3: ([1, 2], [(3, 1, 1), (3, 2, 1), (6, 1, 1), (6, 5, 1)], wA, 6),
    4: ([1, 2], [(3, 1, 1), (3, 2, 1), (6, 1, 1), (6, 5, 1)], wB, 6),
    5: ([0, 1], [(3, 2, 1), (3, -2, 1), (6, 1, 1), (-6, 1, 1)], wB, 6),
    6: ([0, 1], [(3, -2, 1), (3, 2, 1), (6, -1, 1), (6, 1, 1)], wC, 6),
    7: ([1, 4], [(3, 1, 1), (3, 2, 1), (6, 1, 1), (6, -1, 1)], wA, 6),
    8: ([1, 4], [(3, -1, 1), (3, 1, 1), (6, 1, 1), (6, 5, 1)], wA, 6),
    9: ([1, -4], [(3, -1, 1), (3, 1, 1), (6, -5, 1), (6, -1, 1)], wA, 6),
}

_cache = {}


def S(j):
    if j not in _cache:
        numer, fac, w, d = SUMS[j]
        _cache[j] = harmonic_series_sum(numer, fac, list(w), d)
    return _cache[j]
