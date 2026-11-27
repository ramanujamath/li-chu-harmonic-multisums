"""Theorem 2.1: the nine harmonic sums S1..S9.

Each sum is computed directly from its definition (first 3000 terms exactly,
the tail from the exact asymptotic expansion of the summand, summed by
Euler-Maclaurin; see nlib.py) and compared with the closed form.
The constants L = L(2,chi_{-3}), D = Li2(-1/3), P = Im Li3(1 - omega) are
computed independently (trigamma values; polylogarithm series / expansions).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nlib import check, check_close, finish, PI, L2, L3, SQ3, ZETA3, LCHI as L, DLOG as D, PIM as P, psi1
from sums import S, wP, wA, wB, wC

print("constants")
check_close(L, 0.781302412896486296867187429624, "L(2,chi_-3) from trigamma values", 1e-14)
check_close(D, -0.30903312648780845, "Li2(-1/3) (series)")
print(f"  P = Im Li3(1-omega) = {P:.15f}")
import cmath
import nlib
Winv = 1 / nlib.W
lg = cmath.log(-nlib.W)
P_inv = (nlib._li_series(3, Winv, 400) - nlib.ZETA2 * lg - lg ** 3 / 6).imag
check_close(P, P_inv, "P via the inversion formula Li3(z) = Li3(1/z) - zeta(2)log(-z) - log^3(-z)/6", 1e-13)

print("the summation method: known Euler sums and stability in the cut-off N")
from nlib import harmonic_series_sum
check_close(harmonic_series_sum([1], [(1, 0, 2)], [1], 1), 2 * ZETA3, "sum H_k/k^2 = 2 zeta(3)", 1e-14)
check_close(harmonic_series_sum([1], [(1, 0, 3)], [1], 1), PI ** 4 / 72, "sum H_k/k^3 = pi^4/72", 1e-14)
from sums import SUMS
okN = True
for j, (numer, fac, w, d) in SUMS.items():
    okN &= abs(harmonic_series_sum(numer, fac, list(w), d, N=800) - harmonic_series_sum(numer, fac, list(w), d, N=3000)) < 1e-15
check(okN, "each S_j changes by < 1e-15 when the direct cut-off moves from N = 800 to N = 3000")

print("harmonic weights: residue vectors (20) reproduce the defining combinations")
import math
from fractions import Fraction as Fr


def H(n): return sum(Fr(1, j) for j in range(1, n + 1))
def O(n): return sum(Fr(1, 2 * j - 1) for j in range(1, n + 1))
def Hb(n): return sum(Fr((-1) ** (j - 1), j) for j in range(1, n + 1))
def hw(w, d, k): return sum(Fr(w[(m - 1) % d], m) for m in range(1, d * k + 1))


ok = all(hw(wP, 3, k) == 3 * H(3 * k) - H(k) and hw(wA, 6, k) == 3 * H(6 * k) - H(2 * k)
         and hw(wB, 6, k) == 3 * O(3 * k) - O(k) and hw(wC, 6, k) == 3 * Hb(6 * k) - Hb(2 * k)
         for k in range(0, 12))
check(ok, "P_k, A_k, B_k, C_k equal sum_{m<=dk} w(m)/m for k <= 11")
check(all(hw(wC, 6, k) == 2 * hw(wB, 6, k) - hw(wA, 6, k) for k in range(12)), "C_k = 2B_k - A_k")

print("Theorem 2.1")
claims = {
    1: -2 / SQ3 * P + L / 2 - 2 * PI ** 2 / 27 + PI / (3 * SQ3) - PI * L3 ** 2 / (6 * SQ3) - 13 * PI ** 3 / (162 * SQ3),
    2: P / (2 * SQ3) + PI * L3 ** 2 / (24 * SQ3) + PI ** 3 / (72 * SQ3) + 13 * ZETA3 / 108,
    3: D / 9 - 4 * L2 ** 2 / 27 + 16 * L2 / 27 + L3 ** 2 / 18 - 5 * PI ** 2 / 162 - PI / (36 * SQ3),
    4: D / 18 + 8 * L2 / 27 + L3 ** 2 / 36 - 13 * PI ** 2 / 324 + 11 * PI / (108 * SQ3),
    5: D / 180 - L / 24 + 2 * L2 / 135 + L3 ** 2 / 360 - PI ** 2 / 3240,
    6: L / 30 - 2 / 135 * (L2 ** 2 + L2),
    7: L / 12 + 4 * L2 / 27 - 2 * PI * L3 / (9 * SQ3) + PI ** 2 / 27 - PI / (54 * SQ3),
    8: 5 * L / 24 + 4 * L2 / 27 - PI * L3 / (9 * SQ3) + PI ** 2 / 162 - 5 * PI / (216 * SQ3),
    9: -5 * L / 24 - 4 * L2 / 27 - PI * L3 / (9 * SQ3) + PI ** 2 / 162 - 5 * PI / (216 * SQ3),
}
for j in range(1, 10):
    check_close(S(j), claims[j], f"S{j}: direct summation equals (6)-(14)")

print("Lemma 4.1")
check_close(S(1) + 4 * S(2), PI / (3 * SQ3) - 2 * PI ** 2 / 27 + L / 2 + 13 * ZETA3 / 27 - 2 * PI ** 3 / (81 * SQ3),
            "(44): S1 + 4 S2")
finish("check_A_nine_sums")
