"""Sections 5 and 6: the thirteen accelerated series and the rational series R29.

* T19..T31 are summed directly from their definitions in Appendix A (the terms
  decay like 4^-n; 80 terms are used) and compared with Theorem 5.1.
* The substitution formulas (71) and (72): with the directly computed S_j and
  T_j, the listed constants R_j are recovered, and (72) holds with
  zeta(2,a) = psi1(a).
* The two relations (73).
* Proposition 6.1: the partial fractions (exact), the value of R29 by direct
  summation, and the equivalence with Li and Chu's expression.
"""
import math
import os
import sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nlib import (check, check_close, finish, PI, L2, L3, SQ3, ZETA3, LCHI as L, DLOG as D, PIM as P, psi1,
                  rational_series_sum)
from sums import S

NT = 80


def poch(a, n):
    r = 1.0
    for h in range(n):
        r *= a + h
    return r


def Bab(a, b, n):
    """(-1/4)^n (1)_n (1/2)_n / ((a)_n (b)_n), by the term ratio."""
    r = 1.0
    for h in range(n):
        r *= -0.25 * (1 + h) * (0.5 + h) / ((a + h) * (b + h))
    return r


def Kab(a, b, n):
    """(-1/4)^n (1)_n^3 / ((3/2)_n (a)_n (b)_n), by the term ratio."""
    r = 1.0
    for h in range(n):
        r *= -0.25 * (1 + h) ** 3 / ((1.5 + h) * (a + h) * (b + h))
    return r


Hc = [0.0]
for j in range(1, 6 * NT + 20):
    Hc.append(Hc[-1] + 1 / j)
Oc = [0.0]
for j in range(1, 6 * NT + 20):
    Oc.append(Oc[-1] + 1 / (2 * j - 1))
H = lambda n: Hc[n]
O = lambda n: Oc[n]

T = {}
T[19] = math.fsum(Kab(4 / 3, 5 / 3, n) * ((11 + 15 * n) * (2 * O(n + 1) - 3 * H(n)) - 6) for n in range(NT))
T[20] = math.fsum(Kab(4 / 3, 5 / 3, n) * ((11 + 15 * n) * (9 * H(3 * n + 2) - 2 * O(n + 1)) - 21) for n in range(NT))
T[21] = math.fsum(Kab(2 / 3, 4 / 3, n) * (3 * (11 + 21 * n) + (2 + 3 * n) * (7 + 15 * n) * (3 * H(n) - 2 * O(n + 1)))
                  for n in range(NT))
T[22] = math.fsum(Kab(2 / 3, 4 / 3, n) * (3 * (7 + 6 * n) + (2 + 3 * n) * (7 + 15 * n) * (2 * O(n + 1) - 9 * H(3 * n + 1)))
                  for n in range(NT))
TAB2 = {
    23: (4 / 3, 5 / 3, lambda n: (17 + 30 * n) * (H(n) + 6 * O(3 * n + 1)) + 36 * (3 + 4 * n) / (5 + 6 * n)),
    24: (4 / 3, 5 / 3, lambda n: (17 + 30 * n) * H(2 * n) + 3 * (5 + 4 * n) / (2 * (1 + n))),
    25: (4 / 3, 5 / 3, lambda n: (17 + 30 * n) * H(6 * n + 4)
         - (137 + 536 * n + 684 * n ** 2 + 288 * n ** 3) / (6 * (1 + n) * (1 + 2 * n) * (5 + 6 * n))),
    26: (1 / 3, 2 / 3, lambda n: (53 + 136 * n + 84 * n ** 2) / (16 * (1 + n) * (2 + 3 * n))
         + (5 + 6 * n) * (19 + 30 * n) * H(2 * n) / (24 * (2 + 3 * n))),
    27: (1 / 3, 2 / 3, lambda n: (1 + 2 * n) * (5 + 6 * n) ** 2 / (16 * (1 + n) * (2 + 3 * n) ** 2)
         + (5 + 6 * n) * (19 + 30 * n) * (3 * H(3 * n) - H(n)) / (48 * (2 + 3 * n))),
    28: (1 / 3, 2 / 3, lambda n: (3 + 2 * n) * (5 + 6 * n) * (7 + 12 * n) / (16 * (1 + n) * (2 + 3 * n) * (1 + 6 * n))
         + (5 + 6 * n) * (19 + 30 * n) * (3 * O(3 * n) - O(n)) / (24 * (2 + 3 * n))),
    29: (5 / 6, 7 / 6, lambda n: 6 + (13 + 30 * n) * H(2 * n + 1)),
    30: (1 / 6, 5 / 6, lambda n: (2 + 3 * n) * (23 + 30 * n) * H(2 * n) / ((1 + 6 * n) * (5 + 6 * n))
         + (1 + 54 * n + 72 * n ** 2) / (2 * (1 + 2 * n) * (1 + 6 * n) * (5 + 6 * n))),
    31: (1 / 6, 5 / 6, lambda n: 3 * (13 + 42 * n) / 10 + (2 + 3 * n) * (1 + 6 * n) * H(2 * n + 1)),
}
for j, (a, b, f) in TAB2.items():
    T[j] = math.fsum(Bab(a, b, n) * f(n) for n in range(NT))

check(abs(Kab(4 / 3, 5 / 3, NT)) * NT ** 3 < 1e-30 and abs(Bab(1 / 6, 5 / 6, NT)) * NT ** 3 < 1e-30,
      "the terms beyond n = 80 are negligible (geometric decay 4^-n)")

print("Theorem 5.1")
claims = {
    19: -4 / SQ3 * (36 * P + 3 * PI * L3 ** 2 + PI ** 3),
    20: 4 / SQ3 * (36 * P + 3 * PI * L3 ** 2 + 7 / 3 * PI ** 3),
    21: -18 * L - 1 / SQ3 * (72 * P + 6 * PI * L3 ** 2 + 2 * PI ** 3),
    22: 72 * L + 1 / SQ3 * (72 * P + 6 * PI * L3 ** 2 + 14 / 3 * PI ** 3),
    23: -32 * D - 16 * L3 ** 2 + 128 / 3 * L2 ** 2 + 80 * PI ** 2 / 9,
    24: -16 * D - 8 * L3 ** 2 + 8 * PI ** 2 / 9,
    25: -16 / 3 * D - 8 / 3 * L3 ** 2 + 8 * PI ** 2 / 3,
    26: 1 + 2 / 3 * D + 1 / 3 * L3 ** 2 - 8 / 3 * L2 - PI ** 2 / 27,
    27: 8 / 9 * L2 ** 2 - 8 / 3 * L2 - 4 * PI ** 2 / 27,
    28: -8 / 9 * L2 ** 2 - 2 / 3 * L2 - 4 * PI ** 2 / 27,
    29: 6 * L + 8 * PI / SQ3 - 4 * PI * L3 / SQ3,
    30: 6 * L - 4 * PI * L3 / SQ3,
    31: -6 * L - 24 / 5 - 48 * PI / (5 * SQ3) + 4 * PI * L3 / SQ3,
}
for j in range(19, 32):
    check_close(T[j], claims[j], f"T{j}: direct summation equals ({39 + j})", 1e-11)

print("the substitution formulas (71) and (72)")
Rlist = {
    23: 32 * L2 / 27 - PI / (18 * SQ3),
    24: 8 * L2 / 27 - PI ** 2 / 27 + 11 * PI / (108 * SQ3),
    25: 32 * L2 / 27 - 4 * PI ** 2 / 81 + 11 * PI / (27 * SQ3),
    26: 1 + 5 * L - 40 * L2 / 9,
    27: 2 * L - 32 * L2 / 9 - 4 * PI ** 2 / 27,
    28: -2 * L + 2 * L2 / 9 - 4 * PI ** 2 / 27,
    29: 25 * PI / (3 * SQ3) - 8 * L2 / 3 - 2 * PI ** 2 / 3 + 9 * L / 2,
    30: -1.5 * L - 16 * L2 / 3 - 2 * PI ** 2 / 9 + 5 * PI / (6 * SQ3),
    31: -13.5 * L - 313 * PI / (30 * SQ3) - 24 / 5 - 16 * L2 / 3 + 2 * PI ** 2 / 9,
}
rel = {23: (144, -288, 3), 24: (288, -288, 4), 25: (24, -96, 4), 26: (1, 120, 5), 27: (1, -60, 6), 28: (1, 60, 6),
       29: (1, 18, 7), 30: (1, 36, 8), 31: (1, -36, 9)}
for j, (cr, cs, si) in rel.items():
    check_close(cr * Rlist[j] + cs * S(si), T[j], f"(71): T{j} = {cr} R{j} {'+' if cs > 0 else '-'} {abs(cs)} S{si}", 1e-11)
z13, z23 = psi1(1 / 3), psi1(2 / 3)
check_close(z13, 2 * PI ** 2 / 3 + 4.5 * L, "zeta(2,1/3) = 2pi^2/3 + 9L/2")
check_close(z23, 2 * PI ** 2 / 3 - 4.5 * L, "zeta(2,2/3) = 2pi^2/3 - 9L/2")
check_close(psi1(4 / 3), z13 - 9, "zeta(2,4/3) = zeta(2,1/3) - 9")
check_close(16 * PI ** 3 / (9 * SQ3) + 8 * z23 - 8 * PI * SQ3 + 72 * S(1), T[19], "(72) T19", 1e-11)
check_close(32 * PI ** 3 / (9 * SQ3) - 8 * z23 + 8 * PI * SQ3 - 72 * S(1), T[20], "(72) T20", 1e-11)
check_close(8 * PI ** 2 / 3 + 52 / 3 * ZETA3 - 4 * z13 - 144 * S(2), T[21], "(72) T21", 1e-11)
check_close(16 * z13 - 52 / 3 * ZETA3 - 32 * PI ** 2 / 3 + 8 * PI ** 3 / (3 * SQ3) + 144 * S(2), T[22], "(72) T22", 1e-11)

# two rational series whose definitions were checked against Li and Chu's paper
R23 = rational_series_sum([7, 16], [(3, 1, 1), (3, 2, 1), (6, 1, 1), (6, 5, 1)])
check_close(R23, Rlist[23], "R23 = sum (7+16k)/((3k+1)(3k+2)(6k+1)(6k+5)) equals the listed value", 1e-12)
p31 = [Fr(0)] * 5
for i, a in enumerate([1, -4]):
    for j, b in enumerate([125, -1947, -8064, 13716]):
        p31[i + j] += Fr(9 * a * b, 5)
R31 = rational_series_sum(p31, [(3, -1, 1), (3, 1, 2), (6, -5, 2), (6, -1, 2)])
check_close(R31, Rlist[31], "R31 = sum 9(1-4k)(125-1947k-8064k^2+13716k^3)/(5(3k-1)(3k+1)^2(6k-5)^2(6k-1)^2)", 1e-12)

print("(73)")
check_close(3 * T[25] - T[24], 64 * PI ** 2 / 9, "3 T25 - T24 = 64 pi^2/9", 1e-11)
check_close(T[29] - T[30], 8 * PI / SQ3, "T29 - T30 = 8 pi/sqrt3", 1e-11)

print("Proposition 6.1")
# numerator 9(4k+1)(5-57k-531k^2-702k^3), expanded
poly = [Fr(0)] * 5
for i, a in enumerate([1, 4]):
    for j, b in enumerate([5, -57, -531, -702]):
        poly[i + j] += 9 * a * b
fac = [(3, 1, 2), (3, 2, 2), (6, 1, 1), (6, -1, 2)]
from nlib import kernel_eval
pf = lambda k: (Fr(4) / (6 * k + 1) - Fr(12) / (6 * k - 1) - Fr(12) / (6 * k - 1) ** 2 - Fr(11) / (3 * k + 2)
                + Fr(3) / (3 * k + 2) ** 2 + Fr(15) / (3 * k + 1) - Fr(3) / (3 * k + 1) ** 2)
check(all(kernel_eval(poly, fac, Fr(k)) == pf(Fr(k)) for k in range(0, 40)), "the partial fractions in the proof (exact)")
check(Fr(4, 6) - Fr(12, 6) - Fr(11, 3) + Fr(15, 3) == 0, "the 1/k coefficients cancel")
R29 = rational_series_sum(poly, fac)
check_close(R29, 25 * PI / (3 * SQ3) - 8 / 3 * L2 - 2 * PI ** 2 / 3 + 4.5 * L, "(74) R29 by direct summation", 1e-11)
check_close(psi1(1 / 3) - psi1(2 / 3), 9 * L, "psi1(1/3) - psi1(2/3) = 9L")
lichu = 12 + 25 * PI / (3 * SQ3) - 16 * PI ** 2 / 9 - 8 / 3 * L2 + z23 / 3 + 4 / 3 * psi1(4 / 3)
check_close(lichu, R29, "Li-Chu's expression for R29 equals (74)", 1e-11)
check_close(Rlist[29], R29, "the R29 used in (71) equals (74)", 1e-11)
finish("check_D_accelerated")
