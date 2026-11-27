"""Section 3: the Fourier reduction for S3..S9.

* Lemma 3.1 (closed form of F(x,y)) against its double series.
* (17) for Q(r,s); the digamma and trigamma values.
* Table 1 (partial fractions), the K-table, and the boundary corrections (19),
  both as listed combinations of Q and as the closed forms (40)-(43).
* Lemma 3.3: A(z) and C(z) are computed independently by integrating their
  derivatives (27)-(28) from 0 to xi and to -1 (tanh-sinh quadrature), giving
  M_A, M_C, N_A, compared with (24)-(26); also (31)-(35).
* Lemma 3.2 in action: S_j = (1/6) sum_p K_{j,p} W(zeta^p) + e_j, using the
  quadrature values of W and the directly computed S_j.
* The Bloch-Wigner facts used for N_A.
"""
import cmath
import math
import os
import sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nlib import (check, check_close, finish, PI, L2, L3, SQ3, LCHI as L, DLOG as D, Li, psi, psi1,
                  bloch_wigner as BW, path_integral, XI, OMEGA, W as WW, ZETA2)
from sums import S, wA, wB, wC

EG = 0.5772156649015329  # Euler's constant

print("Lemma 3.1")


def F_series(x, y, N=400):
    tot, inner = 0j, 0j
    for n in range(1, N):
        tot += x ** n / n * inner       # inner = sum_{m<n} y^m/m
        inner += y ** n / n
    return tot


ok = True
for (x, y) in [(0.3 + 0.2j, 0.5 - 0.4j), (-0.4 + 0.1j, cmath.exp(1j)), (0.5, -0.7 + 0.3j), (0.2 - 0.5j, XI)]:
    cl = cmath.log(1 - x) * cmath.log(1 - y) - Li(2, y * (1 - x) / (y - 1)) + Li(2, y / (y - 1))
    ok &= abs(F_series(x, y) - cl) < 1e-13
check(ok, "(15) F(x,y) = log(1-x)log(1-y) - Li2(y(1-x)/(y-1)) + Li2(y/(y-1)) at four test points")
check(abs(F_series(0.45 - 0.2j, 1) - 0.5 * cmath.log(1 - (0.45 - 0.2j)) ** 2) < 1e-13, "(16) F(x,1) = log^2(1-x)/2")

print("Q(r,s), digamma and trigamma values")


def Q_direct(r, s, N=200000):
    return math.fsum(1 / ((6 * j + r) * (6 * j + s)) for j in range(N)) + 1 / (36 * N)


def Q(r, s):
    return (psi(s / 6) - psi(r / 6)) / (6 * (s - r)) if r != s else psi1(r / 6) / 36


check(abs(Q(1, 5) - Q_direct(1, 5)) < 1e-10 and abs(Q(2, 2) - Q_direct(2, 2)) < 1e-10, "(17) agrees with direct summation")
check_close(psi(1 / 6), -EG - PI * SQ3 / 2 - 2 * L2 - 1.5 * L3, "psi(1/6)")
check_close(psi(1 / 3), -EG - PI / (2 * SQ3) - 1.5 * L3, "psi(1/3)")
check_close(psi(2 / 3), -EG + PI / (2 * SQ3) - 1.5 * L3, "psi(2/3)")
check_close(psi(5 / 6), -EG + PI * SQ3 / 2 - 2 * L2 - 1.5 * L3, "psi(5/6)")
check_close(psi1(1 / 6), 2 * PI ** 2 + 45 / 2 * L, "psi1(1/6)")
check_close(psi1(1 / 3), 2 * PI ** 2 / 3 + 9 / 2 * L, "psi1(1/3)")
check_close(psi1(2 / 3), 2 * PI ** 2 / 3 - 9 / 2 * L, "psi1(2/3)")
check_close(psi1(5 / 6), 2 * PI ** 2 - 45 / 2 * L, "psi1(5/6)")

print("Table 1: partial fractions of the kernels")
TABLE1 = {
    3: [(1, Fr(2, 9)), (2, Fr(-2, 9)), (4, Fr(-2, 9)), (5, Fr(2, 9))],
    5: [(1, Fr(1, 45)), (-1, Fr(1, 45)), (4, Fr(-1, 45)), (-4, Fr(-1, 45))],
    6: [(1, Fr(-1, 45)), (-1, Fr(-1, 45)), (4, Fr(1, 45)), (-4, Fr(1, 45))],
    7: [(1, Fr(-2, 9)), (-1, Fr(2, 9)), (4, Fr(2, 9)), (2, Fr(-2, 9))],
    8: [(5, Fr(1, 9)), (1, Fr(-1, 9)), (2, Fr(-1, 9)), (-2, Fr(1, 9))],
    9: [(-1, Fr(1, 9)), (-5, Fr(-1, 9)), (2, Fr(-1, 9)), (-2, Fr(1, 9))],
}
TABLE1[4] = TABLE1[3]
from sums import SUMS
from nlib import kernel_eval
for j in range(3, 10):
    numer, fac, _, _ = SUMS[j]
    ok = all(kernel_eval([Fr(c) for c in numer], fac, Fr(k, 7)) == sum(c / (6 * Fr(k, 7) + a) for a, c in TABLE1[j])
             for k in range(1, 40) if all((al * Fr(k, 7) + be) != 0 for al, be, _ in fac)
             and all(6 * Fr(k, 7) + a != 0 for a, _ in TABLE1[j]))
    check(ok and sum(c for _, c in TABLE1[j]) == 0, f"S{j}: kernel = sum c/(6k+a) as in Table 1, and sum of c = 0")

print("K table")
Z = XI
Ktab = {3: [4 / 9, 0, -8 / 9, 0, 4 / 9], 5: [2 / 45, 0, -4 / 45, 0, 2 / 45], 6: [-2 / 45, 0, 4 / 45, 0, -2 / 45],
        7: [4j * SQ3 / 9, 0, 0, 0, -4j * SQ3 / 9], 8: [2j * SQ3 / 9, 0, 0, 0, -2j * SQ3 / 9],
        9: [2j * SQ3 / 9, 0, 0, 0, -2j * SQ3 / 9]}
for j, row in Ktab.items():
    comp = [sum(float(c) * Z ** (-p * a) for a, c in TABLE1[j]) for p in range(1, 6)]
    check(all(abs(x - y) < 1e-14 for x, y in zip(comp, row)), f"K_(j,p) row for S{j}")

print("Fourier coefficients of the weights, (21)-(23)")


def fourier(w):
    return [sum(w[r - 1] * Z ** (-q * r) for r in range(1, 7)) / 6 for q in range(6)]


fA, fB, fC = fourier(wA), fourier(wB), fourier(wC)
check(all(abs(a - b) < 1e-14 for a, b in zip(fA, [2, 0, -1, 0, -1, 0])), "(21): A = 2F(x,1) - F(x,omega) - F(x,omega-bar)")
check(all(abs(a - b) < 1e-14 for a, b in zip(fB, [1, 0.5, -0.5, -1, -0.5, 0.5])), "(22): coefficients of B")
check(all(abs(a - b) < 1e-14 for a, b in zip(fC, [0, 1, 0, -2, 0, 1])), "(23): C = F(x,xi) + F(x,xi-bar) - 2F(x,-1)")

print("Lemma 3.3 via quadrature of (27)-(28)")
Ap = lambda z: (cmath.log(1 + z + z * z) - 2 * cmath.log(1 - z)) / (1 - z)
Cp = lambda z: (2 * cmath.log(1 + z) - cmath.log(1 - z + z * z)) / (1 - z)
# (27) against the series derivative at a sample point
x0 = 0.3 + 0.1j
h = 1e-5
Aser = lambda x: 2 * F_series(x, 1) - F_series(x, OMEGA) - F_series(x, OMEGA.conjugate())
Cser = lambda x: F_series(x, XI) + F_series(x, XI.conjugate()) - 2 * F_series(x, -1)
check(abs((Aser(x0 + h) - Aser(x0 - h)) / (2 * h) - Ap(x0)) < 1e-8, "(27) matches the series derivative of A")
check(abs((Cser(x0 + h) - Cser(x0 - h)) / (2 * h) - Cp(x0)) < 1e-8, "(28) matches the series derivative of C")
Axi, Am1 = path_integral(Ap, XI), path_integral(Ap, -1)
Cxi, Cm1 = path_integral(Cp, XI), path_integral(Cp, -1)
Bxi, Bm1 = (Axi + Cxi) / 2, (Am1 + Cm1) / 2
MA = Axi.real - Am1.real
MC = Cxi.real - Cm1.real
NA = Axi.imag
check(abs(Am1.imag) < 1e-12 and abs(Cm1.imag) < 1e-12, "A(-1), C(-1) are real")
check_close(MA, -5 * PI ** 2 / 24 - L2 ** 2 + 3 / 8 * L3 ** 2 + 3 / 4 * D, "(24) M_A", 1e-11)
check_close(MC, L2 ** 2 - PI ** 2 / 3, "(25) M_C", 1e-11)
check_close(NA, PI * L3 / 2 - 9 * SQ3 / 8 * L, "(26) N_A", 1e-11)
z0 = 1j / SQ3
check(abs(Axi - (Li(2, -z0) - Li(2, WW.conjugate() / 3) + 1j * PI * L3 / 3 - PI ** 2 / 9)) < 1e-11, "(31) A(xi)")
check(abs(Am1 - (2 * Li(2, 1 + z0).real - 2 * Li(2, WW / 3).real - L3 * L2 + L2 ** 2)) < 1e-11, "(32) A(-1)")
check_close(Li(2, -z0).real, D / 4, "(33)")
check_close(Li(2, WW / 3).real, 5 * PI ** 2 / 72 - L3 ** 2 / 8, "(34)")
check_close(Li(2, 1 + z0).real, PI ** 2 / 12 - D / 4 + L2 * L3 / 2 - L3 ** 2 / 4, "(35)")
v = 1 + 1j * SQ3
check_close((Li(2, v) + Li(2, 1 / v)).real, PI ** 2 / 18 - L2 ** 2 / 2, "Re{Li2(v) + Li2(1/v)}, v = 1 + i sqrt3")
# A(z) = G_A(1-z) - G_A(1) and C(z) = G_C(1-z) - G_C(1), principal branches
GA = lambda u: Li(2, u / WW) + Li(2, u / WW.conjugate()) - L3 * cmath.log(u) + cmath.log(u) ** 2
GC = lambda u: -Li(2, u / XI) - Li(2, u / XI.conjugate()) + 2 * Li(2, u / 2) - 2 * L2 * cmath.log(u)
check(abs(GA(1 - XI) - GA(1) - Axi) < 1e-11 and abs(GA(2) - GA(1) - Am1) < 1e-11, "(29) at z = xi and z = -1")
check(abs(GC(1 - XI) - GC(1) - Cxi) < 1e-11 and abs(GC(2) - GC(1) - Cm1) < 1e-11, "(30) at z = xi and z = -1")

print("Bloch-Wigner facts")
Dxi = BW(XI)
check_close(Dxi, 3 * SQ3 * L / 4, "D(xi) = Cl2(pi/3) = 3 sqrt3 L / 4")
check_close(BW(OMEGA), 2 * Dxi / 3, "D(omega) = 2 D(xi)/3")
check_close(BW(z0), 5 * Dxi / 6, "D(i/sqrt3) = 5 D(xi)/6")
b = WW / 3
check_close(BW(b), -2 * Dxi / 3, "D(W/3) = -2 D(xi)/3")


def five(x, y):
    return BW(x) - BW(y) + BW(y / x) - BW((1 - 1 / x) / (1 - 1 / y)) + BW((1 - x) / (1 - y))


check(abs(five(-OMEGA, OMEGA)) < 1e-13 and abs(five(XI, OMEGA)) < 1e-13, "five-term relation (36) at (-omega, omega) and (xi, omega)")
args = [-OMEGA, OMEGA, OMEGA / -OMEGA, (1 + 1 / OMEGA) / (1 - 1 / OMEGA), (1 + OMEGA) / (1 - OMEGA)]
check(all(abs(a - e) < 1e-14 for a, e in zip(args, [XI.conjugate(), OMEGA, -1, -z0, z0])),
      "the five arguments at (x,y) = (-omega, omega) are conj(xi), omega, -1, -z0, z0")
args = [XI, OMEGA, OMEGA / XI, (1 - 1 / XI) / (1 - 1 / OMEGA), (1 - XI) / (1 - OMEGA)]
check(all(abs(a - e) < 1e-14 for a, e in zip(args, [XI, OMEGA, XI, b.conjugate(), b])),
      "the five arguments at (x,y) = (xi, omega) are xi, omega, xi, conj(b), b  (b = W/3)")
check(abs(cmath.phase(1 - b) - PI / 6) < 1e-14 and abs(cmath.phase(1 - z0) + PI / 6) < 1e-14,
      "arg(1-b) = pi/6, arg(1-z0) = -pi/6")
check_close(Li(2, b).imag - Li(2, z0).imag, BW(b) - BW(z0) + PI * L3 / 6, "Im Li2(b) - Im Li2(z0) = D(b) - D(z0) + pi l3/6")

print("boundary corrections (19) and Lemma 3.2")
WSET = {3: wA, 4: wB, 5: wB, 6: wC, 7: wA, 8: wA, 9: wA}


def E_corr(w, row):
    tot = 0.0
    for a, c in row:
        c = float(c)
        if a > 0:
            tot -= c * sum(w[s - 1] * Q(a, s) for s in (1, 2, 4, 5) if s < a)
        else:
            tot += c * sum(w[s - 1] * Q(6 + a, s) for s in (1, 2, 4, 5) if s >= 6 + a)
    return tot


listedQ = {
    3: 2 / 3 * (Q(1, 2) + Q(1, 4) + Q(2, 4) - Q(1, 5) - Q(2, 5) - Q(4, 5)),
    4: 2 / 3 * (Q(1, 2) + Q(1, 4) - Q(1, 5)),
    5: 1 / 15 * (Q(1, 4) - Q(2, 5) + Q(5, 5)),
    6: 1 / 15 * (-Q(1, 4) - Q(2, 2) + Q(2, 5) - Q(5, 5)),
    7: 2 / 3 * (Q(1, 2) - Q(1, 4) - Q(2, 4) + Q(5, 5)),
    8: 1 / 3 * (Q(1, 2) - Q(1, 5) - Q(2, 5) + Q(4, 4)),
    9: 1 / 3 * (-Q(1, 1) - Q(1, 4) - Q(1, 5) + Q(4, 4) + Q(4, 5) + Q(5, 5)),
}
closed = {
    3: 16 * L2 / 27 - PI / (36 * SQ3),
    4: 8 * L2 / 27 + 11 * PI / (108 * SQ3),
    5: PI ** 2 / 270 - L / 24 + 2 * L2 / 135,
    6: -2 * PI ** 2 / 405 + L / 30 - 2 * L2 / 135,
    7: -PI / (54 * SQ3) + PI ** 2 / 27 - 5 * L / 12 + 4 * L2 / 27,
    8: -5 * PI / (216 * SQ3) + PI ** 2 / 162 - L / 24 + 4 * L2 / 27,
    9: -5 * PI / (216 * SQ3) + PI ** 2 / 162 - 11 * L / 24 - 4 * L2 / 27,
}
Wval = {3: (Axi, Am1), 4: (Bxi, Bm1), 5: (Bxi, Bm1), 6: (Cxi, Cm1), 7: (Axi, Am1), 8: (Axi, Am1), 9: (Axi, Am1)}
for j in range(3, 10):
    e = E_corr(WSET[j], TABLE1[j])
    check_close(e, listedQ[j], f"e{j}: formula (19) equals the listed combination of Q-values")
    check_close(e, closed[j], f"e{j}: closed form (40)-(43)")
    K = [sum(float(c) * Z ** (-p * a) for a, c in TABLE1[j]) for p in range(1, 6)]
    Wxi, Wm1 = Wval[j]
    four = (K[0] * Wxi + K[2] * Wm1 + K[4] * Wxi.conjugate()) / 6
    check(abs(four.imag) < 1e-13, f"S{j}: the Fourier term in (18) is real")
    check_close(four.real + e, S(j), f"S{j}: (18) = Fourier term + e{j} reproduces the direct sum", 1e-11)

MB = (MA + MC) / 2
rel = {3: 4 / 27 * MA, 4: 4 / 27 * MB, 5: 2 / 135 * MB, 6: -2 / 135 * MC,
       7: -4 / (9 * SQ3) * NA, 8: -2 / (9 * SQ3) * NA, 9: -2 / (9 * SQ3) * NA}
for j in range(3, 10):
    check_close(rel[j] + closed[j], S(j), f"(37)-(39) for S{j}", 1e-11)
finish("check_B_dilog_section")
