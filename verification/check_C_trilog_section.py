"""Section 4: the weight-three sums S1 and S2.

* Lemma 4.1: the partial-fraction identities (exact) and the series it uses.
* The depth-two values Li_{2,1}(omega, omega^t), t = 0, 1, 2, computed directly
  from their double series (residue classes mod 3 + asymptotic tails), and the
  cubic identity (45), together with (46), (47), (53), (54) and the value of
  Im Li_{2,1}(omega, omega).
* G(z) = Li_{1,2}(z,z): the formula (50) against the series for real z, (49),
  the branch correction (51) and (52), checked against the stuffle relation (48)
  and the direct Li_{2,1} value; all the special values quoted before (52).
* The final assembly (55) of S1 from (45).
"""
import cmath
import math
import os
import sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nlib import (check, check_close, finish, PI, L2, L3, SQ3, ZETA2, ZETA3, LCHI as L, PIM as P, Li,
                  OMEGA, XI, W, harmonic_series_sum, rational_series_sum)
from sums import S

print("Lemma 4.1")
ok = all(Fr(2 * k + 1, (3 * k + 1) ** 2 * (3 * k + 2) ** 2) == Fr(1, 3) * (Fr(1, (3 * k + 1) ** 2) - Fr(1, (3 * k + 2) ** 2))
         and (k == 0 or Fr(k, (3 * k - 1) ** 2 * (3 * k + 1) ** 2) == Fr(1, 12) * (Fr(1, (3 * k - 1) ** 2) - Fr(1, (3 * k + 1) ** 2)))
         for k in range(0, 50))
check(ok, "the two partial-fraction identities")
ok = all(Fr(1, x * (x + 1) ** 2) == Fr(1, x) - Fr(1, x + 1) - Fr(1, (x + 1) ** 2) for x in range(1, 50))
check(ok, "1/[x(x+1)^2] = 1/x - 1/(x+1) - 1/(x+1)^2")
s_a = rational_series_sum([1], [(3, 1, 1), (3, 2, 2)])
s_b = rational_series_sum([1], [(3, 2, 3)])
check_close(s_a + s_b, S(1) + 4 * S(2), "S1 + 4S2 = sum [1/((3k+1)(3k+2)^2) + 1/(3k+2)^3]")
check_close(s_a, PI / (3 * SQ3) - 2 * PI ** 2 / 27 + L / 2, "sum 1/((3k+1)(3k+2)^2) = pi/(3 sqrt3) - 2pi^2/27 + L/2")
L3chi = rational_series_sum([1], [(3, 1, 3)]) - rational_series_sum([1], [(3, 2, 3)])
check_close(L3chi, 4 * PI ** 3 / (81 * SQ3), "L(3,chi_-3) = 4 pi^3 / (81 sqrt3)")

print("depth-two values at cube roots of unity, by direct summation")


def li21(a_t, b_t):
    """Li_{2,1}(omega^a_t, omega^b_t) = sum_{n>m>=1} omega^{a n} omega^{b m} / (n^2 m)."""
    bw = [OMEGA ** (b_t * m) for m in (1, 2, 3)]
    tot = 0j
    for r in (1, 2, 3):
        coef = OMEGA ** (a_t * r)
        part = 0j
        for comp, wts in ((1, [x.real for x in bw]), (1j, [x.imag for x in bw])):
            if any(abs(x) > 1e-15 for x in wts):
                part += comp * harmonic_series_sum([1], [(3, r, 2)], wts, 3)
        # the extra inner terms m = 3k+t, t < r
        for t in range(1, r):
            part += bw[t - 1] * rational_series_sum([1], [(3, r, 2), (3, t, 1)])
        tot += coef * part
    return tot


v1, vw, vw2 = li21(1, 0), li21(1, 1), li21(1, 2)
lhs45 = (2 * v1 - vw - vw2).imag
check_close(lhs45, -3 * P - PI * L3 ** 2 / 4 - 13 * PI ** 3 / 108, "(45) Im[2Li21(w,1) - Li21(w,w) - Li21(w,w^2)]", 1e-11)


def U(z):
    return ZETA3 + 0.5 * cmath.log(z) * cmath.log(1 - z) ** 2 + cmath.log(1 - z) * Li(2, 1 - z) - Li(3, 1 - z)


check(abs(v1 - U(OMEGA)) < 1e-11, "(46) Li21(omega,1) = U(omega)")
check_close(U(OMEGA).imag, -P - PI * L3 ** 2 / 12 - PI ** 3 / 36 - SQ3 / 4 * L * L3, "(53) Im U(omega)")
rhs47 = 2 * Li(3, OMEGA) - U(OMEGA) + (ZETA2 - Li(2, OMEGA)) * cmath.log(1 - OMEGA)
check(abs(vw2 - rhs47) < 1e-11, "(47) Li21(z, 1/z) at z = omega")
check_close(vw2.imag, P + PI * L3 ** 2 / 12 + 13 * PI ** 3 / 324, "(54) Im Li21(omega, omega^2)", 1e-11)
check_close(vw.imag, -SQ3 / 2 * L * L3 + 2 * PI ** 3 / 81, "Im Li21(omega, omega)", 1e-11)

# (46), (47) and the generating functions for real z
for z in (0.3, 0.6, 0.85):
    N = 4000
    Hs, H2s, ser1, ser2, li21z1, li21zinv = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    hm = 0.0
    for n in range(1, N):
        li21z1 += z ** n / n ** 2 * hm          # hm = H_{n-1}
        hm += 1 / n
        Hs += 1 / n
        H2s += 1 / n ** 2
        ser1 += z ** n * Hs / n ** 2
        ser2 += z ** n * H2s / n
    check(abs(li21z1 - U(z)) < 1e-12, f"(46) Li21(z,1) = U(z) at z = {z}")
    check(abs(ser1 - (U(z) + Li(3, z))) < 1e-12 and abs(ser2 - (Li(3, z) - Li(2, z) * math.log(1 - z) - 2 * U(z))) < 1e-12,
          f"generating functions of H_r/r^2 and H_r^(2)/r at z = {z}")
    # (47) directly: sum_{n>m} z^{n-m}/(n^2 m)
    d = 0.0
    for r in range(1, 400):
        d += z ** r * sum(1 / ((m + r) ** 2 * m) for m in range(1, 6000))
    d_tail_ok = True
    rhs = 2 * Li(3, z) - U(z) + (ZETA2 - Li(2, z)) * math.log(1 - z)
    check(abs(d - rhs) < 1e-6, f"(47) at z = {z} (direct double sum, truncated)")

print("G(z) = Li_{1,2}(z,z) and the branch correction (51)")


def V(z):
    return (Li(3, 1 - z * z) + Li(3, 1 - z) - Li(3, 1 / (1 + z)) - Li(3, z) + Li(3, z / (1 + z)) - ZETA3
            - cmath.log(1 - z * z) * (ZETA2 + Li(2, 1 - z)) + cmath.log(1 + z) * Li(2, z)
            + 0.5 * cmath.log(z) * cmath.log(1 - z * z) ** 2)


def G_series(z, N=3000):
    tot, inner = 0.0, 0.0
    for n in range(1, N):
        tot += z ** n / n * inner
        inner += z ** n / n ** 2
    return tot


for z in (0.2, 0.5, 0.8):
    check(abs(V(z) - G_series(z)) < 1e-12, f"(50) V(z) = G(z) at z = {z}")
    h = 1e-5
    Gp = (G_series(z + h) - G_series(z - h)) / (2 * h)
    rhs = Li(2, z * z).real / (1 - z) + (math.log(1 - z) ** 2 - Li(2, z * z).real) / (2 * z)
    check(abs(Gp - rhs) < 1e-7, f"(49) G'(z) at z = {z}")
u = 3.0
jump = Li(3, complex(u, 1e-13)) - Li(3, complex(u, -1e-13))
check(abs(jump - 1j * PI * math.log(u) ** 2) < 1e-9, "Li3(u+i0) - Li3(u-i0) = pi i log^2 u at u = 3")
Gom = V(OMEGA) - 1j * PI * cmath.log(1 - OMEGA ** 2) ** 2
stuffle = -cmath.log(W) * Li(2, OMEGA) - vw - Li(3, OMEGA ** 2)
check(abs(Gom - stuffle) < 1e-11, "(51) agrees with the stuffle relation (48) and the direct Li21(omega,omega)")
check_close(V(OMEGA).imag, SQ3 / 4 * L * L3 + PI * L3 ** 2 / 4 - PI ** 3 / 27, "Im V_pr(omega)")
check_close((-1j * PI * cmath.log(1 - OMEGA ** 2) ** 2).imag, -PI * L3 ** 2 / 4 + PI ** 3 / 36, "imaginary part of the correction term")
check_close(Gom.imag, SQ3 / 4 * L * L3 - PI ** 3 / 108, "(52) Im Li12(omega, omega)")
# continuation path claim: along z = r e^{it}, only 1 - z^2 crosses (1, inf)
r = 0.999
crossings = []
for name, f in (("1-z^2", lambda z: 1 - z * z), ("1-z", lambda z: 1 - z), ("1/(1+z)", lambda z: 1 / (1 + z)),
                ("z", lambda z: z), ("z/(1+z)", lambda z: z / (1 + z))):
    prev = f(r)
    cnt = 0
    for i in range(1, 20001):
        cur = f(r * cmath.exp(1j * (2 * PI / 3) * i / 20000))
        if prev.imag * cur.imag < 0 and (prev.real + cur.real) / 2 > 1:
            cnt += 1
        prev = cur
    crossings.append((name, cnt))
check(dict(crossings) == {"1-z^2": 1, "1-z": 0, "1/(1+z)": 0, "z": 0, "z/(1+z)": 0},
      f"on the path z = r e^(it), 0 <= t <= 2pi/3, only 1-z^2 crosses (1,inf): {crossings}")

print("special values quoted before (52)")
check(abs(cmath.log(W.conjugate()) - (L3 / 2 + 1j * PI / 6)) < 1e-15, "log conj(W) = l3/2 + i pi/6")
check_close(Li(2, OMEGA).real, -PI ** 2 / 18, "Re Li2(omega)")
check_close(Li(2, OMEGA).imag, SQ3 * L / 2, "Im Li2(omega)")
check(abs(Li(2, OMEGA) + Li(2, W) - (ZETA2 - cmath.log(OMEGA) * cmath.log(W))) < 1e-14, "reflection at omega")
check_close(Li(3, XI).imag, 5 * PI ** 3 / 162, "Im Li3(xi)")
check_close(Li(3, OMEGA).imag, 2 * PI ** 3 / 81, "Im Li3(omega)")

print("assembly of S1, (55)")
check_close(PI / (3 * SQ3) - 2 * PI ** 2 / 27 + L / 2 + 2 / (3 * SQ3) * lhs45, S(1),
            "S1 = pi/(3 sqrt3) - 2pi^2/27 + L/2 + (2/(3 sqrt3)) Im[...]", 1e-11)
finish("check_C_trilog_section")
