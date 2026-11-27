"""Shared numerical library (Python standard library only).

Everything is double precision; target accuracy of the checks is ~1e-12.

* check / finish            : uniform reporting.
* Bernoulli numbers and polynomials (exact Fractions).
* digamma psi, trigamma psi1 (real x > 0), Riemann zeta at integers >= 2.
* Li2, Li3 for complex z on the principal branch (series, inversion, or the
  log-expansion around z = 1).
* rational_series_sum / harmonic_series_sum: sums
        sum_{k>=0} R(k) h_k(w)       (and sum_{k>=0} R(k)),
  where R is a rational function decaying at least like k^-2 and
        h_k(w) = sum_{m <= d k} w(m)/m
  for a d-periodic weight w.  The first N terms are summed directly; the tail is
  computed from the exact asymptotic expansion of the summand in powers of 1/k and
  log k (Bernoulli-polynomial expansion of the digamma function) and summed by the
  Euler-Maclaurin formula.  This gives ~15 correct digits for these slowly
  convergent sums, independently of any of the closed forms being tested.
"""

import cmath
import math
import sys
from fractions import Fraction as Fr

_results = {"pass": 0, "fail": 0}


def check(cond, msg):
    if cond:
        _results["pass"] += 1
        print("  [ok]  " + msg)
    else:
        _results["fail"] += 1
        print("  [FAIL] " + msg)


def close(a, b, tol=1e-12):
    return abs(a - b) <= tol * max(1.0, abs(b))


def check_close(a, b, msg, tol=1e-12):
    check(close(a, b, tol), f"{msg}   (computed {a:.15g}, claimed {b:.15g}, diff {abs(a - b):.1e})")


def finish(name):
    p, f = _results["pass"], _results["fail"]
    print(f"{name}: {p} passed, {f} failed")
    sys.exit(0 if f == 0 else 1)


# ----------------------------------------------------------------------------
# Bernoulli numbers / polynomials  (B_1 = -1/2)
# ----------------------------------------------------------------------------

def _bern(nmax):
    B = [Fr(0)] * (nmax + 1)
    B[0] = Fr(1)
    for m in range(1, nmax + 1):
        B[m] = -sum(math.comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    return B


BERN = _bern(80)


def bern_poly(n, x):
    return sum(math.comb(n, k) * BERN[k] * x ** (n - k) for k in range(n + 1))


# ----------------------------------------------------------------------------
# constants and special functions
# ----------------------------------------------------------------------------

PI = math.pi
L2 = math.log(2)
L3 = math.log(3)
SQ3 = math.sqrt(3)


def psi(x):
    """digamma for real x > 0."""
    s = 0.0
    while x < 20:
        s -= 1 / x
        x += 1
    r = math.log(x) - 1 / (2 * x)
    for k in range(1, 12):
        r -= float(BERN[2 * k]) / (2 * k * x ** (2 * k))
    return r + s


def psi1(x):
    """trigamma for real x > 0."""
    s = 0.0
    while x < 20:
        s += 1 / (x * x)
        x += 1
    r = 1 / x + 1 / (2 * x * x)
    for k in range(1, 12):
        r += float(BERN[2 * k]) / x ** (2 * k + 1)
    return r + s


def zeta_int(s, N=50):
    """Riemann zeta(s) for integer s >= 2 (Euler-Maclaurin)."""
    tot = math.fsum(n ** -s for n in range(1, N))
    tot += N ** (1 - s) / (s - 1) + 0.5 * N ** -s
    fac = s  # rising factorial s(s+1)...(s+2k-2)
    for k in range(1, 12):
        tot += float(BERN[2 * k]) / math.factorial(2 * k) * fac * N ** (-s - 2 * k + 1)
        fac *= (s + 2 * k - 1) * (s + 2 * k)
    return tot


ZETA2 = PI ** 2 / 6
ZETA3 = zeta_int(3)


def _li_series(s, z, terms=200):
    tot, p = 0j, 1 + 0j
    for n in range(1, terms):
        p *= z
        tot += p / n ** s
        if abs(p) < 1e-18:
            break
    return tot


def _li_logexp(s, z):
    """Li_s(z) = sum_{k != s-1} zeta(s-k) mu^k/k! + mu^{s-1}/(s-1)! (H_{s-1} - log(-mu)),
    mu = log z, valid for |mu| < 2 pi; s = 2 or 3."""
    mu = cmath.log(z)
    tot = (mu ** (s - 1) / math.factorial(s - 1)) * (sum(1 / j for j in range(1, s)) - cmath.log(-mu))
    for k in range(0, 60):
        if k == s - 1:
            continue
        m = s - k
        if m >= 2:
            zv = {2: ZETA2, 3: ZETA3}[m]
        elif m == 1:
            continue
        else:  # zeta(m) for m <= 0: zeta(-n) = -B_{n+1}/(n+1), zeta(0) = -1/2
            n = -m
            zv = -0.5 if n == 0 else -float(BERN[n + 1]) / (n + 1)
        tot += zv * mu ** k / math.factorial(k)
    return tot


def Li(s, z):
    """principal-branch polylogarithm Li_s(z), s in {2, 3}, complex z."""
    z = complex(z)
    if z == 0:
        return 0j
    if z == 1:
        return complex({2: ZETA2, 3: ZETA3}[s])
    if abs(z) <= 0.5:
        return _li_series(s, z)
    if abs(z) >= 2.0:
        # inversion; for z on (1, inf) use the upper side
        w = -z if z.imag != 0 or z.real < 0 else complex(-z.real, -0.0)
        lg = cmath.log(w)
        if s == 2:
            return -_li_any(2, 1 / z) - ZETA2 - 0.5 * lg ** 2
        return _li_any(3, 1 / z) - ZETA2 * lg - lg ** 3 / 6
    return _li_logexp(s, z)


def _li_any(s, z):
    if abs(z) <= 0.5:
        return _li_series(s, z)
    return _li_logexp(s, z)


def bloch_wigner(z):
    z = complex(z)
    return Li(2, z).imag + math.log(abs(z)) * cmath.phase(1 - z)


def cl2(theta, N=200000):
    return bloch_wigner(cmath.exp(1j * theta))


# L(2, chi_{-3}) independently from trigamma at 1/3 and 2/3
LCHI = (psi1(1 / 3) - psi1(2 / 3)) / 9
DLOG = Li(2, -1 / 3).real                 # D = Li2(-1/3)
OMEGA = cmath.exp(2j * PI / 3)
XI = cmath.exp(1j * PI / 3)
W = 1 - OMEGA
PIM = Li(3, W).imag                        # P = Im Li3(W)


# ----------------------------------------------------------------------------
# asymptotic machinery for  sum_k R(k) h_k(w)
# ----------------------------------------------------------------------------

def series_mul(a, b, J):
    c = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= J:
                c[i + j] = c.get(i + j, 0) + x * y
    return c


def kernel_expansion(numer, factors, J):
    """Expansion of R(k) = numer(k) / prod (alpha k + beta)^e in powers k^{-j}, j <= J.
    numer: list of coefficients (index = degree); factors: list of (alpha, beta, e)."""
    ser = {-i: Fr(c) for i, c in enumerate(numer) if c}
    for (al, be, e) in factors:
        al, be = Fr(al), Fr(be)
        one = {1 + n: (al ** -1) * (-be / al) ** n for n in range(J + 2)}
        for _ in range(e):
            ser = series_mul(ser, one, J)
    return {j: v for j, v in ser.items() if v != 0}


def kernel_eval(numer, factors, k):
    num = sum(c * k ** i for i, c in enumerate(numer))
    den = 1
    for (al, be, e) in factors:
        den *= (al * k + be) ** e
    return num / den


def harmonic_expansion(w, d, J):
    """h_k(w) = sum_{m<=dk} w(m)/m = sum_r (w_r/d)(psi(k + r/d) - psi(r/d)).
    Returns (lam, C0, eta) with h_k ~ lam log k + C0 + sum_{n>=1} eta[n] k^-n."""
    lam = sum(w) / d
    C0 = -sum(w[r - 1] / d * psi(r / d) for r in range(1, d + 1))
    eta = {}
    for n in range(1, J + 1):
        eta[n] = sum(w[r - 1] / d * float(-(-1) ** n * bern_poly(n, Fr(r, d)) / n) for r in range(1, d + 1))
    return lam, C0, eta


def _tail_term(j, A, B, N, I=8):
    """sum_{k>N} k^-j (A log k + B) by Euler-Maclaurin, j >= 2."""
    lN = math.log(N)
    integral = N ** (1 - j) * (A * (lN / (j - 1) + 1 / (j - 1) ** 2) + B / (j - 1))
    g0 = N ** -j * (A * lN + B)
    tot = integral - g0 / 2
    a, b, s = A, B, j   # current derivative: x^-s (a log x + b)
    for r in range(1, 2 * I):
        a, b, s = -s * a, -s * b + a, s + 1
        if r % 2 == 1:
            i = (r + 1) // 2
            tot -= float(BERN[2 * i]) / math.factorial(2 * i) * N ** -s * (a * lN + b)
    return tot


def harmonic_series_sum(numer, factors, w, d, N=3000, J=14):
    """sum_{k>=0} R(k) h_k(w), with h_k as above (h_0 = 0)."""
    # direct part, k = 1..N (k = 0 contributes 0)
    terms = []
    h = 0.0
    for k in range(1, N + 1):
        h += math.fsum(w[(m - 1) % d] / m for m in range(d * (k - 1) + 1, d * k + 1))
        terms.append(float(kernel_eval([Fr(c) for c in numer], factors, Fr(k))) * h)
    direct = math.fsum(terms)
    # tail
    rho = kernel_expansion(numer, factors, J)
    lam, C0, eta = harmonic_expansion(w, d, J)
    assert min(rho) >= 2, "kernel must decay at least like k^-2"
    tail = 0.0
    for j in range(2, J + 1):
        rj = rho.get(j, 0)
        A = lam * float(rj)
        B = C0 * float(rj) + math.fsum(float(rho.get(j - n, 0)) * eta[n] for n in range(1, j))
        if A or B:
            tail += _tail_term(j, A, B, N)
    return direct + tail


def rational_series_sum(numer, factors, k0=0, N=3000, J=14):
    """sum_{k>=k0} R(k)."""
    direct = math.fsum(float(kernel_eval([Fr(c) for c in numer], factors, Fr(k))) for k in range(k0, N + 1))
    rho = kernel_expansion(numer, factors, J)
    assert min(rho) >= 2
    tail = math.fsum(_tail_term(j, 0.0, float(v), N) for j, v in rho.items() if j >= 2)
    return direct + tail


# ----------------------------------------------------------------------------
# tanh-sinh quadrature on [0, 1] (handles integrable endpoint singularities)
# ----------------------------------------------------------------------------

def tanh_sinh(f, h=1 / 64, M=6.0):
    """integral_0^1 f(t) dt for f analytic on (0,1) with mild endpoint singularities."""
    tot = 0j
    k = -int(M / h)
    while k * h <= M:
        u = k * h
        s = math.sinh(u)
        c = math.cosh(u)
        x = 0.5 * (1 + math.tanh(0.5 * PI * s))          # node in (0,1)
        wgt = 0.25 * PI * c / math.cosh(0.5 * PI * s) ** 2
        if 0 < x < 1 and wgt > 1e-300:
            tot += wgt * f(x)
        k += 1
    return tot * h


def path_integral(fprime, z1):
    """integral of fprime along the segment from 0 to z1."""
    return tanh_sinh(lambda t: fprime(t * z1) * z1)
