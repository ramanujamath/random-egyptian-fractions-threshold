"""Check A: the distribution of the reciprocal mass (Section 2).

* the integral formula for log E e^{itZ}: real part -pi|t|/2, imaginary part t(1 - gamma - log|t|);
* int_0^inf (cos(tu) - 1_{u<=1})/u du = -gamma - log t;
* stability: m independent copies of Z sum to mZ + m log m (characteristic functions);
* the density of Z is nonnegative and integrates to 1; the right tail is ~ 1/x;
* mean and variance of S_{N,p}; the binomial lower-tail bound P(Y <= mu/2) <= e^{-mu/8};
* the critical-window algebra 1/p - log(Np) = s + o(1) for p = 1/(L - log L + s);
* Monte Carlo: S/p - log(Np) against the law of Z for N = 10^6.
"""

import cmath
import math
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from eflib import *

random.seed(2026)

print("A1. The characteristic exponent")


def exponent_integral(t, umax=400.0, n=400000):
    """int_0^inf (e^{itu} - 1 - itu 1_{u<=1})/u^2 du, split at u = 1; tail beyond umax added analytically."""
    tot = complex(0, 0)
    # (0, 1]: midpoint rule on u = s^2 to tame the 1/u^2 * u^2 behaviour near 0 (integrand is O(1) there)
    m = 20000
    for i in range(m):
        u = (i + 0.5) / m
        tot += (cmath.exp(complex(0, t * u)) - 1 - complex(0, t * u)) / (u * u) / m
    # (1, umax]
    h = (umax - 1) / n
    for i in range(n):
        u = 1 + (i + 0.5) * h
        tot += (cmath.exp(complex(0, t * u)) - 1) / (u * u) * h
    # tail beyond umax: int (e^{itu} - 1)/u^2 ~ -1/umax + O(1/(t umax^2))
    tot += complex(-1 / umax, 0)
    return tot


for t in [0.5, 1.0, 2.0, 3.7]:
    val = exponent_integral(t)
    want = complex(-math.pi * t / 2, t * (1 - EULER_GAMMA - math.log(t)))
    check(abs(val - want) < 2e-3, f"t={t}: integral = {val.real:.5f} + {val.imag:.5f}i, formula {want.real:.5f} + {want.imag:.5f}i")


def cos_integral(t, n=200000, umax=2000.0):
    tot = 0.0
    m = 20000
    for i in range(m):
        u = (i + 0.5) / m
        tot += (math.cos(t * u) - 1) / u / m
    h = (umax - 1) / n
    for i in range(n):
        u = 1 + (i + 0.5) * h
        tot += math.cos(t * u) / u * h
    # tail: int_umax^inf cos(tu)/u du ~ -sin(t umax)/(t umax)
    tot += -math.sin(t * umax) / (t * umax)
    return tot


for t in [0.7, 1.0, 2.5]:
    check(abs(cos_integral(t) - (-EULER_GAMMA - math.log(t))) < 1e-3,
          f"int_0^inf (cos(tu) - 1_(u<=1))/u du = -gamma - log t at t = {t}")

print("A2. Stability and the density")
ok = True
for m in [2, 3, 7]:
    for t in [-2.0, -0.3, 0.4, 1.5, 5.0]:
        lhs = char_Z(t) ** m
        rhs = char_Z(m * t) * cmath.exp(complex(0, t * m * math.log(m)))
        ok &= abs(lhs - rhs) < 1e-12
check(ok, "E e^{it(Z_1+...+Z_m)} = E e^{it(mZ + m log m)} for m = 2, 3, 7")
xs = [-6 + 0.25 * i for i in range(160)]
dens = [density_Z(x, n=8000) for x in xs]
check(min(dens) > -1e-5, f"density of Z is nonnegative on [-6, 34] (min {min(dens):.2e})")
mass = cdf_Z(200, n=60000) - cdf_Z(-12, n=60000)
check(abs(mass - (1 - 1 / 200)) < 0.002, f"P(-12 < Z <= 200) = {mass:.4f}; right tail P(Z > x) ~ 1/x")
check(abs(cdf_Z(-12)) < 1e-3, f"left tail of Z is negligible: P(Z <= -12) = {cdf_Z(-12):.1e} (numerical inversion)")

print("A3. Moments of S_{N,p} and the binomial tail bound")
for N in [100, 1000]:
    p = Fraction(1, 7)
    H = sum(Fraction(1, n) for n in range(2, N + 1))
    H2 = sum(Fraction(1, n * n) for n in range(2, N + 1))
    # exact mean/variance of a sum of independent X_n/n
    check(p * H == sum(p / n for n in range(2, N + 1)) and p * (1 - p) * H2 == sum(p * (1 - p) / (n * n) for n in range(2, N + 1)),
          f"N={N}: E S = p(H_N - 1), Var S = p(1-p) sum 1/n^2")
ok = True
for n in [5, 20, 100, 400]:
    for q in [0.05, 0.2, 0.5, 0.9]:
        mu = n * q
        cdf = sum(math.comb(n, k) * q ** k * (1 - q) ** (n - k) for k in range(0, int(mu / 2) + 1))
        ok &= cdf <= math.exp(-mu / 8) + 1e-15
check(ok, "P(Bin(n,q) <= mu/2) <= e^{-mu/8} (exact binomial sums)")
check(0.5 - math.exp(-1) > 1 / 8, "1/2 - 1/e > 1/8 (the constant in the Chernoff bound)")

print("A4. The critical window")
for s in [-2.0, 0.0, 1.5]:
    errs = []
    for L in [1e2, 1e4, 1e8]:
        p = 1 / (L - math.log(L) + s)
        # log(N p) = L + log p
        errs.append(abs(1 / p - (L + math.log(p)) - s))
    check(errs[-1] < 1e-6 and errs[0] > errs[-1], f"s={s}: |1/p - log(Np) - s| = {errs[0]:.2e}, {errs[1]:.2e}, {errs[2]:.2e} (L = 1e2, 1e4, 1e8)")
L = 1e6
p = 1 / L
check(abs(1 / p - (L + math.log(p)) - math.log(L)) < 1e-6, "at p = 1/L: 1/p - log(Np) = log L -> infinity")

print("A5. Exact characteristic function of S/p - log(Np) at finite N")


def char_ZN(t, N, p):
    """E exp(it(S/p - log(Np))) = prod_n (1 + p(e^{it/(pn)} - 1)) e^{-it log(Np)} (exact product)."""
    logv = complex(0, 0)
    for n in range(2, N + 1):
        logv += cmath.log(1 + p * (cmath.exp(complex(0, t / (p * n))) - 1))
    return cmath.exp(logv - complex(0, t * math.log(N * p)))


for c in [1.0, 2.0]:
    errs = []
    for N in [10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6]:
        p = c / math.log(N)
        errs.append(max(abs(char_ZN(t, N, p) - char_Z(t)) for t in [0.3, 1.0, 2.0]))
    ratios = [e / (c / math.log(N)) for e, N in zip(errs, [10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6])]
    check(all(errs[i + 1] < errs[i] for i in range(3)) and max(ratios) < 2,
          f"p={c}/log N: max_t |E e^(itZ_N) - E e^(itZ)| = " + ", ".join(f"{e:.3f}" for e in errs) + " for N = 1e3..1e6 (decreasing, error O(p))")

print("A6. Monte Carlo illustration at N = 10^6, p = 1/log N")
N = 10 ** 6
L = math.log(N)
p = 1 / L
samples = []
logq = math.log(1 - p)
for _ in range(300):
    S = 0.0
    n = 1
    while True:
        n += 1 + int(math.log(1 - random.random()) / logq)
        if n > N:
            break
        S += 1 / n
    samples.append(S / p - math.log(N * p))
ks = max(abs(sum(1 for v in samples if v <= x) / len(samples) - cdf_Z(x)) for x in [-1, 0, 1, 2, 4, 8])
check(ks < 0.15, f"max |empirical CDF - P(Z <= x)| over 6 points = {ks:.3f} (300 samples; finite-N bias is O(p))")
frac = sum(1 for v in samples if v >= 1 / p - math.log(N * p)) / len(samples)
pred = 1 - cdf_Z(math.log(L))
check(abs(frac - pred) < 0.1, f"at p = 1/log N: empirical P(S >= 1) = {frac:.3f} vs P(Z >= log log N) = {pred:.3f}; "
      f"this tends to 0 only like 1/log log N")

finish("check_A_stable")
