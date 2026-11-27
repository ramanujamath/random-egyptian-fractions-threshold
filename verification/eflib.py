"""Shared helpers (Python standard library only)."""

import cmath
import math
import random
import sys
from fractions import Fraction

EULER_GAMMA = 0.57721566490153286060651209008240243

_results = {"pass": 0, "fail": 0}


def check(cond, msg):
    if cond:
        _results["pass"] += 1
        print("  [ok]  " + msg)
    else:
        _results["fail"] += 1
        print("  [FAIL] " + msg)


def finish(name):
    p, f = _results["pass"], _results["fail"]
    print(f"{name}: {p} passed, {f} failed")
    sys.exit(0 if f == 0 else 1)


def sieve(N):
    s = bytearray([1]) * (N + 1)
    s[0] = s[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i:: i] = bytearray(len(range(i * i, N + 1, i)))
    return [i for i in range(N + 1) if s[i]]


def factor(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def lcm_upto(u):
    D = 1
    for k in range(2, u + 1):
        D = D * k // math.gcd(D, k)
    return D


def largest_prime_power(n):
    if n == 1:
        return 1
    return max(p ** e for p, e in factor(n).items())


def char_Z(t):
    """characteristic function of Z: exp(-pi|t|/2 + i t (1 - gamma - log|t|))."""
    if t == 0:
        return complex(1, 0)
    return cmath.exp(complex(-math.pi * abs(t) / 2, t * (1 - EULER_GAMMA - math.log(abs(t)))))


def cdf_Z(x, T=60.0, n=24000):
    """P(Z <= x) by the Gil-Pelaez inversion formula
    F(x) = 1/2 - (1/pi) int_0^inf Im(e^{-itx} phi(t))/t dt."""
    h = T / n
    tot = 0.0
    for i in range(1, n + 1):
        t = (i - 0.5) * h
        val = (cmath.exp(complex(0, -t * x)) * char_Z(t)).imag / t
        tot += val
    return 0.5 - tot * h / math.pi


def density_Z(x, T=60.0, n=24000):
    """f(x) = (1/pi) int_0^inf Re(e^{-itx} phi(t)) dt."""
    h = T / n
    tot = 0.0
    for i in range(1, n + 1):
        t = (i - 0.5) * h
        tot += (cmath.exp(complex(0, -t * x)) * char_Z(t)).real
    return tot * h / math.pi
