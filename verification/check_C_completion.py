"""Check C: the exact completion reserve (Section 4) and the final assembly (Section 5).

* Lemma 4.1 (Szemeredi-Vu): random E in [1, T] with |E| = m, m^2 >= C T, has subset sums
  containing a long arithmetic progression (here an interval) of length >= c m^2;
* Lemma 4.2: divisors of D = lcm(1..z) in multiplicative intervals [U/C, U], via the
  constructive proof, for z = 40 and h = 1, 2;
* the residue-filling step: d - 1 weights coprime to d plus a progression of difference d
  give an integer interval;
* the interval-extension step: a weight w <= W + 1 extends [I, I+W] to [I, I+W+w];
* the size relations used in Sections 4-5 (log scale), including the disjointness of the
  three reserves and the window 1/(4 z^10) <= r <= 1/(2 z^10) for the final residual.
"""

import itertools
import math
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from eflib import *

random.seed(99)

print("C1. Subset sums of dense sets contain long progressions (Lemma 4.1)")
for T in [2000, 8000]:
    for factor_m in [4, 8]:
        m = int(factor_m * math.sqrt(T))
        E = random.sample(range(1, T + 1), m)
        bits = 1
        for w in E:
            bits |= bits << w
        # longest run of consecutive representable integers
        s = bin(bits)[2:][::-1]
        longest = max(len(run) for run in s.split("0"))
        check(longest >= 0.05 * m * m, f"T={T}, m={m}: subset sums contain an interval of length {longest} >= 0.05 m^2 = {0.05*m*m:.0f}")

print("C2. Divisors of D in multiplicative intervals (Lemma 4.2)")
z = 40
D = lcm_upto(z)
P = math.prod(sieve(z))
ps = sieve(z)
for h in [1, 2]:
    C = 2 * 4 ** h
    ok = True
    counts = []
    for trial in range(60):
        logU = random.uniform(h * math.log(z), math.log(D) - h * math.log(z))
        U = math.exp(logU)
        if U <= C * math.sqrt(D):
            Uc, flip = U, False
        else:
            Uc, flip = C * D / U, True
        t = Uc / z ** h
        # least divisor d of P in [t/2, t]  (Lemma 3.3)
        divs = []
        for k in range(len(ps) + 1):
            for c in itertools.combinations(ps, k):
                d = math.prod(c)
                if t / 2 <= d <= t:
                    divs.append((d, set(c)))
        if not divs:
            ok = False
            continue
        d, used = min(divs)
        avail = [r for r in ps if z / 4 <= r <= z and r not in used]
        made = set()
        for c in itertools.combinations(avail, h):
            dv = d * math.prod(c)
            val = D // dv if flip else dv
            ok &= D % val == 0 and U / C <= val <= U * (1 + 1e-12)
            made.add(val)
        counts.append(len(made))
    check(ok and min(counts) >= 1, f"h={h}: constructed divisors of D=lcm(1..40) lie in [U/C, U] and divide D "
          f"(at least {min(counts)} per interval, C = {C})")

print("C3. Filling residues and extending intervals")
ok = True
for trial in range(200):
    d = random.randint(1, 12)
    a = random.randint(0, 50)
    r = random.randint(20, 60)
    prog = {a + d * j for j in range(r + 1)}
    weights = [random.choice([w for w in range(1, 60) if math.gcd(w, d) == 1]) for _ in range(max(d - 1, 0))]
    sums = {0}
    for w in weights:
        sums |= {s + w for s in sums}
    # residue representatives s_rho
    srho = {}
    for s in sorted(sums):
        srho.setdefault(s % d if d > 1 else 0, s)
    ok &= len(srho) == d
    R = max(srho.values())
    for tt in range(a + R, a + d * r + 1):
        rho = (tt - a) % d if d > 1 else 0
        ok &= (tt - srho[rho]) in prog
check(ok, "progression a + d{0..r} plus residue representatives s_rho gives every integer in [a + R, a + dr]")
ok = True
for trial in range(300):
    I = random.randint(0, 100)
    W = random.randint(0, 100)
    S = set(range(I, I + W + 1))
    w = random.randint(1, W + 1)
    ok &= set(range(I, I + W + w + 1)) <= (S | {s + w for s in S})
check(ok, "if [I, I+W] is in the subset-sum set and w <= W + 1 is unused, then [I, I+W+w] is too")
ok = True
for trial in range(50):
    Cc = random.randint(2, 6)
    T0 = random.randint(5, 40)
    length = Cc * T0
    for j in range(1, 6):
        block = [random.randint(Cc ** (j - 1) * T0 + 1, Cc ** j * T0) for _ in range(Cc * Cc)]
        for w in block:
            ok &= w <= length + 1
            length += w
        ok &= length >= Cc ** (j + 1) * T0
check(ok, "block extension: C^2 weights from (C^(j-1)T, C^j T] raise the length from >= C^j T to >= C^(j+1) T")

print("C4. Size relations (log scale; L = log N, z = sqrt L)")
ok = True
for L in [1e6, 1e10, 1e16]:
    l = math.log(L)
    z = math.sqrt(L)
    logz = math.log(z)
    logD = z                                   # log D ~ z
    logT = 20 * logz
    # Section 4
    ok &= 2 * logT + math.log(2) < logD - 10 * logz            # 2T^2 = o(D/z^10)
    ok &= math.log(L * l * 20) - 10 * logz < -5                # m0/z^10 -> 0 (B <= 20)
    ok &= 10 * (logz - math.log(logz)) - math.log(20 * L * l) > 5   # (z/log z)^10 / m0 -> infinity
    ok &= 6 * (logz - math.log(2)) > 2 * math.log(L)            # (z/2)^6 > L^2
    ok &= 13 * logz - math.log(L) - 14 * math.log(logz) > 5     # z^13/(L (log z)^14) -> infinity
    ok &= logz - 2 * l * 1.0 < 0                                # O(z) L^{-B c0/8} with B c0 > 16 -> 0
    # Section 5: H(C) << L^-11 + z^-13 = o(z^-10)
    ok &= max(-11 * l, -13 * logz) < -10 * logz - 3
    # D < N/2 and Q^15 < N/2 for K = 60
    ok &= logD < L - math.log(2) and 15 * (60 * l + math.log(2)) < L - math.log(2)
check(ok, "for L = 1e6, 1e10, 1e16: all size relations of Sections 4-5 hold")
# the final residual window
ok = True
for zz in [10.0, 100.0, 1000.0]:
    rho = Fraction(3, 8) / Fraction(int(zz)) ** 10
    for HC_rel in [Fraction(0), Fraction(1, 100), Fraction(1, 9)]:
        HC = HC_rel / Fraction(int(zz)) ** 10
        for slack_rel in [Fraction(0), Fraction(1, 10 ** 6)]:      # L^-61 is tiny compared with z^-10 = L^-5
            r = rho + slack_rel / Fraction(int(zz)) ** 10 - HC
            ok &= Fraction(1, 4) / Fraction(int(zz)) ** 10 <= r <= Fraction(1, 2) / Fraction(int(zz)) ** 10
check(ok, "with rho = 3/(8 z^10), H(C) <= z^-10/9 and a tiny overshoot, the residual lies in [1/(4z^10), 1/(2z^10)]")

finish("check_C_completion")
