"""Check B: denominator correction (Section 3), on exact toy instances.

* Lemma 3.1: sum_{m > Q^{1/a}} m^{-a} <= Q^{-1} + Q^{1/a-1}/(a-1) <= 2 Q^{-1/2};
* Lemma 3.3: for P a primorial and 1 <= t <= P there is d | P with t/2 <= d <= t;
* Lemma 3.5: any q-1 integers coprime to q have subset sums covering Z/q (exhaustive, small q);
* the parameter identities of Proposition 3.4 (3 + 2 eps_K = b_K, 3 + 3 eps_K = K + (K-6)/4, ...);
* the large-prime cancellation of Proposition 3.4 on a toy: for several primes q, pools
  {q d_q r} whose inverse subset sums cover Z/q let us remove every q from the denominator
  of an arbitrary rational, simultaneously and without interference;
* the prime-power descent of Proposition 3.6 on a toy: processing prime powers in
  decreasing order reduces any denominator dividing D_Q to a divisor of D_z.
"""

import itertools
import math
import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from eflib import *

random.seed(17)

print("B1. Elementary lemmas")
ok = True
for Q in [10, 100, 10 ** 4, 10 ** 6]:
    for a in range(2, 12):
        m0 = math.floor(Q ** (1 / a)) + 1
        tail = sum(m ** (-a) for m in range(m0, m0 + 200000))
        bound1 = 1 / Q + Q ** (1 / a - 1) / (a - 1)
        ok &= tail <= bound1 * (1 + 1e-9) and bound1 <= 2 * Q ** -0.5
check(ok, "sum_{m > Q^(1/a)} m^-a <= 1/Q + Q^(1/a-1)/(a-1) <= 2 Q^(-1/2) (Q up to 1e6, 2 <= a <= 11)")

ok = True
primes = sieve(30)
P = 1
for r in primes:
    P *= r
    divs = sorted(d for k in range(len(primes[:primes.index(r) + 1]) + 1)
                  for c in itertools.combinations(primes[:primes.index(r) + 1], k)
                  for d in [math.prod(c)])
    for t in [1, 1.5, 2.9, P ** 0.3, P ** 0.5, P / 3, P] + [random.uniform(1, P) for _ in range(200)]:
        if 1 <= t <= P:
            ok &= any(t / 2 <= d <= t for d in divs)
check(ok, "Lemma 3.3: every t in [1, P] has a divisor d of the primorial P with t/2 <= d <= t (P up to 30#)")

ok = True
for q in range(2, 13):
    units = [u for u in range(1, q) if math.gcd(u, q) == 1]
    for seq in itertools.product(units, repeat=q - 1) if q <= 6 else (tuple(random.choice(units) for _ in range(q - 1)) for _ in range(400)):
        sums = {0}
        for u in seq:
            sums |= {(s + u) % q for s in sums}
        ok &= len(sums) == q
check(ok, "Lemma 3.5: q-1 units modulo q always have subset sums covering Z/q (exhaustive for q <= 6, random to 12)")

print("B2. Parameter identities in Proposition 3.4")
ok = True
for K in [Fraction(7), Fraction(13, 2) + 1, Fraction(60)]:
    eps = (5 * K - 18) / 12
    bK = 5 * K / 6
    ok &= eps > 0 and 3 + 2 * eps == bK and 3 + 3 * eps == K + (K - 6) / 4 and K - 1 - bK == K / 6 - 1
    ok &= bK - K - 1 == -1 - K / 6
check(ok, "3 + 2 eps_K = b_K, 3 + 3 eps_K = K + (K-6)/4 > K, K - 1 - b_K = K/6 - 1, b_K - K - 1 = -1 - K/6")
# K = 60 at which L do the ordering facts kick in (log scale, N = e^L)
L = 20000.0
K = 60
logQ = K * math.log(L) + math.log(2)
logy = L - K * math.log(L)
logz = 0.5 * math.log(L)
check(logz < logQ < logy and 15 * logQ < L - math.log(2),
      f"K = 60, log N = {L:.0f}: z < Q < y_K and Q^15 < N/2 (these need log N of order 10^4)")

print("B3. Large-prime cancellation (toy version of Proposition 3.4)")


def inverse_cover(pool, q):
    """subset of pool for each residue: dict residue -> subset (inverse sums mod q)."""
    reach = {0: ()}
    for r in pool:
        inv = pow(r, -1, q)
        new = dict(reach)
        for s, sub in reach.items():
            t = (s + inv) % q
            if t not in new:
                new[t] = sub + (r,)
        reach = new
    return reach


qs = [101, 103, 107, 109]
small_primes = [r for r in sieve(100) if 11 < r < 100]
pools = {}
for q in qs:
    d_q = 2 * 3 * 5          # a divisor of the primorial of the small primes, coprime to q
    pool = random.sample(small_primes, 13)
    cover = inverse_cover(pool, q)
    check(len(cover) == q, f"q={q}: inverses of 13 primes r < q cover Z/q (Croot-type covering)")
    pools[q] = (d_q, cover)
ok = True
for trial in range(200):
    # a random rational whose denominator has each q to at most the first power
    B = set()
    while len(B) < 12:
        n = random.choice([1, random.choice(qs)]) * random.randint(2, 60)
        if all(n % (q * q) for q in qs):
            B.add(n)
    x = sum(Fraction(1, n) for n in B)
    corr = Fraction(0)
    for q, (d_q, cover) in pools.items():
        # q*x has denominator coprime to q; reduce it modulo q
        qx = q * x
        res = (qx.numerator * pow(qx.denominator, -1, q)) % q
        sub = cover[(-d_q * res) % q]
        corr += sum(Fraction(1, q * d_q * r) for r in sub)
    y = x + corr
    ok &= all(y.denominator % q for q in qs)
check(ok, "200 random rationals: all four primes q removed from the denominator simultaneously")

print("B4. Prime-power descent (toy version of Proposition 3.6)")
z, Q = 5, 40
Dz = lcm_upto(z)
DQ = lcm_upto(Q)
pp = sorted({p ** e for p in sieve(Q) for e in range(1, 7) if z < p ** e <= Q}, reverse=True)
pool = {}
for q in pp:
    base = factor(q)
    r = next(iter(base))
    cands = [m for m in range(2, 4000) if math.gcd(m, q) == 1 and largest_prime_power(m) < q and all(e == 1 for e in factor(m).values())]
    random.shuffle(cands)
    pool[q] = cands[:14]
ok = True
for trial in range(150):
    # random rational with denominator dividing D_Q
    x = Fraction(random.randint(-10 ** 6, 10 ** 6), random.choice([d for d in range(1, 5000) if DQ % d == 0]))
    used = set()
    for q in pp:
        r = next(iter(factor(q)))
        a = factor(q)[r]
        den = x.denominator
        # invariant: no prime-power divisor of den exceeds q
        if largest_prime_power(den) > q:
            ok = False
        if den % q:
            continue
        qx = q * x
        res = (qx.numerator * pow(qx.denominator, -1, r)) % r
        # find subset of pool[q] with sum of m^{-1} = -res (mod r)
        found = None
        for k in range(0, 6):
            for sub in itertools.combinations(pool[q], k):
                if sum(pow(m, -1, r) for m in sub) % r == (-res) % r:
                    found = sub
                    break
            if found is not None:
                break
        if found is None:
            ok = False
            break
        for m in found:
            assert q * m not in used
            used.add(q * m)
        x = x + sum(Fraction(1, q * m) for m in found)
        ok &= x.denominator % (r ** a) != 0
    ok &= Dz % x.denominator == 0
check(ok, f"150 random x with den | D_{Q}: descent over prime powers in ({z}, {Q}] ends with den | D_{z} = {Dz}")

finish("check_B_denominators")
