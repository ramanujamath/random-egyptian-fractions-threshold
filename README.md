# A sharp threshold for random Egyptian fractions


This repository holds the manuscript (LaTeX source and PDF), an audit of the earlier version, and pure-Python scripts that check the analytic formulas and the arithmetic mechanisms of the proof.

## The paper in brief

Keep each integer 2 ≤ n ≤ N independently with probability p, giving a random set A. When does some subset of A have reciprocals summing to exactly 1?

* **Mass suffices (Theorem 1.1).** The obvious necessary condition Σ_{n∈A} 1/n ≥ 1 is also sufficient with probability → 1. This holds uniformly for p in [c₀/log N, c₁/log N].
* **Critical window (Corollary 1.2).** At 1/p = log N − log log N + s, the probability of a representation tends to P(Z ≥ s). Here Z is the stable law of index one with E e^{itZ} = exp(−π\|t\|/2 + it(1 − γ − log\|t\|)).
* **Threshold (Corollary 1.3).** The threshold is p ~ 1/log N. At p = 1/log N itself the probability tends to 0, but only like 1/log log N.

**Proof structure.** The proof uses three fixed reserves of denominators, each with reciprocal mass o(1):

1. A *cancellation reserve* built with Croot's theorem on subset sums of modular inverses. It removes large primes from the denominator of a partial sum.
2. A *prime-power reserve* that reduces the denominator to a divisor of lcm(1, …, √log N).
3. A *completion reserve*, built with the Szemerédi–Vu theorem on progressions in sumsets. Its retained subset sums cover every small multiple of 1/lcm(1, …, √log N).

## Repository layout

| Path | Contents |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | The rewritten manuscript (12 pages) |
| `AUDIT.md` | Audit of the earlier version: clarified steps, a quantitative remark, reference checks, notation changes, independent confirmations |
| `original/` | The earlier version that was audited |
| `verification/` | Verification scripts (Python standard library only) |

## Running the checks

```bash
python3 verification/run_all.py
```

This runs 45 checks in about 10 seconds and needs no third-party packages.

| Script | What it checks |
|---|---|
| `check_A_stable.py` | the Lévy–Khintchine exponent of Z, stability, the density and its tails, the binomial tail bound, the critical-window algebra, exact finite-N characteristic functions converging to the limit (N up to 10⁶), and a Monte Carlo illustration |
| `check_B_denominators.py` | Lemmas 3.1, 3.3 and 3.5, the parameter identities, and exact toy versions of the large-prime cancellation and the prime-power descent |
| `check_C_completion.py` | long progressions in subset sums (Szemerédi–Vu), divisors in multiplicative intervals, the residue-filling and interval-extension steps, and the size relations of Sections 4–5 |

The checks are sanity tests of the ingredients. The proofs in the paper are complete without them.

## Building the PDF

```bash
cd paper && latexmk -pdf main.tex
```
