# Audit of the original manuscript

**Original:** *A sharp threshold for random Egyptian fractions*, 14 pages (`original/Erdos_Random_Unit_Fractions.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`, 12 pages).
**Checks:** `verification/`. There are 45 automated checks and all pass; run `python3 verification/run_all.py`.

Every proof was read line by line. The analytic formulas, elementary lemmas, parameter relations and the correction mechanisms were tested numerically or on exact toy instances. **No mathematical error was found**: Theorem 1.1, Corollaries 1.2 and 1.3, and all supporting propositions are correct as stated, with the proofs given. Below: steps that needed justification, reference checks, a quantitative remark added, and notation changes. Numbers refer to the original.

## A. Steps that needed justification

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| A1 | Prop. 3.6, the descent | "Every other prime power introduced by the correction is smaller than q. Previously processed prime powers therefore remain absent." The invariant behind this was not stated, and it was not said why v_r(den) equals a exactly at the step q = r^a. | The invariant is now explicit: no prime power larger than the current q divides the denominator. It implies v_r(den) = a when q \| den, and it is preserved because the new primes lie in (q/2, q) and appear only to the first power. |
| A2 | Prop. 3.4, "qH(B) has a well-defined residue" | Correct, but the reason (each q > Q divides each denominator at most once, by (3.1)) was only implicit. | Stated. Also stated why q H(C_q) = Σ 1/(d_q r) gives the required congruence (d_q is coprime to q). |
| A3 | Prop. 2.2, imaginary part | "Integration by parts … with the compensation term split at u = 1" was compressed. | The two boundary terms add up to t, and the remaining integral is t(−γ − log t). Verified numerically (check A1). |
| A4 | Thm 1.1 proof | Uniform convergence of distribution functions was used without naming it. | Cited as Pólya's theorem, and the event {1 ≤ S < 1 + δp} rewritten in terms of Z_N. |
| A5 | Prop. 4.3, union bound over blocks | "O(z) exp(−Bc₀ log L/8) = o(1)" uses βc₀ > 16 to get L^{−2−ε} against z ≍ L^{1/2}. | Made explicit. |
| A6 | Lemma 4.1 statement | "d ≥ 1" was listed twice. | Removed. |

## B. A quantitative remark added

The original states P(E_{N,1/log N}) → 0 (Corollary 1.3). This is correct, but the convergence is extremely slow. The probability is asymptotically P(Z ≥ log log N), and since the Lévy measure in (2.1) is du/u², the right tail of Z is **P(Z > x) ~ 1/x**. So P(E_{N,1/log N}) ≈ 1/log log N, which is still about 0.38 at N = 10⁶; a Monte Carlo run gives 0.31. The rewrite records this and the tail asymptotics. It also explains why the critical window sits above 1/log N: the heavy right tail of Z.

## C. References

| # | Reference | Status |
|---|-----------|--------|
| C1 | Szemerédi–Vu, Theorem 7.1 | Checked against arXiv:math/0507539. For A ⊂ [n] with l ≤ \|A\|/2 and l^d\|A\| ≥ Cn, l\*A (sums of l distinct elements) contains a proper GAP of rank d′ ≤ d and volume ≥ c l^{d′}\|A\|. With d = 1 this is exactly what Lemma 4.1 uses. |
| C2 | Croot, *Mathematika* 46 (1999), Proposition 2 | **Not checked**: the source was not accessible. The statement used (Lemma 3.2) should be compared with the original before submission, in particular the exponents 3 + 2ε and 3 + 3ε and the requirement that the r_i be primes coprime to m. A Croot-type covering was confirmed on toy instances (check B3). |
| C3 | Conlon–Fox–He–Mubayi–Pham–Suk–Verstraëte | Confirmed: *Discrete Analysis* 2025:28; the proof sets aside a reservoir to reduce denominators. |
| C4 | Bloom, Croot (Annals), Liu–Sawhney, Martin | Not re-checked; kept as cited. |

## D. Presentation and notation

* **Overloaded symbols.** The original reused many letters. The rewrite separates them:

  | Object | Original | Rewrite |
  |---|---|---|
  | correction set (large primes) | C | 𝒞 |
  | constant in (3.3) | C_K | κ_K |
  | constant 2·4^h in Lemma 4.2 | C | λ_k |
  | Szemerédi–Vu constants | C\*, c\* | C_SV, c_SV |
  | primorials / prime sets | P_N, P(q), P, P | Π_N, 𝒫(q), Π_z, 𝒫_z |
  | reserves | R_{N,K}, T_{N,K}, F_N | 𝓡, 𝓣, 𝓕 |
  | admissible set | G_{N,K} | 𝒢 |
  | pools | R_q, T_q | 𝓡_q, 𝓣_q |
  | weight sets / interval length | W_j, W | 𝒲_j, Λ |
  | retained weights | E_j, E | 𝒮_j, 𝒮 |
  | \|E\|, block size | m, m₀ | M, M₀ |
  | constant with Bc₀ > 16 | B | β |
  | trimmed random set | B_N | A° |
  | harmonic numbers / reciprocal mass | H_m / H(B) | h_m / H(B) |
  | Lemma 4.2 parameter (and h = 10) | h | k |
  | cofactor in T_q | m | u |
  | progression start, step, length | a, d, r | a₀, Δ, τ |
  | residue index / ρ = 3/(8z¹⁰) / residual | ρ / ρ / r | θ / ϱ₀ / ϱ |
  | max s_ρ | R | s_max |
  | distribution functions | F_N, F | Ψ_N, Ψ |
  | subset index set | J | 𝒥 |

* **Definitions added.** Upper density, reciprocal mass, reserves (with an outline of what each does), den(·), P*, D_u, stable law of index one, and the weight description of the completion reserve.
* **Structure.** The introduction now has background, notation, results, related work and outline sections. The three reserves are listed with their roles before the details.
* **Author information.** Postal address added; author-contributions statement added; the original AI-assistance and other declarations are kept.

## E. Independent confirmations (see `verification/`)

* **The stable law Z:**
  * (2.1) evaluated numerically equals −π\|t\|/2 + it(1 − γ − log\|t\|) to 10⁻³, at four values of t.
  * ∫(cos tu − 1_{u≤1})/u du = −γ − log t.
  * Stability: m copies of Z sum in law to mZ + m log m.
  * The density is nonnegative, and the right tail is ~ 1/x.
* **Convergence to Z:**
  * The exact finite-N characteristic function of S/p − log(Np) approaches (1.1) for N = 10³ … 10⁶. The error decreases at rate O(p).
  * Monte Carlo at N = 10⁶ agrees with the limit law.
* **Bounds and algebra:**
  * The binomial tail bound (1.2) holds, checked with exact binomial sums.
  * The critical-window algebra 1/p − log(Np) = s + o(1) holds.
* **Lemmas 3.1, 3.3 and 3.5:**
  * Lemma 3.1: the integral-comparison inequality holds.
  * Lemma 3.3: primorial divisors exist for every t in [1, P], with P up to 30#.
  * Lemma 3.5: confirmed exhaustively for q ≤ 6 and on random sequences for q ≤ 12.
* **Prop. 3.4:**
  * The parameter identities 3 + 2ε_K = b_K and 3 + 3ε_K = K + (K − 6)/4 hold.
  * For K = 60, the orderings z < Q < y_K and Q¹⁵ < N/2 hold once log N is about 2·10⁴.
* **Exact toy versions:**
  * Large-prime cancellation: four primes are removed simultaneously from 200 random denominators.
  * Prime-power descent: every denominator dividing D₄₀ is reduced to one dividing D₅.
* **Lemma 4.1 illustrated:** random m-subsets of [T] with m ≥ 4√T have subset sums containing intervals far longer than 0.05m².
* **Lemma 4.2:** the constructed divisors of lcm(1..40) lie in [U/λ_k, U] for k = 1, 2.
* **Prop. 4.3 mechanics:**
  * The residue-filling step and the interval-extension step both work as described.
  * The block-by-block growth C^j T → C^{j+1} T holds.
* **Size relations:** all those of Sections 4–5 hold at log N = 10⁶, 10¹⁰, 10¹⁶. The final residual window 1/(4z¹⁰) ≤ ϱ ≤ 1/(2z¹⁰) holds.
