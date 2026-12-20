# The Lemke Oliver-Soundararajan heuristic to all orders: a truncated-sieve evaluation and two pre-registered blind tests up to 10^19

Draft, 2026-12-18. Programme agents X20 (model, round 1), X21 (round 2), X22 (literature, refereeing, this draft). Status: conjectural model, tested numerically. Nothing here is proved beyond the elementary identity of section 2. Claims still to be checked are marked [check].

## Abstract
Lemke Oliver and Soundararajan (LOS) explained the bias against equal residues of consecutive primes with a Hardy-Littlewood (HL) heuristic. They kept the singular-series terms on at most two points and stated the resulting first-order law, delta(a,b) ~ c1 loglog x/log x + c2/log x. They noted non-oscillating lower-order terms of size about (loglog x/log x)^2 that they did not explain.

We observe that the full inclusion-exclusion of the LOS heuristic, with the singular series truncated at primes up to z, is exactly the expected count of consecutive pairs in Granville's truncated-sieve random model. In that model the integers coprime to all primes up to z are declared prime independently with probability 1/(log y prod_{p<=z}(1-1/p)). This makes the heuristic computable to all orders, by a linear recursion over a period or a long stretch. We add the primes above z back at pair level.

Two pre-registered blind rounds test the resulting parameter-free prediction ("HLc"):
* Round 1 (z = 23): five windows of length 4e10 at 10^13 to 10^17, moduli 3, 4, 5, 7, 8. RMS error 1.0e-4 to 6e-4, which is 25 to 119 times smaller than the first-order law.
* Round 2 (z = 113, tolerances frozen from round 1): windows of length 1e11 at 10^18, 4·10^18 and 10^19, adding fresh moduli 9, 11, 16 and triples. RMS error 4e-6 to 2.3e-4, about 0.1 to 1.3 multinomial standard errors, and 76 to 1004 times smaller than the first-order law.

At 10^19 the share of consecutive primes with the same last digit is 0.21309. HLc predicts 0.21311, the first-order law 0.21565. We find that the second-order discrepancy of the first-order law has two comparable sources:
* the exact evaluation of LOS's own retained terms, which already fixes all sign errors of the first-order law for q = 7, 11, 16;
* the discarded terms on three or more points.

## 1. Introduction and prior work

### 1.1 The bias
For a modulus q and reduced residues a, b, let N(a,b) count consecutive primes (p_n, p_{n+1}) in a window with p_n = a, p_{n+1} = b (mod q). Write delta(a,b) = phi(q)^2 N(a,b)/N - 1. LOS [LOS16] conjectured
delta(a,b) = c1(q;a,b) loglog x/log x + c2(q;a,b)/log x + O((loglog x/log x)^2) (in cumulative form against li(x)),
with c1 = (phi(q)/2)(1/phi(q) - [a = b]) and c2 given by their eq. (2.20) through L-function constants.

Their heuristic (their section 2) expands
1_P(n) 1_P(n+h) prod_{0<t<h, (t+a,q)=1} (1 - 1_P(n+t))
around the conditional density c = q/(phi(q) log y). Under a uniform HL conjecture this gives a sum over A ⊂ {0,h} and T ⊂ [1,h-1] of the modified singular series S_{q,0}(A ∪ T) (their (2.9)-(2.11)). LOS then argue from the Montgomery-Soundararajan [MS04] square-root cancellation that terms with |A|+|T| >= 3 contribute O((loglog x)^2/(log x)^3) to the count, and discard them. They observe in the data non-oscillating lower-order terms that "may play a bigger role in the computable range" [check exact wording].

### 1.2 What was known (full-text check, 2026-12-18; sources in dl/)
* **Wu [Wu19]** (sections 2-4 and appendices read). Wu reorganises (2.11) by |T| and proves, conditionally on an MS-type asymptotic for S_{q,0}, that D_n and D_{>=n} are O_n((loglog y)^n/(log y)^{n/2-1}) (his Theorem 1). He argues that keeping only zero- and two-element sets "may not be accurate enough", and writes down D_1 with the three-element sets included. He computes singular series up to five-element sets with max H <= 150, "prepared for future work numerically integrating ... by truncating at D_5". No numerical comparison of such a truncation is reported. Separately, he fits a term of size (loglog x)^2/(log x)^2 to q = 3 data sampled up to 10^18. Wu therefore already identifies the discarded terms as a candidate source of the lower-order terms. He neither evaluates them nor tests them.
* **Granville's model** [Gr95], as described by Banks, Ford and Tao [BFT] (introduction) and used by Granville and Lumley [GL] (section "Cramér's heuristic" and "Applying the modified Cramér heuristic"). Integers with a prime factor up to z are discarded and the rest are kept independently with probability 1/(kappa log n). BFT state that this set "satisfies the analog of [the Hardy-Littlewood conjecture] with S(H) replaced by S_A(H)", and GL that it predicts "admissible prime k-tuplets (with k <= z)". The k-point identity of section 2 is therefore known. Neither paper considers residues of consecutive primes. BFT's own model (random residue classes, z(t) ~ t^{1/e^gamma}) is different and is not used here.
* **Tao's blog** [Tao16], post and all visible comments read.
  * The post explains the bias through a two-point (non-consecutive) relaxation.
  * In the comments, Tao (23 March 2016) computes the bias of a random model on integers ending in 1, 3, 7, 9. A commenter (27 December 2016) repeats this after removing multiples of 2, 3, 5.
  * Tao then replies (28 April 2017) that removing 7, 11, 13, ... gives a sequence of "not-quite-correct predictions" that "do indeed seem ... [to] converge fairly rapidly to the numerical data", and that "this is basically the analysis that Lemke Oliver and Soundararajan actually do", with HL asserting that the sequence converges to the true statistics.
  * So the idea that sieved random models reproduce LOS, with HL as the limit, is informally on record. No exact evaluation or quantitative comparison is given.
  * (A 2018 comment of Tao on the same page that mentions a "modified Cramér model" concerns a different bias, arXiv 1807.00406.)
* **Holt** [Ho16, Ho24] (abstract and body skimmed). A deterministic census of gaps in the cycle of integers coprime to p_k#, compared qualitatively with the LOS data. There is no thinning by 1/log y and no link to the singular series. He argues that the biases are transient.
* **Lichtblau** [Li19]. The chapter itself could not be accessed. His 2016 ACMES abstract and his Wolfram Community post give an elementary exclusion heuristic mod 3 and 7, and mention slides with "some amount of analysis that shows reasonable agreement with observed frequencies". A small-prime sieve computation in the chapter cannot be excluded [check: obtain the chapter].
* Other citing work screened by X21 at abstract level (89 papers citing [LOS16]), with nothing equivalent found [check]: Ash-Beltis-Gross-Sinnott (2011), LOS 1709.06168, Kuperberg 2109.03767 and 2301.06095, de la Bretèche 2410.02480, David-Devin-Nam-Schlitt 2105.05048, Garg (IJMTT 2026).

### 1.3 What is new here (to our knowledge [check])
1. The exact statement that LOS's full expansion (2.11), with S_q truncated at z, equals the expected consecutive-pair count of Granville's model (section 2). This is elementary once stated.
2. Its exact numerical evaluation to all orders by a forward recursion, for z up to 113.
3. A pair-level correction for the primes above z (section 3).
4. Two pre-registered blind tests, at 10^13 to 10^19 and q up to 16, with errors at the level of sampling noise in round 2 (section 5).
5. A decomposition of the second-order error of the first-order law (section 6).

## 2. The model and the all-orders identity
Fix q and z such that every prime factor of q is at most z. Let P = prod_{p<=z} p, kappa = prod_{p<=z}(1-1/p) and y the height. Let X_n = 0 if (n,P) > 1. Otherwise X_n is Bernoulli(rho) with rho = 1/(kappa log y), independently over n. Write S_{q,z}(H) = prod_{p<=z, p∤q} (1 - nu_p(H)/p)(1 - 1/p)^{-|H|}, where nu_p(H) is the number of residues of H mod p. Define S_{q,0,z} by inclusion-exclusion as in [LOS16].

**Lemma 1** (correlations; known, cf. [BFT], [GL]). Let n be uniform in a full period subject to n = a (mod q), and let (a+h, q) = 1 for all h in H. Then E prod_{h in H} X_{n+h} = c^{|H|} S_{q,z}(H) and E prod_{h in H}(X_{n+h} - c) = c^{|H|} S_{q,0,z}(H), with c = q/(phi(q) log y).

*Proof.* The probability that all n+h are coprime to P, given n = a mod q, is prod_{p<=z, p∤q}(1 - nu_p(H)/p). Also rho prod_{p<=z, p∤q}(1 - 1/p) = c. The second formula follows by expanding the product.

**Proposition 2** (all-orders identity). For each h > 0 with (a+h, q) = 1, the model probability that n and n+h are "prime" and no n+t with 0 < t < h is "prime" (given n = a mod q) equals
sum_{A ⊂ {0,h}} sum_{T ⊂ U_h} (-1)^{|T|} S_{q,0,z}(A ∪ T) c^{2+|T|} (1-c)^{|U_h|-|T|},  with U_h = {0 < t < h : (t+a, q) = 1}.
This is LOS (2.9) in local form with S_{q,0} replaced by S_{q,0,z}. Summed over h = b-a (mod q), it gives the expected density of consecutive pairs (a,b).

*Proof.* Terms with t not coprime to q vanish identically. The rest is LOS's expansion (2.6), a finite algebraic identity, followed by Lemma 1 applied term by term.

Checks and remarks:
* Exact check for q = 3, z = 5, L = 8 and all admissible h <= 19: model and full expansion agree to 3e-17 (x22 identity_check.py).
* The pair truncation alone gives non-zero (even negative) weights to impossible odd gaps, for example -2.3e-3 at h = 13, which the higher-order terms cancel exactly.
* The identity concerns the local form (constant log y in a gap), as in LOS (2.6).
* There is no z = infinity model, since rho > 1 once kappa log y < 1. "LOS to all orders with the full singular series" is used here only as the limit of the corrected z-models in section 3 [check whether a cleaner limiting statement exists].

## 3. Primes above z: the pair-level tail correction
For p > z the local factor f_p(H) = (1 - nu_p(H)/p)(1 - 1/p)^{-|H|} equals the product of its pair factors up to O(|H|^2/p^2), provided no three elements of H are congruent mod p. We therefore approximate
delta_HLc = delta_SIEVE(z) + delta_PAIR(S_q) - delta_PAIR(S_{q,z}),
where PAIR is LOS's pair-truncated heuristic (terms with |A|+|T| <= 2) evaluated exactly, with exact geometric weights (1-c)^{|U_h|-|T|} and exact two-point singular series (no asymptotics).

What this neglects:
* sets with three or more points congruent modulo some p > z (span > 2p, weight roughly e^{-2z/log y});
* the coupling between the tail and the 3+-point small-prime terms.

Both effects are second order and neither is bounded analytically [check: derive a bound]. Empirically, at 10^18 to 10^19:
* the tail term is 7e-5 to 2.4e-4 RMS;
* the corrected value moves by 1e-5 to 1e-4 between z = 71 and z = 113, against up to 2e-4 at pair level;
* between z = 23 and z = 113 the correction cuts the z-dependence by a factor of 3 to 7 for q = 3, 4, 8, 9, 11, 16, by about half for q = 5, and not at all for q = 7 (3.6e-4 in both cases; x22 tail_check.out).

At z = 23 the correction is therefore only partial. This matches the residual of 2 to 4 sigma seen in round 1, which shrinks to noise at z = 71 and z = 113.

## 4. Computation
* **Prime counts.** Segmented sieves (X20 src/pairs.c, X21 src/cnt.c, bit-segmented with base primes to sqrt(hi)) count consecutive pairs and triples by residue. Only counts are stored.
* **Gates.**
  * pi(10^9) = 50847534 and pi(10^10) = 455052511 reproduced.
  * cnt.c equals pairs.c cell for cell on [10^17, 10^17 + 10^6).
  * A deterministic Miller-Rabin test (12 bases) agrees with the sieve in every residue class on a 10^6 sub-window at the start of each blind window, and on windows just below each height.
  * Cell sums equal the pair count for every modulus, and the q = 5 and q = 10 tables agree after relabelling (x22 check_x22.py).
* **Model.**
  * SIEVE(z) is summed exactly by a forward recursion. Each survivor n adds rho·g_a to the pair (a, n mod q). The accumulator g_a = sum over earlier survivors m = a of rho prod (1 - rho) over the survivors strictly between m and n is updated as g <- (1 - rho) g, g_{n mod q} += rho. Triples use a second accumulator.
  * z = 23: one full period 4·P(23), about 8.9e8 integers, after a warm-up of 2e4.
  * z = 71 and z = 113: a stretch of 2e9 integers. Two disjoint stretches agree to 5e-7 to 1.2e-5.
* **Pair heuristic.** O(h_max) by prefix sums per residue class, with h_max = 45 log y. Validated against a direct O(h^2) sum (x22 pair_check.py).
* **First-order law (LOS1).**
  * Their c1, c2 in local form at L = log(window midpoint), with c2 from (2.20) via L(0,chi) L(1,chi) A_{q,chi}.
  * It reproduces every closed form printed in [LOS16]. For q = 3, delta(1,1) = -(log L + log(2 pi/3))/(2L).
  * This is "their constants in local form", not their cumulative statement.

## 5. Two blind rounds
Protocol, both rounds:
* Predictions and rules were hashed and set read-only before any blind window was sieved.
* Windows with a failed gate would have been voided. None failed.
* The error measure is E_X = RMS over all unit cells of (delta_X - delta_data), with sigma_cell = phi(q)/sqrt(N).
* X22 re-derived every number below from the stored counts and the registered prediction files, and verified hashes and file times.

Timing:
* Round 1: registered 01:24:53 UTC, windows sieved 01:25-01:32.
* Round 2: registered 01:54:13 UTC, windows sieved 01:54-02:11.

Round 2's tolerances and its choice z = 113 used round 1's (then known) data. Only round 2's heights and its moduli 9, 11, 16 are blind for it.

### 5.1 Round 1 (z = 23; windows [X, X + 4e10))
| window | L | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_HLc | E_HLc/sigma |
|---|---|---|---|---|---|---|---|---|
| 1e13 | 29.94 | 3 | 1.336e9 | 5.5e-05 | 8.01e-03 | 3.24e-03 | 1.63e-04 | 3.0 |
| 1e13 | 29.94 | 4 | 1.336e9 | 5.5e-05 | 7.63e-03 | 3.04e-03 | 9.75e-05 | 1.8 |
| 1e13 | 29.94 | 5 | 1.336e9 | 1.1e-04 | 1.33e-02 | 8.65e-03 | 4.99e-04 | 4.6 |
| 1e13 | 29.94 | 7 | 1.336e9 | 1.6e-04 | 6.91e-02 | 1.12e-02 | 5.93e-04 | 3.6 |
| 1e13 | 29.94 | 8 | 1.336e9 | 1.1e-04 | 9.76e-03 | 3.24e-03 | 2.35e-04 | 2.2 |
| 1e15 | 34.54 | 3 | 1.158e9 | 5.9e-05 | 6.35e-03 | 2.64e-03 | 1.14e-04 | 1.9 |
| 1e15 | 34.54 | 4 | 1.158e9 | 5.9e-05 | 6.09e-03 | 2.45e-03 | 1.31e-04 | 2.2 |
| 1e15 | 34.54 | 5 | 1.158e9 | 1.2e-04 | 1.03e-02 | 6.84e-03 | 3.49e-04 | 3.0 |
| 1e15 | 34.54 | 7 | 1.158e9 | 1.8e-04 | 5.95e-02 | 8.40e-03 | 5.69e-04 | 3.2 |
| 1e15 | 34.54 | 8 | 1.158e9 | 1.2e-04 | 7.88e-03 | 2.63e-03 | 2.85e-04 | 2.4 |
| 1e17 | 39.14 | 3 | 1.022e9 | 6.3e-05 | 5.23e-03 | 2.26e-03 | 1.55e-04 | 2.5 |
| 1e17 | 39.14 | 4 | 1.022e9 | 6.3e-05 | 5.00e-03 | 2.02e-03 | 1.52e-04 | 2.4 |
| 1e17 | 39.14 | 5 | 1.022e9 | 1.3e-04 | 8.20e-03 | 5.54e-03 | 3.28e-04 | 2.6 |
| 1e17 | 39.14 | 7 | 1.022e9 | 1.9e-04 | 5.25e-02 | 6.63e-03 | 4.67e-04 | 2.5 |
| 1e17 | 39.14 | 8 | 1.022e9 | 1.3e-04 | 6.50e-03 | 2.20e-03 | 2.29e-04 | 1.8 |

The 1e14 and 1e16 windows are similar; the full table is in x22 tables.out.

Over all 25 cases:
* E_LOS1/E_HLc = 25 to 119;
* E_PAIRinf/E_HLc = 9 to 31;
* E_HLc/sigma = 1.8 to 4.6.

All registered rules passed except R2. R2 required at least 90% of cells to have the LOS1 sign; it failed (340/380) because LOS1 has the wrong sign in 8 of 36 cells for q = 7 in every window. The residual of consistent sign (data slightly more biased on the diagonal) was registered in advance as exploratory rule R8 and passed. A post hoc z = 71 evaluation reduced it to 0.5 to 1.8 sigma.

Triples (uncorrected z = 23 sieve) beat the first-order triple law by 2.7 to 15 times, but were off by about 30 sigma for q = 3. This is z-truncation.

### 5.2 Round 2 (z = 113; windows [X, X + 1e11))
| window | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_SIEVE113 | E_HLc | E_HLc/sigma |
|---|---|---|---|---|---|---|---|---|
| 1e18 | 3 | 2.413e9 | 4.1e-05 | 4.74e-03 | 2.06e-03 | 8.11e-05 | 5.96e-06 | 0.15 |
| 1e18 | 4 | 2.413e9 | 4.1e-05 | 4.54e-03 | 1.84e-03 | 6.29e-05 | 3.61e-05 | 0.89 |
| 1e18 | 5 | 2.413e9 | 8.1e-05 | 7.38e-03 | 5.00e-03 | 1.77e-04 | 7.47e-05 | 0.92 |
| 1e18 | 7 | 2.413e9 | 1.2e-04 | 4.96e-02 | 5.93e-03 | 1.82e-04 | 1.56e-04 | 1.28 |
| 1e18 | 8 | 2.413e9 | 8.1e-05 | 5.94e-03 | 2.00e-03 | 1.12e-04 | 6.48e-05 | 0.80 |
| 1e18 | 9 | 2.413e9 | 1.2e-04 | 1.17e-02 | 5.42e-03 | 1.97e-04 | 1.10e-04 | 0.90 |
| 1e18 | 11 | 2.413e9 | 2.0e-04 | 2.86e-02 | 1.07e-02 | 2.98e-04 | 2.11e-04 | 1.04 |
| 1e18 | 16 | 2.413e9 | 1.6e-04 | 1.83e-02 | 3.06e-03 | 2.32e-04 | 1.71e-04 | 1.05 |
| 1e19 | 3 | 2.286e9 | 4.2e-05 | 4.35e-03 | 1.92e-03 | 6.89e-05 | 4.69e-06 | 0.11 |
| 1e19 | 4 | 2.286e9 | 4.2e-05 | 4.14e-03 | 1.66e-03 | 7.24e-05 | 4.12e-06 | 0.10 |
| 1e19 | 5 | 2.286e9 | 8.4e-05 | 6.78e-03 | 4.66e-03 | 9.15e-05 | 8.07e-05 | 0.96 |
| 1e19 | 7 | 2.286e9 | 1.3e-04 | 4.70e-02 | 5.38e-03 | 1.68e-04 | 1.18e-04 | 0.94 |
| 1e19 | 8 | 2.286e9 | 8.4e-05 | 5.44e-03 | 1.81e-03 | 1.18e-04 | 4.21e-05 | 0.50 |
| 1e19 | 9 | 2.286e9 | 1.3e-04 | 1.06e-02 | 4.87e-03 | 2.01e-04 | 1.39e-04 | 1.11 |
| 1e19 | 11 | 2.286e9 | 2.1e-04 | 2.61e-02 | 9.64e-03 | 2.48e-04 | 1.81e-04 | 0.87 |
| 1e19 | 16 | 2.286e9 | 1.7e-04 | 1.64e-02 | 2.78e-03 | 2.18e-04 | 1.54e-04 | 0.92 |

The 4e18 window is similar (x22 tables.out). Over all 24 cases:
* E_LOS1/E_HLc = 76 to 1004;
* E_PAIRinf/E_HLc = 18 to 409;
* E_HLc < E_SIEVE113 in 24/24.

All nine registered rules passed, including the fresh moduli 9, 11 and 16 (9/9).

Triples used the tail-corrected model TC: the z = 113 sieve times a renormalised pair-level tail factor. Results:
* E_TC = 9.6e-6 to 1.7e-4, which is 0.16 to 1.04 sigma;
* uncorrected E_TS113 = 9.2e-5 to 2.8e-4;
* first-order law 6.4e-3 to 1.7e-2.

### 5.3 Equal last digits
Share of consecutive primes (both coprime to 10) with the same last digit; under the null it would be 0.25.

| window | data | HLc | LOS1 | PAIRinf |
|---|---|---|---|---|
| 1e13 | 0.19971 | 0.19984 | 0.20456 | 0.20284 |
| 1e15 | 0.20526 | 0.20535 | 0.20906 | 0.20775 |
| 1e17 | 0.20960 | 0.20969 | 0.21268 | 0.21165 |
| 1e18 | 0.21146 | 0.21145 | 0.21424 | 0.21331 |
| 4e18 | 0.21246 | 0.21247 | 0.21510 | 0.21424 |
| 1e19 | 0.21309 | 0.21311 | 0.21565 | 0.21482 |

## 6. What explains the lower-order terms of the first-order law
The shift from LOS1 to HLc (which tracks the data to 1e-4 or better) splits naturally into two parts.
* **(i) PAIRinf - LOS1.** These are LOS's retained terms (|A|+|T| <= 2) evaluated exactly. LOS1 keeps only the first two terms of their asymptotic expansion. In their simplifications (2.17)-(2.19) and in their Proposition 2.1 they drop terms of relative size loglog y/log y in D, as well as the oscillating Z_{q,v}(H) and O(H^{-1+eps}) terms.
* **(ii) HLc - PAIRinf.** These are the terms with |A|+|T| >= 3 (plus the tail above z).

Both parts are of second order. Projecting part (i) onto the total shift (all blind windows) gives its share:

| q | 3 | 4 | 5 | 7 | 8 | 9 | 11 | 16 |
|---|---|---|---|---|---|---|---|---|
| share of (i) | 0.56-0.61 | 0.60-0.61 | 0.33-0.38 | 0.88-0.91 | 0.74-0.78 | 0.63 | 0.77 | 0.99 |

Example: at 10^15, q = 3, cell (1,1): LOS1 -0.06198, PAIRinf -0.06569, HLc -0.06821, data -0.06833. Of the -0.00623 shift, 60% is pair-level and 40% comes from three or more points.

Thus the 3+-point terms that LOS discard are necessary: without them PAIRinf misses by 9 to 400 times E_HLc. They are, however, not the whole second-order effect, contrary to a first reading of round 1.

The sign errors of LOS1 (8 of 36 cells for q = 7; 4 to 6 of 100 for q = 11; 8 of 64 for q = 16) are already removed by PAIRinf, except 2 cells for q = 11 at 10^19. They are an artefact of truncating the asymptotic expansion at order 1/log y.

An asymptotic expansion of HLc to order (loglog y/log y)^2 was not obtained. A three-term interpolation in round 1 was ill-conditioned [check: derive the 3-point constant from the de la Bretèche and Kuperberg asymptotics for 3-point singular-series sums].

## 7. Limitations
* **Heuristic status.** HLc rests on a uniform Hardy-Littlewood conjecture for all k (through the model's truncated singular series) and on an unproved tail approximation. The agreement is numerical evidence for the heuristic in this range, not a proof of anything.
* **Local form.** All predictions are local (density at the window midpoint). LOS's conjecture is cumulative, and the two forms differ at second order. Our LOS1 is their constants in local form.
* **Model choices fitted on data.** The tolerances and model choices of round 2 (z = 113, the tail-corrected triples) were tuned on round 1's data. Round 1's tolerances were tuned on the known range 10^8 to 10^12.
* **Noise model.** The sampling noise model (multinomial sigma_cell) is only roughly checked. Second differences over nine blocks of 10^9 give observed/expected 0.35 to 1.4. Round 2's q = 3, 4 residuals are unusually small: 0.10 to 0.16 sigma in four of six cases [check: estimate the true variance of consecutive-pair counts, e.g. by splitting a window].
* **z-convergence.** It is shown only empirically (23, 71, 113). The triple tail correction is a Markov-type approximation that X21 did not expect, before the test, to converge.
* **Range of moduli.** Moduli up to 16, heights up to 10^19, windows of 4e10 to 1e11. Larger q needs larger z.
* **Novelty.** The novelty assessment rests on full texts of Wu, Granville-Lumley, Banks-Ford-Tao, LOS and Tao's blog, and on abstracts for the rest. Lichtblau's chapter [Li19], Granville [Gr95] and Wu's earlier version were not read [check].

## References
* [LOS16] R. J. Lemke Oliver, K. Soundararajan, Unexpected biases in the distribution of consecutive primes, Proc. Natl. Acad. Sci. USA 113 (2016) E4446-E4454; arXiv:1603.03720.
* [LOS17] R. J. Lemke Oliver, K. Soundararajan, The distribution of consecutive prime biases and sums of sawtooth random variables, arXiv:1709.06168 [check venue].
* [Wu19] D. Wu, Nonuniform distributions of residues of prime sequences in prime moduli, arXiv:1908.07095 (2019).
* [Gr95] A. Granville, Harald Cramér and the distribution of prime numbers, Scand. Actuar. J. 1995, 12-28 [check pages].
* [GL] A. Granville, A. Lumley, Primes in short intervals: heuristics and calculations, arXiv:2009.05000 (Experimental Math., [check year]).
* [BFT] W. Banks, K. Ford, T. Tao, Large prime gaps and probabilistic models, Invent. Math. 233 (2023); arXiv:1908.08613.
* [MS04] H. L. Montgomery, K. Soundararajan, Primes in short intervals, Comm. Math. Phys. 252 (2004); arXiv:math/0409258.
* [Tao16] T. Tao, Biases between consecutive primes, blog post, 14 March 2016, with comments (in particular 23 March 2016, 27 December 2016, 28 April 2017).
* [Ho16] F. B. Holt, On the last digits of consecutive primes, arXiv:1604.02443. [Ho24] F. B. Holt, Expected biases in the distribution of consecutive primes, arXiv:2405.03540.
* [Li19] D. Lichtblau, Modeling the biases in last digit distributions of consecutive primes, in: Proceedings of the 2015 and 2016 ACMES Conferences, Fields Inst. Commun. 82 (2019) [check pages].
* [ABGS] A. Ash, L. Beltis, R. Gross, W. Sinnott, Frequencies of successive pairs of prime residues, Experiment. Math. 20 (2011) 400-411.
* [Ku] V. Kuperberg, Odd moments in the distribution of primes, arXiv:2109.03767; [dlB] R. de la Bretèche, arXiv:2410.02480 [check titles].
* [Ga26] D. Garg, Measuring the second-order constants of the Lemke Oliver-Soundararajan bias across prime moduli, IJMTT 72(10) (2026) 125-134 [check].

## Appendix: reproducibility
Counts, predictions and code are kept by the original agents:
* /home/bas/tien-experimenten/nacht/x20_consecutive (round 1);
* /home/bas/tien-experimenten/nacht/x21_consec2 (round 2).

The referee scripts are in /home/bas/tien-experimenten/nacht/x22_consec_paper:
* check_x22.py: all numbers in section 5;
* identity_check.py: Proposition 2;
* pair_check.py: the pair heuristic;
* tail_check.py: section 3;
* decomp.py: section 6;
* noise_check.py: section 7;
* tables.py: the tables.
