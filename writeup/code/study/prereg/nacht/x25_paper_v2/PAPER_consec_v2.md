# The Lemke Oliver-Soundararajan heuristic to all orders: a truncated-sieve evaluation, two pre-registered blind tests up to 10^19, and its second-order structure

Version 2, 2026-12-18. Programme agents X20 (model, round 1), X21 (round 2), X22 (literature, refereeing, version 1), X24 (second-order theory, character bug), X25 (this version: corrections, regenerated numbers, theory added). Version 1 is x22_consec_paper/PAPER_consec.md and is left unchanged. Status: conjectural model, tested numerically. Nothing here is proved beyond the finite identities of sections 2 and 6.1. Claims still to be checked are marked [check]. Every number changed from version 1 is listed in Appendix A and its derivation in CHECKS_x25.md.

## Plain-language summary

**The phenomenon.** Primes larger than 5 end in 1, 3, 7 or 9. If the last digits of consecutive primes were independent, a prime ending in 1 would be followed by another prime ending in 1 a quarter of the time. In 2016 Lemke Oliver and Soundararajan (LOS) showed that this happens much less often, and that the same "repulsion" between equal residues holds for every modulus q. They explained it with the Hardy-Littlewood prime k-tuple conjecture. To get a usable formula they kept only the simplest (two-point) correlations between primes and discarded the rest. The resulting "first-order law" (here LOS1) is right in direction and size, but it leaves an error that shrinks only very slowly as the numbers grow.

**What we did.** The full LOS calculation, with nothing discarded, is exactly the expected outcome of a simple random model of the primes that goes back to Granville (1995). In that model one first removes all multiples of the primes up to some bound z, and then declares each remaining number "prime" by an independent coin flip with the right probability. Such a model can be computed exactly on a computer, which gives LOS's heuristic to all orders at once. We added a correction for the primes above z and called the result HLc. It contains no constant fitted to prime data.

**The tests.** We wrote the predictions down and hashed them before counting any primes in the test ranges. Then we counted about 10^9 to 2.4·10^9 consecutive prime pairs in each of eight windows between 10^13 and 10^19, for moduli 3, 4, 5, 7, 8, 9, 11 and 16. In the second round, near 10^18 and 10^19, HLc agreed with the counts to within the expected statistical noise. Its errors were between 4·10^-6 and 2.3·10^-4, which is 53 to 1004 times smaller than the error of the first-order law. Example: at 10^19 the share of consecutive primes with the same last digit is 0.21309; HLc predicted 0.21311, the first-order law 0.21565, and independence would give 0.25.

**A correction to version 1.** Our program for the first-order constants used wrong Dirichlet characters for the moduli 7 and 16. For q = 16 this does not change the constants that enter the law. For q = 7 it does, by up to 3.9 in the constant c2. Version 1 therefore wrongly reported that the published LOS law gets the sign of the bias wrong in 8 of 36 cells mod 7. With the correct constants it has no sign errors mod 7. One registered rule of round 1 (R2, "LOS1 has the right sign in at least 90% of cells") failed only because of this bug. It stays recorded as FAIL, because verdicts are kept as registered. The tests of HLc itself do not use these characters and are unaffected. We checked the corrected constants independently with direct sums of the singular series.

**New theory.** Expanding HLc one order beyond LOS gives a closed form for the coefficient of (loglog x/log x)^2: it is exactly 3/4 of the leading LOS coefficient c1. This rests on a constant 3/8 in the growth of sums of three-point singular series. We identified the 3/8 numerically and it passed a registered numerical test, but it is not proved, and one secondary part of that test failed. The same expansion shows that no formula truncated at second order can match the data in this range better than about 7·10^-4, while the measured errors of HLc are down to 4·10^-6. In this range one needs the all-orders model; an asymptotic formula cannot replace it.

**What is not claimed.** Nothing about primes is proved here. HLc rests on the unproved Hardy-Littlewood conjecture. The agreement is numerical evidence for that heuristic between 10^13 and 10^19. The idea that sieved random models reproduce LOS was already stated informally by Tao in 2017. The remaining open points are listed in section 9.

## Abstract
Lemke Oliver and Soundararajan (LOS) explained the bias against equal residues of consecutive primes with a Hardy-Littlewood (HL) heuristic. They kept the singular-series terms on at most two points and stated the resulting first-order law, delta(a,b) ~ c1 loglog x/log x + c2/log x. They noted non-oscillating lower-order terms of size about (loglog x/log x)^2 that they did not explain.

We observe that the full inclusion-exclusion of the LOS heuristic, with the singular series truncated at primes up to z, is exactly the expected count of consecutive pairs in Granville's truncated-sieve random model. This makes the heuristic computable to all orders, by a linear recursion over a period or a long stretch. We add the primes above z back at pair level (and, post hoc, at second order).

Two pre-registered blind rounds test the resulting parameter-free prediction ("HLc"):
* Round 1 (z = 23): five windows of length 4e10 at 10^13 to 10^17, moduli 3, 4, 5, 7, 8. RMS error 1.0e-4 to 6e-4, which is 19 to 78 times smaller than the first-order law.
* Round 2 (z = 113, tolerances frozen from round 1): windows of length 1e11 at 10^18, 4·10^18 and 10^19, adding fresh moduli 9, 11, 16. RMS error 4e-6 to 2.3e-4, about 0.1 to 1.3 multinomial standard errors, and 53 to 1004 times smaller than the first-order law.

A block (Ursell) reorganisation of LOS's expansion gives, heuristically, the coefficient of (loglog y/log y)^2 in closed form, d1 = (3/4) c1. It comes entirely from connected three-point singular-series sums, through a constant 3/8 that is numerically identified and passed a registered test but is not proved. The second-order truncation reproduces HLc only up to a third-order residual of about (loglog y/log y)^3, which is 7e-4 at 10^19, two orders of magnitude above HLc's error there. Version 1's first-order constants for q = 7 were wrong (a character bug); corrected, LOS1 has no sign errors mod 7, and the share of its second-order error carried by LOS's own retained terms is 0.50 to 0.58 for q = 7, not about 0.9.

## 1. Introduction and prior work

### 1.1 The bias
For a modulus q and reduced residues a, b, let N(a,b) count consecutive primes (p_n, p_{n+1}) in a window with p_n = a, p_{n+1} = b (mod q). Write delta(a,b) = phi(q)^2 N(a,b)/N - 1. LOS [LOS16] conjectured
delta(a,b) = c1(q;a,b) loglog x/log x + c2(q;a,b)/log x + O((loglog x/log x)^2) (in cumulative form against li(x)),
with c1 = (phi(q)/2)(1/phi(q) - [a = b]) and c2 given by their eq. (2.20) through L-function constants.

Their heuristic (their section 2) expands
1_P(n) 1_P(n+h) prod_{0<t<h, (t+a,q)=1} (1 - 1_P(n+t))
around the conditional density c = q/(phi(q) log y). Under a uniform HL conjecture this gives a sum over A ⊂ {0,h} and T ⊂ [1,h-1] of the modified singular series S_{q,0}(A ∪ T) (their (2.9)-(2.11)). LOS then argue from the Montgomery-Soundararajan [MS04] square-root cancellation that terms with |A|+|T| >= 3 contribute O((loglog x)^2/(log x)^3) to the count, and discard them. They observe in the data non-oscillating lower-order terms that "may play a bigger role in the computable range" [check exact wording].

### 1.2 What was known (full-text check, 2026-12-18; sources in x22_consec_paper/dl/)
* **Wu [Wu19]** (sections 2-4 and appendices read). Wu reorganises (2.11) by |T| and proves, conditionally on an MS-type asymptotic for S_{q,0}, that D_n and D_{>=n} are O_n((loglog y)^n/(log y)^{n/2-1}) (his Theorem 1). He argues that keeping only zero- and two-element sets "may not be accurate enough", and writes down D_1 with the three-element sets included. He computes singular series up to five-element sets with max H <= 150, "prepared for future work numerically integrating ... by truncating at D_5". No numerical comparison of such a truncation is reported. Separately, he fits a term of size (loglog x)^2/(log x)^2 to q = 3 data sampled up to 10^18. Wu therefore already identifies the discarded terms as a candidate source of the lower-order terms. He neither evaluates them nor tests them, and he gives no closed form for the (loglog x)^2/(log x)^2 coefficient.
* **Granville's model** [Gr95], as described by Banks, Ford and Tao [BFT] (introduction) and used by Granville and Lumley [GL] (section "Cramér's heuristic" and "Applying the modified Cramér heuristic"). Integers with a prime factor up to z are discarded and the rest are kept independently with probability 1/(kappa log n). BFT state in prose that this set "satisfies the analog of [the Hardy-Littlewood conjecture] with S(H) replaced by S_A(H)", and GL that it predicts "admissible prime k-tuplets (with k <= z)". The k-point correlation identity used in section 2 is therefore known. Neither paper considers residues of consecutive primes. BFT's own model (random residue classes, z(t) ~ t^{1/e^gamma}) is different and is not used here.
* **Tao's blog** [Tao16], post and all visible comments read.
  * The post explains the bias through a two-point (non-consecutive) relaxation.
  * In the comments, Tao (23 March 2016) computes the bias of a random model on integers ending in 1, 3, 7, 9. A commenter (27 December 2016) repeats this after removing multiples of 2, 3, 5.
  * Tao then replies (28 April 2017) that removing 7, 11, 13, ... gives a sequence of "not-quite-correct predictions" that "do indeed seem ... [to] converge fairly rapidly to the numerical data", and that "this is basically the analysis that Lemke Oliver and Soundararajan actually do", with HL asserting that the sequence converges to the true statistics.
  * This 28 April 2017 comment is the closest prior art we know of: the idea that sieved random models reproduce LOS, with HL as the limit, is informally on record. No exact evaluation or quantitative comparison is given.
  * (A 2018 comment of Tao on the same page that mentions a "modified Cramér model" concerns a different bias, arXiv 1807.00406.)
* **Holt** [Ho16, Ho24] (abstract and body skimmed). A deterministic census of gaps in the cycle of integers coprime to p_k#, compared qualitatively with the LOS data. There is no thinning by 1/log y and no link to the singular series. He argues that the biases are transient.
* **Lichtblau** [Li19]. The chapter itself could not be accessed. His 2016 ACMES abstract and his Wolfram Community post give an elementary exclusion heuristic mod 3 and 7, and mention slides with "some amount of analysis that shows reasonable agreement with observed frequencies". A small-prime sieve computation in the chapter cannot be excluded [check: obtain the chapter].
* **Three-point singular-series sums.** Montgomery and Soundararajan [MS04] give the asymptotics of the k-point sums R_k(h) for even k and show that the odd ones are of smaller order. Kuperberg [Ku] studies the odd moments and their lower-order terms. We have read neither at full-text level for this version, so we do not know whether the constant 3/8 of section 6.3 already appears there [check].
* Other citing work screened by X21 at abstract level (89 papers citing [LOS16]), with nothing equivalent found [check]: Ash-Beltis-Gross-Sinnott (2011), LOS 1709.06168, Kuperberg 2109.03767 and 2301.06095, de la Bretèche 2410.02480, David-Devin-Nam-Schlitt 2105.05048, Garg (IJMTT 2026).

### 1.3 What is new here (to our knowledge [check])
1. The exact statement that LOS's full expansion (2.11), with S_q truncated at z, equals the expected consecutive-pair count of Granville's model (section 2). This is elementary once stated.
2. Its exact numerical evaluation to all orders by a forward recursion, for z up to 113.
3. A pair-level correction for the primes above z, and (post hoc) a second-order one with an error estimate (section 3).
4. Two pre-registered blind tests, at 10^13 to 10^19 and q up to 16, with errors at the level of sampling noise in round 2 (section 5).
5. A heuristic closed form for the (loglog y/log y)^2 coefficient, d1 = (3/4) c1, resting on a numerically identified constant 3/8 (section 6).
6. The observation that a second-order formula cannot reach the accuracy of the data in this range (section 6.4).

## 2. The model and the all-orders identity
Fix q and z such that every prime factor of q is at most z. Let P = prod_{p<=z} p, kappa = prod_{p<=z}(1-1/p) and y the height. Let X_n = 0 if (n,P) > 1. Otherwise X_n is Bernoulli(rho) with rho = 1/(kappa log y), independently over n. Write S_{q,z}(H) = prod_{p<=z, p∤q} (1 - nu_p(H)/p)(1 - 1/p)^{-|H|}, where nu_p(H) is the number of residues of H mod p. Define S_{q,0,z} by inclusion-exclusion as in [LOS16].

**Lemma 1** (correlations; known, cf. the prose of [BFT] introduction and [GL]). Let n be uniform in a full period subject to n = a (mod q), and let (a+h, q) = 1 for all h in H. Then E prod_{h in H} X_{n+h} = c^{|H|} S_{q,z}(H) and E prod_{h in H}(X_{n+h} - c) = c^{|H|} S_{q,0,z}(H), with c = q/(phi(q) log y).

*Proof.* The probability that all n+h are coprime to P, given n = a mod q, is prod_{p<=z, p∤q}(1 - nu_p(H)/p). Also rho prod_{p<=z, p∤q}(1 - 1/p) = c. The second formula follows by expanding the product.

**Proposition 2** (all-orders identity). For each h > 0 with (a+h, q) = 1, the model probability that n and n+h are "prime" and no n+t with 0 < t < h is "prime" (given n = a mod q) equals
sum_{A ⊂ {0,h}} sum_{T ⊂ U_h} (-1)^{|T|} S_{q,0,z}(A ∪ T) c^{2+|T|} (1-c)^{|U_h|-|T|},  with U_h = {0 < t < h : (t+a, q) = 1}.
This is LOS (2.9) in local form with S_{q,0} replaced by S_{q,0,z}. Summed over h = b-a (mod q), it gives the expected density of consecutive pairs (a,b).

*Proof.* Terms with t not coprime to q vanish identically. The rest is LOS's expansion (2.6), a finite algebraic identity, followed by Lemma 1 applied term by term.

Checks and remarks:
* Exact check for q = 3, z = 5, L = 8 and all admissible h <= 19: model and full expansion agree to 3e-17 (x22 identity_check.py).
* The pair truncation alone gives non-zero (even negative) weights to impossible odd gaps, for example -2.3e-3 at h = 13, which the higher-order terms cancel exactly.
* The identity concerns the local form (constant log y in a gap), as in LOS (2.6).
* There is no z = infinity model, since rho > 1 once kappa log y < 1. "LOS to all orders with the full singular series" is used here only as the limit of the corrected z-models in section 3. That is a modelling choice, not a theorem [check whether a cleaner limiting statement exists].

## 3. Primes above z: the tail correction

### 3.1 Pair level (registered)
For p > z the local factor f_p(H) = (1 - nu_p(H)/p)(1 - 1/p)^{-|H|} equals the product of its pair factors up to O(|H|^2/p^2), provided no three elements of H are congruent mod p. The registered predictions therefore use
delta_HLc = delta_SIEVE(z) + delta_PAIR(S_q) - delta_PAIR(S_{q,z}),
where PAIR is LOS's pair-truncated heuristic (terms with |A|+|T| <= 2) evaluated exactly, with exact geometric weights (1-c)^{|U_h|-|T|} and exact two-point singular series (no asymptotics).

This neglects (a) the products and couplings of the tail with the small-prime structure (the second-order blocks of section 6.1 with one factor from p > z), and (b) sets with three or more points congruent modulo some p > z. For m such points the exact factor is 1 + (m-1)/p + O(1/p^2), against 1 + binom(m,2)/p for the product of pair factors, so the product form fails already at order 1/p once the span exceeds 2p.

Empirically, at 10^18 to 10^19 (x22 tail_check.out):
* the tail term is 7e-5 to 2.4e-4 RMS;
* the corrected value moves by 1e-5 to 1e-4 between z = 71 and z = 113, against up to 2e-4 at pair level;
* between z = 23 and z = 113 the pair-level correction cuts the z-dependence by a factor of 3 to 7 for q = 3, 4, 8, 9, 11, 16, by about half for q = 5, and not at all for q = 7 (3.6e-4 in both cases).

### 3.2 Second order (X24, post hoc): HLc2
The tail of the full model is Delta_z[ALL] = ALL(S_inf) - ALL(S_z). By the block expansion of section 6.1 it equals Delta_z[PAIR + WICK + T3] up to terms of third order times the tail. X24 therefore defines
HLc2 = SIEVE(z) + SOE(S_inf) - SOE(S_z),
with SOE the second-order truncation of section 6.2 evaluated with exact local factors for p > z, so that (b) is included exactly (x24 src/soez.c, src/tail2.py).

* z-drift 23 -> 113 (RMS over cells, q = 3, 4, 5, 7, 8, L = 29.9 and 43.7) falls by 2.5 to 11 times against the pair-level tail, including q = 7 (3.5e-4 -> 5.0e-5 at L = 43.7). Drift 71 -> 113 falls by 1.4 to 5.2 times, to 3.7e-6 to 2.3e-5 (3.7e-6 to 1.3e-5 at L = 43.7), the size of the stretch-sampling noise of the sieve.
* Estimate of the three-coincidence error (b), heuristic, for z ≳ H:
  |E_3| ≲ sum_{p>z} (1/p) c^3 sum_{h>2p} e^{-h/H} h^3/(6p^2) ≈ (4/3) gamma^3 e^{-2z/H}/(H^2 log z), gamma = q/phi(q), H ≈ log y.
  With gamma = 1.5 and H = 43 this is about 3e-6 at z = 113, 2e-5 at z = 71 and 3e-4 at z = 23 (re-evaluated in CHECKS_x25.md; at z = 23 < H the formula is outside its stated range and only indicative). It bounds one term, not the whole expansion.
* Against the data (post hoc, not blind): |HLc2 - HLc| = 9e-6 to 6e-5 at z = 113, below the sampling noise. HLc2 has the smaller error for q = 7 in all six windows 1e15 to 1e19 (for example 1.07e-4 against 1.18e-4 at 10^19), but not uniformly for q = 3, 4, 8. None of this is significant.

So at z = 113 the tail is no longer the limiting error; at z = 23 it was a real part of round 1's residual of 2 to 4 sigma.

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
  * **Correction in this version.** X20's routine for Dirichlet characters (x20 src/los.py, characters()) builds the group from generators found greedily and treats each generator's order relative to the subgroup already built as if the generators were independent. This is wrong when a power of a later generator lands in that subgroup without being 1: mod 7 (2 has order 3, then 3 with 3^2 = 2) and mod 16 (3, then 5 with 5^2 = 9). The resulting "characters" are not characters. Consequences:
    * q = 7: S0c(7, v) for v ≠ 0 wrong by up to 0.55, and c2(7; a, b) wrong by up to 3.94. All registered LOS1 values for q = 7 were computed with these constants.
    * q = 16: S0c(16, v) is wrong for odd v (by up to 0.176), but c2(16; a, b) only uses S0c(16, v) with v even (b - a, w and v2 - v1 are all even for odd a, b), whose characters are mod 8 or less and are built correctly. So c2(16) is unchanged (difference exactly 0 in the stored files).
    * q = 3, 4, 5, 8, 9, 11 are unaffected (cyclic groups found with a full generator, or mod 8 where 5^2 = 1).
  * Corrected constants: x24 out/los_constants_fixed.json (explicit characters, generator 3 mod 7). X25 checked them independently by direct smoothed sums sum_{t = v (q)} s(t) e^{-t/H}, s(t) = S_q({0,t}) - 1, at H up to 8000: S0c(7, v) agrees with the corrected values to within 4.1e-4 (and differs from the registered values by up to 0.55), and c2 rebuilt from the direct sums agrees with the corrected c2(7) to 0.003 (with the registered one only to 3.94). The same rebuild reproduces the registered c2 for q = 4, 5, 8, 9, 11, 16 to 1e-4 to 0.016, the size of the O(1/H) remainder times q (CHECKS_x25.md, check_s0c.out, check_c2_all.out).
  * The fixed LOS1 still reproduces every closed form printed in [LOS16]. For q = 3, delta(1,1) = -(log L + log(2 pi/3))/(2L).
  * This is "their constants in local form", not their cumulative statement.

## 5. Two blind rounds
Protocol, both rounds:
* Predictions and rules were hashed and set read-only before any blind window was sieved.
* Windows with a failed gate would have been voided. None failed.
* The error measure is E_X = RMS over all unit cells of (delta_X - delta_data), with sigma_cell = phi(q)/sqrt(N).
* X22 re-derived every number from the stored counts and the registered prediction files, and verified hashes and file times. X25 re-derived them again from the same files (regen.py), replacing only the q = 7 LOS1 values by those from the corrected constants.

Timing:
* Round 1: registered 01:24:53 UTC, windows sieved 01:25-01:32.
* Round 2: registered 01:54:13 UTC, windows sieved 01:54-02:11.

Round 2's tolerances and its choice z = 113 used round 1's (then known) data. Only round 2's heights and its moduli 9, 11, 16 are blind for it.

**About LOS1 in the tables.** LOS1 is a comparator, not the tested model. The registered prediction files contain LOS1 for q = 7 computed with the wrong constants. The tables below show LOS1 with the corrected constants (marked *). The registered values and every changed number are in Appendix A. Rules are evaluated as registered.

### 5.1 Round 1 (z = 23; windows [X, X + 4e10))
| window | L | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_HLc | E_HLc/sigma | E_LOS1/E_HLc |
|---|---|---|---|---|---|---|---|---|---|
| 1e13 | 29.94 | 3 | 1.336e+09 | 5.5e-05 | 8.01e-03 | 3.24e-03 | 1.63e-04 | 3.0 | 49 |
| 1e13 | 29.94 | 4 | 1.336e+09 | 5.5e-05 | 7.63e-03 | 3.04e-03 | 9.75e-05 | 1.8 | 78 |
| 1e13 | 29.94 | 5 | 1.336e+09 | 1.1e-04 | 1.33e-02 | 8.65e-03 | 4.99e-04 | 4.6 | 27 |
| 1e13 | 29.94 | 7 | 1.336e+09 | 1.6e-04 | 1.47e-02* | 1.12e-02 | 5.93e-04 | 3.6 | 25* |
| 1e13 | 29.94 | 8 | 1.336e+09 | 1.1e-04 | 9.76e-03 | 3.24e-03 | 2.35e-04 | 2.2 | 41 |
| 1e14 | 32.24 | 3 | 1.241e+09 | 5.7e-05 | 7.12e-03 | 2.93e-03 | 1.50e-04 | 2.6 | 48 |
| 1e14 | 32.24 | 4 | 1.241e+09 | 5.7e-05 | 6.81e-03 | 2.74e-03 | 1.34e-04 | 2.4 | 51 |
| 1e14 | 32.24 | 5 | 1.241e+09 | 1.1e-04 | 1.17e-02 | 7.68e-03 | 3.78e-04 | 3.3 | 31 |
| 1e14 | 32.24 | 7 | 1.241e+09 | 1.7e-04 | 1.29e-02* | 9.63e-03 | 5.38e-04 | 3.2 | 24* |
| 1e14 | 32.24 | 8 | 1.241e+09 | 1.1e-04 | 8.74e-03 | 2.94e-03 | 2.39e-04 | 2.1 | 37 |
| 1e15 | 34.54 | 3 | 1.158e+09 | 5.9e-05 | 6.35e-03 | 2.64e-03 | 1.14e-04 | 1.9 | 56 |
| 1e15 | 34.54 | 4 | 1.158e+09 | 5.9e-05 | 6.09e-03 | 2.45e-03 | 1.31e-04 | 2.2 | 47 |
| 1e15 | 34.54 | 5 | 1.158e+09 | 1.2e-04 | 1.03e-02 | 6.84e-03 | 3.49e-04 | 3.0 | 29 |
| 1e15 | 34.54 | 7 | 1.158e+09 | 1.8e-04 | 1.14e-02* | 8.40e-03 | 5.69e-04 | 3.2 | 20* |
| 1e15 | 34.54 | 8 | 1.158e+09 | 1.2e-04 | 7.88e-03 | 2.63e-03 | 2.85e-04 | 2.4 | 28 |
| 1e16 | 36.84 | 3 | 1.086e+09 | 6.1e-05 | 5.76e-03 | 2.46e-03 | 1.57e-04 | 2.6 | 37 |
| 1e16 | 36.84 | 4 | 1.086e+09 | 6.1e-05 | 5.53e-03 | 2.25e-03 | 1.72e-04 | 2.8 | 32 |
| 1e16 | 36.84 | 5 | 1.086e+09 | 1.2e-04 | 9.18e-03 | 6.15e-03 | 3.11e-04 | 2.6 | 30 |
| 1e16 | 36.84 | 7 | 1.086e+09 | 1.8e-04 | 1.01e-02* | 7.39e-03 | 5.24e-04 | 2.9 | 19* |
| 1e16 | 36.84 | 8 | 1.086e+09 | 1.2e-04 | 7.16e-03 | 2.44e-03 | 2.70e-04 | 2.2 | 26 |
| 1e17 | 39.14 | 3 | 1.022e+09 | 6.3e-05 | 5.23e-03 | 2.26e-03 | 1.55e-04 | 2.5 | 34 |
| 1e17 | 39.14 | 4 | 1.022e+09 | 6.3e-05 | 5.00e-03 | 2.02e-03 | 1.52e-04 | 2.4 | 33 |
| 1e17 | 39.14 | 5 | 1.022e+09 | 1.3e-04 | 8.20e-03 | 5.54e-03 | 3.28e-04 | 2.6 | 25 |
| 1e17 | 39.14 | 7 | 1.022e+09 | 1.9e-04 | 9.10e-03* | 6.63e-03 | 4.67e-04 | 2.5 | 19* |
| 1e17 | 39.14 | 8 | 1.022e+09 | 1.3e-04 | 6.50e-03 | 2.20e-03 | 2.29e-04 | 1.8 | 28 |

Over all 25 cases:
* E_LOS1/E_HLc = 19 to 78 (version 1: 25 to 119; the old maximum and the new minimum are both q = 7 cases);
* E_PAIRinf/E_HLc = 9.0 to 31;
* E_HLc/sigma = 1.8 to 4.6.

**Registered verdicts (unchanged).** R1 PASS, R2 FAIL, R3 PASS, R4 PASS (25/25), R5 PASS (25/25), R6 PASS (25/25), R7 PASS (15/15), R8 (exploratory) PASS.

**R2 and its cause.** R2 required every diagonal cell to be negative and at least 90% of the 380 cells to have the LOS1 sign. With the registered (buggy) q = 7 constants the agreement was 340/380 = 89.5%, so R2 failed, and it stays FAIL as registered. The cause was the character bug: re-evaluated post hoc with the corrected constants, LOS1 has the data's sign in 380/380 cells, and all 8 failing cells per window were q = 7 cells. Example, 10^13, cell (4,1) mod 7: data +0.0908, HLc +0.0913, registered LOS1 -0.0213, corrected LOS1 +0.0842. The other ratio rule against LOS1, R5 (E_HLc < E_LOS1/10), still holds with the corrected constants in 25/25 cases (minimum ratio 19, at 10^16 and 10^17 for q = 7). R3 (diagonal mean of the data below that of LOS1) is unchanged by the correction, because the corrected and registered q = 7 constants have the same diagonal mean.

The residual of consistent sign (data slightly more biased on the diagonal than HLc) was registered in advance as exploratory rule R8 and passed. A post hoc z = 71 evaluation reduced it to 0.5 to 1.8 sigma; with the z = 113 sieve (post hoc, x24 hlc2_data.py) E_HLc at 10^15 to 10^17 is 6e-6 to 1.8e-4.

Triples (uncorrected z = 23 sieve, q = 3, 4, 5 only, unaffected by the bug) beat the first-order triple law by 2.7 to 15 times, but were off by about 30 sigma for q = 3. This is z-truncation.

### 5.2 Round 2 (z = 113; windows [X, X + 1e11))
| window | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_HLc | E_HLc/sigma | E_LOS1/E_HLc |
|---|---|---|---|---|---|---|---|---|
| 1e18 | 3 | 2.413e+09 | 4.1e-05 | 4.74e-03 | 2.06e-03 | 5.96e-06 | 0.15 | 796 |
| 1e18 | 4 | 2.413e+09 | 4.1e-05 | 4.54e-03 | 1.84e-03 | 3.61e-05 | 0.89 | 126 |
| 1e18 | 5 | 2.413e+09 | 8.1e-05 | 7.38e-03 | 5.00e-03 | 7.47e-05 | 0.92 | 99 |
| 1e18 | 7 | 2.413e+09 | 1.2e-04 | 8.24e-03* | 5.93e-03 | 1.56e-04 | 1.28 | 53* |
| 1e18 | 8 | 2.413e+09 | 8.1e-05 | 5.94e-03 | 2.00e-03 | 6.48e-05 | 0.80 | 92 |
| 1e18 | 9 | 2.413e+09 | 1.2e-04 | 1.17e-02 | 5.42e-03 | 1.10e-04 | 0.90 | 106 |
| 1e18 | 11 | 2.413e+09 | 2.0e-04 | 2.86e-02 | 1.07e-02 | 2.11e-04 | 1.04 | 136 |
| 1e18 | 16 | 2.413e+09 | 1.6e-04 | 1.83e-02 | 3.06e-03 | 1.71e-04 | 1.05 | 107 |
| 4e18 | 3 | 2.335e+09 | 4.1e-05 | 4.50e-03 | 1.98e-03 | 6.75e-06 | 0.16 | 668 |
| 4e18 | 4 | 2.335e+09 | 4.1e-05 | 4.27e-03 | 1.70e-03 | 2.61e-05 | 0.63 | 164 |
| 4e18 | 5 | 2.335e+09 | 8.3e-05 | 7.00e-03 | 4.80e-03 | 7.54e-05 | 0.91 | 93 |
| 4e18 | 7 | 2.335e+09 | 1.2e-04 | 7.73e-03* | 5.56e-03 | 1.17e-04 | 0.94 | 66* |
| 4e18 | 8 | 2.335e+09 | 8.3e-05 | 5.62e-03 | 1.85e-03 | 6.56e-05 | 0.79 | 86 |
| 4e18 | 9 | 2.335e+09 | 1.2e-04 | 1.10e-02 | 5.11e-03 | 1.20e-04 | 0.97 | 92 |
| 4e18 | 11 | 2.335e+09 | 2.1e-04 | 2.70e-02 | 1.00e-02 | 2.25e-04 | 1.09 | 120 |
| 4e18 | 16 | 2.335e+09 | 1.7e-04 | 1.71e-02 | 2.89e-03 | 1.62e-04 | 0.98 | 105 |
| 1e19 | 3 | 2.286e+09 | 4.2e-05 | 4.35e-03 | 1.92e-03 | 4.69e-06 | 0.11 | 927 |
| 1e19 | 4 | 2.286e+09 | 4.2e-05 | 4.14e-03 | 1.66e-03 | 4.12e-06 | 0.10 | 1004 |
| 1e19 | 5 | 2.286e+09 | 8.4e-05 | 6.78e-03 | 4.66e-03 | 8.07e-05 | 0.96 | 84 |
| 1e19 | 7 | 2.286e+09 | 1.3e-04 | 7.50e-03* | 5.38e-03 | 1.18e-04 | 0.94 | 63* |
| 1e19 | 8 | 2.286e+09 | 8.4e-05 | 5.44e-03 | 1.81e-03 | 4.21e-05 | 0.50 | 129 |
| 1e19 | 9 | 2.286e+09 | 1.3e-04 | 1.06e-02 | 4.87e-03 | 1.39e-04 | 1.11 | 76 |
| 1e19 | 11 | 2.286e+09 | 2.1e-04 | 2.61e-02 | 9.64e-03 | 1.81e-04 | 0.87 | 144 |
| 1e19 | 16 | 2.286e+09 | 1.7e-04 | 1.64e-02 | 2.78e-03 | 1.54e-04 | 0.92 | 106 |

Over all 24 cases:
* E_LOS1/E_HLc = 53 to 1004 (version 1: 76 to 1004);
* E_PAIRinf/E_HLc = 18 to 409;
* E_HLc < E_SIEVE113 in 24/24 (x22 tables.out).

All nine registered rules passed (S1, S2, S2s, S3, S4, S5, S6, S7, S8), including the fresh moduli 9, 11 and 16 (9/9). S3 (E_HLc < E_LOS1/10) also holds with the corrected q = 7 constants (ratios 53 to 66).

**Exploratory LOS1 sign counts.** X21 registered the number of cells where LOS1 would have the wrong sign, predicted from the sign of HLc: 8/36 for q = 7, 6, 6, 4 of 100 for q = 11, 8/64 for q = 16. The observed counts matched in every window. For q = 7 this match carries no information about the primes, since prediction and observation used the same buggy LOS1. With the corrected constants both the HLc-based prediction and the observation are 0/36. The q = 11 and q = 16 counts are unchanged and genuine.

Triples (q = 3, 4, 5, unaffected) used the tail-corrected model TC: the z = 113 sieve times a renormalised pair-level tail factor. Results:
* E_TC = 9.6e-6 to 1.7e-4, which is 0.16 to 1.04 sigma;
* uncorrected E_TS113 = 9.2e-5 to 2.8e-4;
* first-order law 6.4e-3 to 1.7e-2.

### 5.3 Equal last digits
Share of consecutive primes (both coprime to 10) with the same last digit; under the null it would be 0.25. These come from the q = 5 tables and are unaffected by the correction.

| window | data | HLc | LOS1 | PAIRinf |
|---|---|---|---|---|
| 1e13 | 0.19971 | 0.19984 | 0.20456 | 0.20284 |
| 1e15 | 0.20526 | 0.20535 | 0.20906 | 0.20775 |
| 1e17 | 0.20960 | 0.20969 | 0.21268 | 0.21165 |
| 1e18 | 0.21146 | 0.21145 | 0.21424 | 0.21331 |
| 4e18 | 0.21246 | 0.21247 | 0.21510 | 0.21424 |
| 1e19 | 0.21309 | 0.21311 | 0.21565 | 0.21482 |

## 6. Second-order structure of HLc (X24; heuristic unless called an identity)
Notation: gamma = q/phi, L = log y, c = gamma/L, H = -gamma/log(1-c) = L - gamma/2 + O(1/L), Lam = log H, LL = log L, s(t) = S_{q,0}({0,t}).

### 6.1 Block reorganisation (identity)
Define Ursell functions u(B) by S_q(X) = sum over set partitions pi of X of prod_{B in pi} u(B), u({x}) = 1. Then u({x,y}) = s(|x-y|), u({x,y,z}) = S_{q,0}({x,y,z}), and S_{q,0}(X) is the sum over partitions of X without singletons. Inserting this into LOS (2.11) gives, for every h, a finite sum over partitions of A ∪ T into blocks of size >= 2. The blocks of one partition are disjoint, so no point is shared between two u's. This is an identity, and with S truncated at z it is again exactly the model expectation of Proposition 2.

**Power counting** (heuristic). Assume that a connected k-point sum with one point fixed and cutoff H grows like (log H)^{k-1} (checked for k = 2 by LOS's Proposition 2.1 and for k = 3 numerically, section 6.3). Then a partition contributes at relative order (log H/H)^{#points - #blocks}. First order: one 2-block. Second order: two disjoint 2-blocks ("WICK") or one connected 3-block ("T3"). Third order: three 2-blocks, a 2-block with a 3-block, a connected 4-block, and so on. This is consistent with Wu's bound [Wu19, Theorem 1], which counts by |T| rather than by blocks.

### 6.2 The second-order truncation SOE
SOE = PAIR + WICK + T3, evaluated exactly per gap h with the exact S_q (x24 src/soe.c). Its PAIR part reproduces X20/X21's PAIRinf to 2e-8, and its z-truncated variant reproduces pair_z113 to 1e-9. Against the stored exact model values HLc113 (not data), RMS over cells:

| q | L | E(LOS1, fixed) | E(PAIRinf) | E(PAIR + WICK) | E(SOE) | (Lam/H)^3 |
|---|---|---|---|---|---|---|
| 3 | 29.94 | 7.98e-3 | 3.21e-3 | 1.82e-3 | 1.63e-3 | 1.5e-3 |
| 3 | 43.75 | 4.34e-3 | 1.91e-3 | 1.36e-3 | 7.17e-4 | 6.7e-4 |
| 4 | 29.94 | 7.66e-3 | 3.07e-3 | 3.58e-3 | 4.5e-6 | 1.6e-3 |
| 4 | 43.75 | 4.14e-3 | 1.66e-3 | 1.95e-3 | 5.8e-7 | 6.8e-4 |
| 5 | 29.94 | 1.33e-2 | 8.65e-3 | 8.75e-3 | 9.4e-4 | 1.5e-3 |
| 5 | 43.75 | 6.73e-3 | 4.61e-3 | 4.80e-3 | 4.3e-4 | 6.6e-4 |
| 7 | 29.94 | 1.47e-2 | 1.13e-2 | 1.03e-2 | 1.43e-3 | 1.5e-3 |
| 7 | 43.75 | 7.46e-3 | 5.39e-3 | 5.15e-3 | 5.7e-4 | 6.6e-4 |
| 8 | 29.94 | 9.79e-3 | 3.29e-3 | 3.71e-3 | 3.3e-4 | 1.6e-3 |
| 8 | 43.75 | 5.45e-3 | 1.81e-3 | 2.08e-3 | 1.5e-4 | 6.8e-4 |

Between L = 29.94 and 43.75 the SOE residual falls by 2.2 to 2.5 times for q = 3, 5, 7, 8, as (Lam/H)^3 does (2.3 times; (Lam/H)^2 falls 1.7 times). This supports the power counting. For q = 4 the third-order terms nearly vanish; we have no explanation. T3 alone is large (RMS 2e-3 to 1e-2) and partly cancels WICK. Cluster-resummed (exponentiated) variants have the right second-order content but a worse third order.

### 6.3 The coefficient of (loglog y/log y)^2
Write the local expansion as
delta(a,b) = c1 (LL/L) + d1 (LL/L)^2 + c2/L + (d2 LL + d3)/L^2 + O((LL/L)^3).

**Pair terms give zero.** At the level of leading logarithms, PAIR and PAIR + WICK both reduce to the same expression linear in x = -kappa P0 ~ Lam/(2H): the x^2 contributions from xy, xz + yz and z^2/2 cancel exactly. So LOS's retained terms, linear and as products, contribute nothing to d1 (THEORY_x24 4.1). A free fit at q = 4, L = 50 to 250, gives Lam^2 coefficients +0.004 (PAIR) and +0.007 (PAIR + WICK), against 0.

**Connected three-point terms.** Each T3 type reduces, after summing over h, to an anchored smooth three-point sum
U_{w1,w2}(H) = sum_{0<t1<t2, t_i = w_i (q)} u3(0,t1,t2) e^{-t2/H} = A_{w1w2} Lam^2 + B_{w1w2} Lam + C_{w1w2} + o(1).
X24 identified numerically (fits on H in [15, 270]) that
A_{0,0} = (3/8) theta_q^2, theta_q = prod_{p|q}(1 - 1/p), and A_{w1w2} = 0 for every other admissible class pair.
For the full singular series (q = 1) this says that the anchored sum grows like (3/8) log^2 H; summed over unordered triples in [1, h] this is (3/8) h log^2 h, and over ordered triples (the convention of R_3 in [MS04]) 6 times that, (9/4) h log^2 h (the conversion is elementary; X24 wrote "R_3(h) ~ (3/8) h log^2 h" without fixing the convention [check against MS04 and Ku]).

Assembling the four T3 types with gamma^2 A_{0,0} = 3/8 gives delta_T3 = (3/8)(1 - phi [a = b]) Lam^2/H^2 + O(Lam/H^2), hence

**d1(q; a, b) = (3/4) c1(q; a, b) = (3/8)(1 - phi(q) [a = b]),**

that is, delta = c1 (LL/L)(1 + (3/4) LL/L) + c2/L + O(LL/L^2). The same value holds in the variables (Lam, H). Since averaging a local density against the prime density changes it only at relative order 1/L, the cumulative form of LOS has the same d1 and differs from the local form from d2 on (elementary remark of X25 [check in detail]).

Values: d1 = -0.375 / +0.375 (diagonal / off-diagonal) for q = 3, 4; -1.125 / +0.375 for q = 5, 8, 10; -1.875 / +0.375 for q = 7.

**Status of d1.** Heuristic and conditional on (i) the uniform HL conjecture, (ii) the block power counting (supported by section 6.2), (iii) A_{0,0} = (3/8) theta_q^2, and (iv) the vanishing of the off-class log^2 coefficients. Item (iii) is numerically identified, not proved. Item (iv) is a heuristic (a log^2 needs two nested scale separations, each needing a pair logarithm, which only the class 0 mod q has) and is numerically clean only for even Q.

**Registered test R-A** (pure arithmetic on explicit singular-series sums, no prime data; registered 03:02:59 UTC before the runs on Q = 3, 5, 6; X25 verified the hashes and that the outputs are dated 03:03:04 to 03:03:13):

| rule | prediction | result | verdict |
|---|---|---|---|
| R-A1 | Q = 3: A_00 = 1/6 ± 4% | 0.17293 (+3.8%) | PASS |
| R-A2 | Q = 5: A_00 = 0.24 ± 4% | 0.23988 (-0.05%) | PASS |
| R-A3 | Q = 6: A_00 = 1/24 ± 6% | 0.04331 (+3.9%) | PASS |
| R-A4 (secondary) | off-class \|A\| < 0.35 A_00 for Q = 3 and 5 | Q = 3: max 0.26 A_00; Q = 5: up to 1.07 A_00 (class (3,1): -0.256) | FAIL |

The main claim passes. Two of the three passes lie near the edge of their bands (+3.8% and +3.9%), and Q = 1, 2, 4 (used for the identification, 0.4% to 2.6% high) show the same upward tendency, which is consistent with a slowly decaying fit bias at H <= 270 but is not proof of it. The R-A4 failure means one of two things. Either the Q = 5 off-class fits are unstable at H <= 270 (residuals up to 2e-2, large B and C), or the off-class log^2 coefficients do not vanish for odd Q. In the second case d1 for q = 5 (and possibly other odd q) would change off the diagonal; the diagonal value, which comes from the class (0,0), would stand. A cheap decisive test is the same fit at N = 40000 (H up to about 1000), pure arithmetic, not yet done [check].

A direct free fit of the T3 part over L in [50, 280] gives Lam^2 coefficients -0.35 for q = 4 (predicted -0.375) and -0.27 for q = 3; for q = 5, 7, 8 the free fits scatter by factors 2 to 3 and neither confirm nor refute d1.

**d1 against the data (post hoc, X25).** Adding d1 (LL/L)^2 to the corrected LOS1 changes the error against the blind data by

| q | windows | E_LOS1 / E_(LOS1 + d1 term) |
|---|---|---|
| 3 | 8 | 2.52 to 2.80 |
| 4 | 8 | 2.73 to 3.09 |
| 5 | 8 | 1.71 to 1.96 |
| 7 | 8 | 1.18 to 1.20 |
| 8 | 8 | 2.25 to 2.63 |
| 9 | 3 | 1.08 to 1.09 |
| 11 | 3 | 0.99 |
| 16 | 3 | 1.03 |

For q <= 8 this matches X24's comparison against the model (1.2 to 3 times). For q = 9, 11, 16 the d1 term makes almost no difference at these heights. This is not evidence against d1: the d2 and d3 terms are of the same order and unknown, and for these moduli LOS1's error is dominated by pair-level terms (section 7: pair-level share 0.63 to 0.99), which contribute to d2 and d3 but not to d1. But it means that d1 alone is not a useful practical correction for larger q.

### 6.4 Why the all-orders model is needed
The SOE residual against HLc scales like (LL/L)^3, about 1.5e-3 at 10^13 and 7e-4 at 10^19 for q = 3, 5, 7, 8. Even a perfect second-order formula (with the unknown d2, d3) can therefore not reproduce HLc, and so the data, better than about (LL/L)^3 in this range, while HLc's measured errors are 4e-6 to 2.3e-4 at 10^18 to 10^19. The expansion explains the structure of the lower-order terms; it does not replace the all-orders evaluation at computable heights.

### 6.5 d2 and d3 (not obtained)
Their composition is known (THEORY_x24 5): closed-form pair contributions via the exact pair representation, Wick cross terms, and the B and C coefficients of the anchored three-point sums. Numerical extraction from SOE at L = 50 to 280 is ill-conditioned (only the combination along d3 ≈ -7.5 d2 is constrained; for q = 3, (1,1), d2 = -0.75 or +1.40 and d3 = +0.2 or -16 depending on the fit design). Moreover the 1/L^2 term inherits the remainder of LOS's smoothed pair sums, which numerically does not settle to a constant (H times the remainder wanders between -3.6 and +3.9 for H in [250, 4000]; the LOS Dirichlet series has a natural boundary at Re s = -1). So d3 is defined only up to a regularisation. We report no values. Version 1's ill-conditioned three-term interpolation gave +0.35 for the (LL/L)^2 coefficient of q = 3, (1,1); the derived value is -0.375. That fit also put large compensating values on the other two terms, so it does not contradict d1.

## 7. What explains the lower-order terms of the first-order law
The shift from LOS1 to HLc (which tracks the data to 1e-4 or better) can be split into
* **(i) PAIRinf - LOS1**: LOS's retained terms (|A|+|T| <= 2) evaluated exactly. LOS1 keeps only the first two terms of their asymptotic expansion; in their simplifications (2.17)-(2.19) and their Proposition 2.1 they drop terms of relative size loglog y/log y in D, as well as the oscillating Z_{q,v}(H) and O(H^{-1+eps}) terms;
* **(ii) HLc - PAIRinf**: the terms with |A|+|T| >= 3 (plus the tail above z).

Projecting (i) onto the total shift, with the corrected q = 7 constants, all eight blind windows, registered predictions:

| q | 3 | 4 | 5 | 7 | 8 | 9 | 11 | 16 |
|---|---|---|---|---|---|---|---|---|
| share of (i) | 0.56-0.61 | 0.60-0.61 | 0.33-0.38 | 0.50-0.58 | 0.74-0.78 | 0.63 | 0.77 | 0.99 |

(Version 1 had 0.88-0.91 for q = 7, from the buggy constants. With X24's z = 113 model in place of the registered z = 23 one at 10^15 to 10^17, q = 7 gives 0.55-0.58.)

Example: at 10^15, q = 3, cell (1,1): LOS1 -0.06198, PAIRinf -0.06569, HLc -0.06821, data -0.06833. Of the -0.00623 shift, 60% is pair-level and 40% comes from three or more points.

**This split is not canonical.** It depends on the formulation. Computing q = 3 in the lifted formulation Q = 6 (parity in the baseline instead of in the singular series) makes the pair truncation miss HLc by 2.7e-4 instead of 1.9e-3 at 10^19; similar gains hold for 5 via 10, 7 via 14 and 8 via 24 (THEORY_x24 3.3). The full sums are identical in every formulation; only the truncations differ. The formulation-free statements are the asymptotic coefficients: the pair terms carry c1 and c2 and contribute exactly 0 to d1, which comes entirely from connected three-point terms (section 6.3).

What remains true in any formulation: the terms with three or more points that LOS discard are needed (without them PAIRinf misses by 18 to 409 times E_HLc in round 2), and they are not the whole second-order effect.

**Sign errors of LOS1.** With correct constants LOS1 has the data's sign in every cell for q = 3, 4, 5, 7, 8, 9 in all windows. The remaining sign errors are 6, 6 and 4 of 100 cells for q = 11 and 8 of 64 for q = 16 at 10^18, 4·10^18 and 10^19. PAIRinf removes all of them except 2 cells of q = 11 at 10^19, and HLc has no sign errors at all. These are therefore an artefact of truncating the pair-level asymptotic expansion at order 1/log y. The q = 7 sign errors reported in version 1 (8 of 36 in every window) were an artefact of our code, not of the LOS formula.

## 8. Limitations
* **Heuristic status.** HLc rests on a uniform Hardy-Littlewood conjecture for all k (through the model's truncated singular series) and on a tail approximation that is estimated, not bounded rigorously. The agreement is numerical evidence for the heuristic in this range, not a proof of anything. The second-order results of section 6 are heuristic as stated there.
* **Local form.** All predictions are local (density at the window midpoint). LOS's conjecture is cumulative, and the two forms differ at second order (from d2 on). Our LOS1 is their constants in local form.
* **Model choices fitted on data.** The tolerances and model choices of round 2 (z = 113, the tail-corrected triples) were tuned on round 1's data. Round 1's tolerances were tuned on the known range 10^8 to 10^12. HLc2, the z = 113 evaluation at round 1's heights, and the d1 comparison are post hoc.
* **Comparator bug.** The registered LOS1 values for q = 7 were wrong in both rounds. This affected one registered rule (R2, recorded as FAIL), one exploratory count and several descriptive numbers of version 1; it did not affect any HLc verdict. The bug was in the comparator code, so it is no evidence for or against HLc, but it shows that the registered comparators were not independently checked before registration.
* **Noise model.** The sampling noise model (multinomial sigma_cell) is only roughly checked. Second differences over nine blocks of 10^9 give observed/expected 0.35 to 1.4. Round 2's q = 3, 4 residuals are unusually small: 0.10 to 0.16 sigma in four of six cases (roughly p ~ 0.005 under the multinomial model).
* **z-convergence.** It is shown only empirically (23, 71, 113), now with the second-order tail as a cross-check. The triple tail correction is a Markov-type approximation that X21 did not expect, before the test, to converge.
* **Range of moduli.** Moduli up to 16, heights up to 10^19, windows of 4e10 to 1e11. Larger q needs larger z.
* **Novelty.** The novelty assessment rests on full texts of Wu, Granville-Lumley, Banks-Ford-Tao, LOS and Tao's blog, and on abstracts for the rest.

## 9. Open items [check]
1. Lichtblau's chapter [Li19] was inaccessible; a small-prime sieve computation there cannot be excluded.
2. Granville [Gr95] and Wu's earlier (2018) version were not read; Kuperberg [Ku] and de la Bretèche [dlB] only at abstract level.
3. The true sampling variance of consecutive-pair counts (for example by splitting a window), to replace the multinomial sigma_cell.
4. Closed forms for d2 and d3 (and a regularised definition of d3).
5. A proof of A_{0,0} = (3/8) theta_q^2, and a check of whether this constant (in the R_3 normalisation of [MS04]) already appears in [MS04], [Ku] or [dlB].
6. The off-class log^2 coefficients for odd Q (R-A4 failed for Q = 5): rerun the registered fit at N = 40000.
7. An analytic bound for the tail (section 3), beyond the heuristic estimate of the three-coincidence term.
8. The exact LOS wording on lower-order terms (section 1.1), the venue of [LOS17], page ranges of [Gr95] and [Li19], the year of [GL], titles of [Ku] and [dlB], and [Ga26].
9. The cumulative-form remark of section 6.3 (d1 identical, d2 and d3 differ) should be written out.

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

## Appendix A: numbers changed from version 1
All from the stored counts and the registered prediction files; only LOS1 for q = 7 is recomputed, as c1 LL/L + c2/L at the registered L with the corrected constants (x25 regen.py; registered LOS1 is reproduced exactly, difference 0, by the same formula with the old constants). "Ratio" is E_LOS1/E_HLc with the registered HLc. "Share" is the projected pair-level share of section 7.

| round | window | q | E_LOS1 v1 | E_LOS1 v2 | ratio v1 | ratio v2 | LOS1 wrong-sign cells v1 | v2 | share v1 | share v2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1e13 | 7 | 6.91e-02 | 1.47e-02 | 116.5 | 24.8 | 8/36 | 0/36 | 0.88 | 0.50 |
| 1 | 1e14 | 7 | 6.39e-02 | 1.29e-02 | 118.7 | 23.9 | 8/36 | 0/36 | 0.89 | 0.52 |
| 1 | 1e15 | 7 | 5.95e-02 | 1.14e-02 | 104.7 | 20.0 | 8/36 | 0/36 | 0.90 | 0.54 |
| 1 | 1e16 | 7 | 5.57e-02 | 1.01e-02 | 106.4 | 19.3 | 8/36 | 0/36 | 0.90 | 0.55 |
| 1 | 1e17 | 7 | 5.25e-02 | 9.10e-03 | 112.5 | 19.5 | 8/36 | 0/36 | 0.91 | 0.56 |
| 2 | 1e18 | 7 | 4.96e-02 | 8.24e-03 | 317.7 | 52.8 | 8/36 | 0/36 | 0.91 | 0.57 |
| 2 | 4e18 | 7 | 4.79e-02 | 7.73e-03 | 409.7 | 66.0 | 8/36 | 0/36 | 0.91 | 0.57 |
| 2 | 1e19 | 7 | 4.70e-02 | 7.50e-03 | 396.8 | 63.3 | 8/36 | 0/36 | 0.91 | 0.58 |
| 2 | 1e18 | 16 | 1.83e-02 | 1.83e-02 | 106.9 | 106.9 | 8/64 | 8/64 | 0.99 | 0.99 |
| 2 | 4e18 | 16 | 1.71e-02 | 1.71e-02 | 105.0 | 105.0 | 8/64 | 8/64 | 0.99 | 0.99 |
| 2 | 1e19 | 16 | 1.64e-02 | 1.64e-02 | 106.2 | 106.2 | 8/64 | 8/64 | 0.99 | 0.99 |

Derived statements:

| item | version 1 | version 2 |
|---|---|---|
| round 1 E_LOS1/E_HLc, all 25 cases | 25 to 119 | 19 to 78 |
| round 2 E_LOS1/E_HLc, all 24 cases | 76 to 1004 | 53 to 1004 |
| q = 7 E_LOS1/E_HLc, round 1 / round 2 | 105-119 / 318-410 | 19-25 / 53-66 |
| q = 7 E_LOS1 registered / corrected | | 4.7 to 6.3 times smaller |
| X20 R2 sign agreement (post hoc) | 340/380 = 89.5% | 380/380 (verdict stays FAIL as registered) |
| X20 R5, X21 S3 with corrected constants | 25/25, 24/24 | 25/25, 24/24 |
| X20 R3 | 25/25 | 25/25 (q = 7 diagonal mean of c2 unchanged) |
| X21 exploratory q = 7 sign count, predicted / observed | 8/36 / 8/36 | 0/36 / 0/36 |
| X21 registered separation \|HLc - LOS1\| for q = 7 | 70.8 to 75.1 tol | 11.2 to 12.4 tol |
| pair-level share for q = 7 | 0.88 to 0.91 | 0.50 to 0.58 |
| example 1e13 cell (4,1) mod 7, LOS1 | -0.0213 | +0.0842 (data +0.0908) |
| abstract: PAIRinf "fixes all sign errors of LOS1 for q = 7, 11, 16" | as stated | q = 7 had none; for q = 11, 16 PAIRinf fixes all but 2 cells (q = 11, 10^19) |

Unchanged: everything for q = 3, 4, 5, 8, 9, 11 and all LOS1 numbers for q = 16 (c2(16) is identical, see section 4); every HLc, PAIRinf, SIEVE and triple number; every registered verdict.

**Two numbers in the correction notes (CORRECTION_20261218_q7.md, RESULTS_x24.md) are themselves imprecise.** They give the corrected q = 7 ratio E_LOS1/E_HLc as "60 to 80". Against the registered HLc it is 19 to 25 in round 1 (z = 23) and 53 to 66 in round 2. Against X24's post hoc z = 113 HLc it is 53 to 66 over all six windows 10^15 to 10^19 (65, 57, 55, 53, 66, 63). The conclusion drawn there (R5 and S3 still pass) is correct. Their pair-level share 0.55 to 0.58 for q = 7 refers to the z = 113 model; with the registered round 1 predictions it is 0.50 to 0.56.

## Appendix B: reproducibility
Counts, predictions and code are kept by the original agents:
* /home/bas/tien-experimenten/nacht/x20_consecutive (round 1);
* /home/bas/tien-experimenten/nacht/x21_consec2 (round 2);
* /home/bas/tien-experimenten/nacht/x24_consec_theory (second-order theory, corrected constants, R-A registration).

Referee scripts, /home/bas/tien-experimenten/nacht/x22_consec_paper: check_x22.py (section 5), identity_check.py (Proposition 2), pair_check.py, tail_check.py (section 3.1), decomp.py, noise_check.py, tables.py.

Version 2 scripts, /home/bas/tien-experimenten/nacht/x25_paper_v2 (each runs in under 20 s; see CHECKS_x25.md):
* regen.py: every LOS1-dependent number in sections 5 and 7 and Appendix A, from the counts and registered files with corrected q = 7 constants; also the post hoc d1 comparison (regen.out, regen_rows.json);
* tables_v2.py: the tables of sections 5 and 6.3 and Appendix A (tables_v2.out);
* check_s0c.py, check_c2_all.py: independent direct-sum check of S0c and c2 (check_s0c.out, check_c2_all.out);
* sign_pred.py: the HLc-based sign predictions (sign_pred.out);
* hlc2_rerun.out: X24's hlc2_data.py re-run unchanged (section 3.2 numbers).
