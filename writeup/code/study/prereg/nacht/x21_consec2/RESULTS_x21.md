# X21 results: novelty check and round 2 blind test of the all-orders Hardy-Littlewood prediction (1e18, 4e18, 1e19; q up to 16)

Agent X21, 2026-12-18.
* Registration: REGISTRATION_x21.md, with PREDICTIONS_x21.json, data/pred_table.md and data/registered_files.sha256. Written and set read-only at **01:54:13 UTC**, with no blind data on disk.
* sha256 of the registration is in REGISTRATION_x21.sha256. All registered hashes re-verified OK after the runs.
* Blind data (file mtimes):

| window | MR gate | finished |
|---|---|---|
| [1e18, 1e18+1e11) | 01:54:16 | 01:58:52 |
| [4e18, 4e18+1e11) | 01:58:52 | 02:04:19 |
| [1e19, 1e19+1e11) | 02:04:19 | 02:10:50 |

* Evaluated with the registered src/evaluate21.py, unchanged: data/blind_eval.md and data/blind_eval.json.

## 1. In short
* **Novelty.** Evaluating the LOS heuristic to all orders through a truncated-sieve (Granville-type) random model, plus a pair-level tail correction, was **not found in the literature**.
  * The ingredients are known and must be cited: the model (Granville 1995; Granville-Lumley; Banks-Ford-Tao), and the identity "model correlations = S_z(H)/log^k y" (immediate from Banks-Ford-Tao eq. 1.8).
  * Others had the idea or a neighbouring result, without a quantitative test: Tao (informal blog comment, 2018), Holt (a qualitative deterministic sieve census), and Wu 2019 (planned D3-D5 truncations but never tested them).
* **Round 2 blind test: every registered rule PASSES.**

| rule | what it tests | result |
|---|---|---|
| S1 | null rejected | 24/24 |
| S2 (primary) | HLc within tolerance | 24/24 |
| S2s | noise-level rule | 24/24 |
| S3 | HLc beats LOS1 by 10x | 24/24 |
| S4 | HLc beats PAIRinf by 4x | 24/24 |
| S5 | tail-corrected triples within tolerance | 9/9 |
| S6 | triple tail correction helps | 9/9 |
| S7 | fresh moduli 9, 11, 16 | 9/9 |
| S8 | z = 71 variant | 24/24 |

* **The frozen model** is HLc: sieve z = 113 plus the pair tail. At 1e18 to 1e19 its RMS error is **4.1e-6 to 2.3e-4**, which is 0.10 to 1.19 times the combined statistical and model sigma. LOS first order is worse by a factor of 76 to 1004, and the pair-truncated LOS heuristic by 18 to 409.
* **Share of consecutive primes with the same last digit:**

| window | data | HLc | LOS1 |
|---|---|---|---|
| 1e18 | 0.21146 | 0.21145 | 0.21424 |
| 4e18 | 0.21246 | 0.21247 | 0.21510 |
| 1e19 | 0.21309 | 0.21311 | 0.21565 |

* **LOS1 sign errors.** LOS1 has the wrong sign in exactly the number of cells predicted from HLc, in every window: 8/36 for q = 7, 6, 6 and 4 of 100 for q = 11, 8/64 for q = 16.
* **Triples.** The tail-corrected triple model TC (z = 113) is at noise level: E = 1.0e-5 to 1.7e-4, E/sigma 0.16 to 1.04. X20's uncorrected z = 23 triples were off by about 30 sigma.

## 2. Task 1: novelty check

How the check was done:
* A delegated literature sub-agent pulled the Semantic Scholar list of all 89 papers citing arXiv 1603.03720 and screened every title. It read abstracts, and where possible full text (ar5iv), for the relevant ones. It also read Tao's 2016 blog post with its comments and ran targeted searches for "Cramér-Granville model consecutive primes", "random model consecutive primes bias", and similar.
* I re-fetched the abstracts of Wu 1908.07095, Holt 2405.03540, Granville-Lumley 2009.05000, Banks-Ford-Tao 1908.08613 and the Garg 2026 journal page myself. The other entries below rest on the sub-agent's reading; the level it reached is marked for each.

What is known:
1. **Lemke Oliver and Soundararajan, "Unexpected biases in the distribution of consecutive primes", PNAS 113 (2016), arXiv 1603.03720** (abstract and the relevant sections).
   * They keep only terms with |A|+|T| <= 2 and discard the rest as O(x(loglog x)^2/(log x)^3).
   * They note "non-oscillating lower order terms of size (loglog x/log x)^2" that they hope to understand in future work.
   * No sieve or Cramér-type model appears, and their data go to 10^12.
2. **Lemke Oliver and Soundararajan, "The distribution of consecutive prime biases and sums of sawtooth random variables", arXiv 1709.06168** (abstract only). Studies the secondary term of the original conjecture. It does not add higher-order terms.
3. **D. Wu, "Nonuniform distributions of residues of prime sequences in prime moduli", arXiv 1908.07095 (2019)** (abstract read by me; sections read by the sub-agent). The closest prior work on the "all orders" side.
   * Treats the inclusion-exclusion terms D_n for general n. It argues, conditionally, that truncating early may be inaccurate.
   * Computes singular series for sets of up to 5 elements and plans a D5 truncation, but reports no tested D3-D5 predictions.
   * Data for q = 3 only, up to 10^18, sampled as 10^8 primes after each X (precision about 1e-4).
   * Fits a (log2 x)^2/(log x)^2 term by curve fitting. No sieve model.
4. **F. B. Holt, "On the last digits of consecutive primes", arXiv 1604.02443 (2016)** and **"Expected biases in the distribution of consecutive primes", arXiv 2405.03540 (2024)** (abstract of the second read by me). The closest prior work on the "sieve" side.
   * A deterministic gap census in the cycle of numbers coprime to p_k#, with p_k near sqrt(x).
   * No thinning by 1/(log y prod(1-1/p)), and no link to the singular series or the inclusion-exclusion.
   * Agreement is qualitative only: base 3 model 1.586 vs data 1.6045.
   * Holt argues the biases are "totally expected" and ultimately transient.
5. **D. Garg, "Measuring the second-order constants of the Lemke Oliver-Soundararajan bias across prime moduli", IJMTT 72(10):125-134 (30 Oct 2026)** (journal page read by me).
   * Fits the second constant directly for moduli 3 to 19 with data to about 10^11.
   * The pattern matches LOS, but the values often diverge from the LOS c2, more so at larger q.
   * No model of the higher-order terms. This is exactly the discrepancy that HLc accounts for.
6. **Ash, Beltis, Gross, Sinnott, "Frequencies of successive pairs of prime residues", Experimental Math. 20 (2011) 400-411** (summary only). Saw the pair biases before LOS and gave a Hardy-Littlewood heuristic.
7. **D. Lichtblau, "Modeling the biases in last digit distributions of consecutive primes", Fields Inst. Commun. (2019)** (abstract not retrievable; his Wolfram Community post was read). An elementary small-prime heuristic. I cannot rule out that the chapter contains a small-prime sieve simulation.
8. **T. Tao, blog post "Biases between consecutive primes" (14 Mar 2016), with comments** (read in full by the sub-agent).
   * The analysis is two-point only.
   * In a 2018 comment Tao suggests rerunning the numerics in a "modified Cramer model" (integers coprime to 2, 3, 5).
   * A commenter proposes iterated sieve estimates; Tao says they "do indeed seem" to converge to the data.
   * These are informal suggestions; no careful computation was done.
9. **David, Devin, Nam, Schlitt, "Lemke Oliver and Soundararajan bias for consecutive sums of two squares", arXiv 2105.05048** (abstract only). An LOS-style heuristic for sums of two squares, with no higher orders.
10. **Banks, Ford, Tao, "Large prime gaps and probabilistic models", Invent. Math. 233 (2023), arXiv 1908.08613** (abstract read by me; model sections read by the sub-agent).
    * Random residue-class sieve model, with the truncated singular series S_z(H) = V_H(z) Theta_z^{-|H|}, where V_H(z) = P(H in S_z).
    * Describes Granville's model.
    * Does not mention LOS or residue biases.
11. **Granville and Lumley, "Primes in short intervals: heuristics and calculations", arXiv 2009.05000** (abstract read by me; Section 5 read by the sub-agent).
    * Uses exactly X20's base model: n coprime to P(z) is prime with probability 1/(kappa log n).
    * Applied to counts of primes in short intervals, not to consecutive-prime residues.
12. **Granville, "Harald Cramér and the distribution of prime numbers", Scand. Actuar. J. 1995** (not read; known from secondary descriptions). Origin of the model.
13. **Background on all-k singular-series sums** (abstracts only):
    * Montgomery and Soundararajan, arXiv math/0409258.
    * Kuperberg, "Odd moments in the distribution of primes", arXiv 2109.03767: the 3-point sums are larger than square-root size.
    * Kuperberg, arXiv 2301.06095: singular-series sums along progressions.
    * de la Bretèche, arXiv 2410.02480: proves R_3(h) ~ (9/4) h (log h)^2.
    * Together these confirm that the 3-point terms LOS drop have the size of the LOS second-order term.

**Verdict: not found as published.** No paper I could retrieve does any of the following:
* (a) evaluates the LOS inclusion-exclusion to all orders by identifying it with the expected count in a Granville-type truncated-sieve model;
* (b) adds back primes above z at pair level;
* (c) tests such a prediction quantitatively against data at 10^13 and above.

Known, and to be cited rather than claimed:
* The identity "k-point correlations of the thinned sieve model = S_z(H)/log^k y". It follows at once from V_H(z) = P(H in S_z) (Banks-Ford-Tao) plus independent thinning, so it is an observation, not a theorem.
* The model itself (Granville 1995; Granville-Lumley; Banks-Ford-Tao).
* The idea of trying a sieved Cramér model on LOS (Tao, informally, 2018).
* A qualitative "the sieve stage reproduces the bias" claim (Holt).
* That higher-order terms matter (LOS concede it; Wu argues it conditionally; Kuperberg and de la Bretèche on the size of the 3-point sums).
* That a (loglog x/log x)^2 term exists (observed by LOS, curve-fitted by Wu).

What appears new:
* The computational use of the model to sum all orders at once, with the pair-level tail correction.
* The accuracy at 10^13 to 10^19, now including fresh moduli 9, 11, 16 (section 4).
* The explicit attribution of LOS's unexplained second-order terms to the 3+-point singular-series terms.

Uncertainty about novelty:
* The following were not read in full text: Lichtblau 2019, Wu's 2018 version, Granville 1995, and a few Portuguese and other citers.
* Citation indexes miss theses and unindexed work.
* Before any formal novelty claim, read the full texts of Lichtblau (2019) and Wu (2019, sections 3-4).

## 3. Task 2: frozen model and tolerances (from REGISTRATION_x21.md)

**Model (PRIMARY, frozen before the blind data):**
* HLc = SIEVE(z = 113) + PAIR(S_inf) - PAIR(S_113).
* SIEVE is the exact expected count in the thinned sieve model, summed by X20's forward recursion over the stretch [1e12, 1e12+2e9) (src/model3.c).
* PAIR is X20's pair-truncated LOS heuristic with exact singular series.
* Triples: TC = SIEVE_T(113) x (1 + e(a,b) + e(b,c)), with e the pair-level tail ratio (1+d_PAIRinf)/(1+d_PAIR113) - 1, renormalised. This is new.

**Why z = 113:** it is the largest z I validated cheaply, and it was chosen with model-only checks plus X20's (now known) 1e13..1e17 data:
* Two disjoint stretches agree to 5e-7 to 1.2e-5.
* The pair z-drift of HLc from 71 to 113 is 1e-5 to 9e-5.
* On X20's blind data, z = 113 gives E/sigma <= 1.47 in all 25 pair cases and all 15 triple cases.

**Tolerances (derived from X20's blind 1e13..1e17 results):**
* tol = 3 sqrt(sigma_cell^2 + (c phi(q))^2 + u^2), with c_pair = 2.95e-5.
* Triples use phi^1.5 and c_triple = 2.94e-5.
* u combines the stretch-sampling error and the 71 -> 113 z-drift.
* Sharp rule S2s: E <= 2 sqrt(sigma^2 + u^2).

**Caveats stated before the data:**
* The triple model was known not to be converged in z (TC71 -> TC113 moves by about 2e-4).
* The internal "Markov" check explained only about 10% of the z = 23 -> 71 triple change.
* The tolerance-level tests cannot separate HLc from HLc71, or TC from the untailed TS113. The sharp rule and the side-by-side errors can.

**New code and gates:**
* src/cnt.c is a bit-segmented sieve with a base-prime bitset to sqrt(hi). It handles 1e19 in about 330 MB and a 1e11 window at 1e19 in 6.5 minutes.
* It reproduces pi(10^10) = 455052511.
* It matches X20's pairs.c cell for cell on [1e17, 1e17+1e6).
* Miller-Rabin (12 bases, deterministic below 3.3e24; src/mr2.c) agrees with the sieve in all pair classes (8 moduli) and all triple classes:
  * on [X-2e6, X-1e6) below each height: 24005, 23195 and 22923 primes;
  * on the first 1e6 of each blind window: 24280, 23350 and 23069 primes.

## 4. Blind results (registered evaluator output, verbatim)
gates on [X, X+1e6): {"1e18": {"mr_primes": 24280, "sieve_primes": 24280, "tables_equal": true}, "4e18": {"mr_primes": 23350, "sieve_primes": 23350, "tables_equal": true}, "1e19": {"mr_primes": 23069, "sieve_primes": 23069, "tables_equal": true}}

| window | q | pairs | sigma_cell | tol | RMS bias | E_HLc | E/tol | E/sqrt(s^2+u^2) | E_LOS1 | E_PAIRinf | E_SIEVE113 | E_HLc23 | E_HLc71 | diag data | diag HLc | diag LOS1 | LOS1 wrong sign (pred.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e18 | 3 | 2.413e+09 | 4.1e-05 | 2.2e-04 | 0.05859 | 5.96e-06 | 0.03 | 0.14 | 4.74e-03 | 2.06e-03 | 8.11e-05 | 1.38e-04 | 1.13e-05 | -0.05859 | -0.05860 | -0.05385 | 0/4 (0) |
| 1e18 | 4 | 2.413e+09 | 4.1e-05 | 2.2e-04 | 0.05492 | 3.61e-05 | 0.17 | 0.85 | 4.54e-03 | 1.84e-03 | 6.29e-05 | 1.46e-04 | 4.30e-05 | -0.05492 | -0.05490 | -0.05038 | 0/4 (0) |
| 1e18 | 5 | 2.413e+09 | 8.1e-05 | 4.4e-04 | 0.10157 | 7.47e-05 | 0.17 | 0.88 | 7.38e-03 | 5.00e-03 | 1.77e-04 | 2.53e-04 | 7.34e-05 | -0.15416 | -0.15420 | -0.14306 | 0/16 (0) |
| 1e18 | 7 | 2.413e+09 | 1.2e-04 | 6.6e-04 | 0.12533 | 1.56e-04 | 0.24 | 1.19 | 4.96e-02 | 5.93e-03 | 1.82e-04 | 4.62e-04 | 1.84e-04 | -0.22911 | -0.22893 | -0.21813 | 8/36 (8) |
| 1e18 | 8 | 2.413e+09 | 8.1e-05 | 4.4e-04 | 0.08341 | 6.48e-05 | 0.15 | 0.75 | 5.94e-03 | 2.00e-03 | 1.12e-04 | 2.10e-04 | 7.86e-05 | -0.14367 | -0.14363 | -0.13441 | 0/16 (0) |
| 1e18 | 9 | 2.413e+09 | 1.2e-04 | 6.6e-04 | 0.14016 | 1.10e-04 | 0.17 | 0.83 | 1.17e-02 | 5.42e-03 | 1.97e-04 | 3.63e-04 | 1.39e-04 | -0.22710 | -0.22704 | -0.21623 | 0/36 (0) |
| 1e18 | 11 | 2.413e+09 | 2.0e-04 | 1.1e-03 | 0.17788 | 2.11e-04 | 0.19 | 0.94 | 2.86e-02 | 1.07e-02 | 2.98e-04 | 7.81e-04 | 2.73e-04 | -0.35368 | -0.35345 | -0.34357 | 6/100 (6) |
| 1e18 | 16 | 2.413e+09 | 1.6e-04 | 8.8e-04 | 0.12572 | 1.71e-04 | 0.19 | 0.99 | 1.83e-02 | 3.06e-03 | 2.32e-04 | 4.58e-04 | 1.99e-04 | -0.28251 | -0.28240 | -0.26903 | 8/64 (8) |
| 4e18 | 3 | 2.335e+09 | 4.1e-05 | 2.2e-04 | 0.05699 | 6.75e-06 | 0.03 | 0.16 | 4.50e-03 | 1.98e-03 | 6.87e-05 | 1.48e-04 | 1.89e-05 | -0.05699 | -0.05699 | -0.05249 | 0/4 (0) |
| 4e18 | 4 | 2.335e+09 | 4.1e-05 | 2.2e-04 | 0.05340 | 2.61e-05 | 0.12 | 0.61 | 4.27e-03 | 1.70e-03 | 8.90e-05 | 1.09e-04 | 2.07e-05 | -0.05340 | -0.05342 | -0.04913 | 0/4 (0) |
| 4e18 | 5 | 2.335e+09 | 8.3e-05 | 4.4e-04 | 0.09878 | 7.54e-05 | 0.17 | 0.88 | 7.00e-03 | 4.80e-03 | 1.26e-04 | 3.10e-04 | 9.23e-05 | -0.15018 | -0.15012 | -0.13958 | 0/16 (0) |
| 4e18 | 7 | 2.335e+09 | 1.2e-04 | 6.6e-04 | 0.12191 | 1.17e-04 | 0.18 | 0.89 | 4.79e-02 | 5.56e-03 | 1.70e-04 | 4.14e-04 | 1.45e-04 | -0.22335 | -0.22324 | -0.21300 | 8/36 (8) |
| 4e18 | 8 | 2.335e+09 | 8.3e-05 | 4.4e-04 | 0.08126 | 6.56e-05 | 0.15 | 0.75 | 5.62e-03 | 1.85e-03 | 1.19e-04 | 1.98e-04 | 7.80e-05 | -0.13998 | -0.13996 | -0.13121 | 0/16 (0) |
| 4e18 | 9 | 2.335e+09 | 1.2e-04 | 6.6e-04 | 0.13611 | 1.20e-04 | 0.18 | 0.90 | 1.10e-02 | 5.11e-03 | 1.87e-04 | 3.65e-04 | 1.50e-04 | -0.22165 | -0.22153 | -0.21115 | 0/36 (0) |
| 4e18 | 11 | 2.335e+09 | 2.1e-04 | 1.1e-03 | 0.17259 | 2.25e-04 | 0.20 | 1.00 | 2.70e-02 | 1.00e-02 | 3.11e-04 | 7.48e-04 | 2.79e-04 | -0.34579 | -0.34555 | -0.33591 | 6/100 (6) |
| 4e18 | 16 | 2.335e+09 | 1.7e-04 | 8.8e-04 | 0.12212 | 1.62e-04 | 0.18 | 0.93 | 1.71e-02 | 2.89e-03 | 2.36e-04 | 4.47e-04 | 1.91e-04 | -0.27574 | -0.27566 | -0.26301 | 8/64 (8) |
| 1e19 | 3 | 2.286e+09 | 4.2e-05 | 2.2e-04 | 0.05598 | 4.69e-06 | 0.02 | 0.11 | 4.35e-03 | 1.92e-03 | 6.89e-05 | 1.47e-04 | 1.67e-05 | -0.05598 | -0.05598 | -0.05163 | 0/4 (0) |
| 1e19 | 4 | 2.286e+09 | 4.2e-05 | 2.2e-04 | 0.05248 | 4.12e-06 | 0.02 | 0.10 | 4.14e-03 | 1.66e-03 | 7.24e-05 | 1.20e-04 | 8.24e-06 | -0.05248 | -0.05248 | -0.04834 | 0/4 (0) |
| 1e19 | 5 | 2.286e+09 | 8.4e-05 | 4.4e-04 | 0.09703 | 8.07e-05 | 0.18 | 0.93 | 6.78e-03 | 4.66e-03 | 9.15e-05 | 2.91e-04 | 9.72e-05 | -0.14765 | -0.14755 | -0.13738 | 0/16 (0) |
| 1e19 | 7 | 2.286e+09 | 1.3e-04 | 6.6e-04 | 0.11977 | 1.18e-04 | 0.18 | 0.89 | 4.70e-02 | 5.38e-03 | 1.68e-04 | 4.15e-04 | 1.41e-04 | -0.21975 | -0.21964 | -0.20974 | 8/36 (8) |
| 1e19 | 8 | 2.286e+09 | 8.4e-05 | 4.4e-04 | 0.07990 | 4.21e-05 | 0.10 | 0.48 | 5.44e-03 | 1.81e-03 | 1.18e-04 | 1.78e-04 | 4.95e-05 | -0.13764 | -0.13764 | -0.12919 | 0/16 (0) |
| 1e19 | 9 | 2.286e+09 | 1.3e-04 | 6.7e-04 | 0.13355 | 1.39e-04 | 0.21 | 1.04 | 1.06e-02 | 4.87e-03 | 2.01e-04 | 3.85e-04 | 1.68e-04 | -0.21817 | -0.21805 | -0.20794 | 0/36 (0) |
| 1e19 | 11 | 2.286e+09 | 2.1e-04 | 1.1e-03 | 0.16931 | 1.81e-04 | 0.16 | 0.80 | 2.61e-02 | 9.64e-03 | 2.48e-04 | 6.80e-04 | 2.31e-04 | -0.34077 | -0.34054 | -0.33105 | 4/100 (4) |
| 1e19 | 16 | 2.286e+09 | 1.7e-04 | 8.8e-04 | 0.11990 | 1.54e-04 | 0.17 | 0.88 | 1.64e-02 | 2.78e-03 | 2.18e-04 | 4.16e-04 | 1.77e-04 | -0.27149 | -0.27139 | -0.25919 | 8/64 (8) |

| window | q (triples) | triples | sigma_cell | tol | E_TC | E/tol | E/sigma | E_TS113 | E_TC71 | E_LOS1 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e18 | 3 | 2.413e+09 | 5.8e-05 | 6.5e-04 | 1.50e-05 | 0.02 | 0.26 | 1.15e-04 | 1.82e-04 | 7.35e-03 |
| 1e18 | 4 | 2.413e+09 | 5.8e-05 | 6.1e-04 | 5.37e-05 | 0.09 | 0.93 | 9.24e-05 | 1.99e-04 | 7.05e-03 |
| 1e18 | 5 | 2.413e+09 | 1.6e-04 | 1.0e-03 | 1.53e-04 | 0.15 | 0.94 | 2.79e-04 | 2.12e-04 | 1.68e-02 |
| 4e18 | 3 | 2.335e+09 | 5.9e-05 | 7.0e-04 | 9.56e-06 | 0.01 | 0.16 | 9.81e-05 | 2.15e-04 | 6.99e-03 |
| 4e18 | 4 | 2.335e+09 | 5.9e-05 | 6.5e-04 | 3.70e-05 | 0.06 | 0.63 | 1.26e-04 | 1.89e-04 | 6.65e-03 |
| 4e18 | 5 | 2.335e+09 | 1.7e-04 | 1.0e-03 | 1.73e-04 | 0.17 | 1.04 | 2.27e-04 | 2.89e-04 | 1.59e-02 |
| 1e19 | 3 | 2.286e+09 | 5.9e-05 | 7.3e-04 | 3.28e-05 | 0.04 | 0.55 | 1.01e-04 | 1.93e-04 | 6.77e-03 |
| 1e19 | 4 | 2.286e+09 | 5.9e-05 | 6.8e-04 | 2.34e-05 | 0.03 | 0.40 | 1.05e-04 | 2.05e-04 | 6.44e-03 |
| 1e19 | 5 | 2.286e+09 | 1.7e-04 | 1.1e-03 | 1.55e-04 | 0.15 | 0.93 | 1.65e-04 | 2.56e-04 | 1.54e-02 |

same last digit share at 1e18: data 0.21146, HLc 0.21145, LOS1 0.21424 (null 0.25)
same last digit share at 4e18: data 0.21246, HLc 0.21247, LOS1 0.21510 (null 0.25)
same last digit share at 1e19: data 0.21309, HLc 0.21311, LOS1 0.21565 (null 0.25)

cases evaluated: 24 pair cases, 9 triple cases; gates all equal: True
S1 null rejected (RMS bias > 50 sigma) in all: PASS
S2 (primary) E_HLc <= tol in 24/24 (need >= n-2), all <= 2 tol: True: PASS
S2s (sharp) E_HLc <= 2 sqrt(sigma^2+u^2) in 24/24 (need >= 20): PASS
S3 E_HLc < E_LOS1/10 in 24/24: PASS
S4 E_HLc < E_PAIRinf/4 in 24/24: PASS
S5 triples E_TC <= tol_T in 9/9 (need >= nt-1), all <= 2 tol_T: True: PASS
S6 triples tail correction helps (E_TC < E_TS113) in 9/9 (need >= 7): PASS
S7 fresh moduli 9, 11, 16: E_HLc <= tol in 9/9 (need all but at most 1): PASS
S8 (secondary) HLc71 (z=71 variant) <= tol in 24/24: PASS

(E/sqrt(s^2+u^2) is the sharp-rule ratio. "LOS1 wrong sign" is observed, with the predicted number in brackets.)

## 5. Post-hoc observations (NOT registered rules)
* **Convergence in z shows in the data:**
  * E_HLc113 < E_HLc71 in 22/24 cases.
  * E_HLc71 < E_HLc23 (X20's registered model) in 24/24.
  * The tail correction helps: E_HLc < E_SIEVE113 in 24/24.
  * X20's z = 23 model would be off by 1.1e-4 to 7.8e-4, which is 2 to 4 sigma here.
  * For triples, E_TC113 < E_TC71 in 9/9: TC71 is about 2e-4 off, roughly 3 sigma for q = 3 and 4.
  * So the residual X20 saw at z = 23 is model truncation, confirmed blind at new heights.
* **The tail-corrected triple model works better than the internal Markov check suggested.** The likely reason: at z = 113 most of the remaining tail effect is pair-like, while the z = 23 -> 71 change includes many 3-point terms from primes 29-71. Not proved.
* **The tolerances were generous.** All E/tol <= 0.24, so S2 was an easy bar, and the informative rules are S2s, S3 and S4.
* **The noise is smaller than multinomial for q = 3 and 4.** E_HLc for q = 3 and 4 is sometimes only 0.1 to 0.16 sigma_cell. The multinomial sigma_cell overstates the noise in low dimensions: for q = 3 the 4 cells have essentially one free parameter, because N(1,1) - N(2,2) is pinned by pi(x;3,1) - pi(x;3,2), which is tiny. Small E values there are expected, and do not point to a leak. The data come from a sieve gated by MR, and the predictions were hashed and locked first.

## 6. Caveats
* **Tolerances and model choice.** The tolerances and the choice z = 113 were derived from X20's 1e13..1e17 data. The model family (a stretch sieve with z = 71 or more) was inspired by X20's post-hoc z = 71 result. Only 1e18, 4e18 and 1e19, and the moduli 9, 11 and 16 everywhere, are blind.
* **Local form only.** All predictions use the local form at L = log(window midpoint). LOS1 here means "the paper's constants in local form", not their cumulative li(x) statement.
* **What rests on heuristics.** HLc rests on the Hardy-Littlewood k-tuple conjecture for all k plus the pair-level tail approximation. Neither is proved. The tail approximations are checked only by z-stability and by the data.
* **The model is not z = infinity.** It is evaluated on a finite 2e9 stretch, not a full period. The two-stretch check bounds this at about 1e-5 or less.
* **Tolerance rules cannot separate nearby variants.** S2, S5, S7 and S8 cannot tell z = 71 from z = 113, or the tailed triples from the untailed ones. Those distinctions appear only post hoc (section 5) and in the directional rule S6.
* **Novelty verdict limits.** The verdict rests on citation-index screening and on abstracts or partial text. Full texts of Lichtblau 2019 and Wu 2019 (sections 3-4) should be read before any formal claim. The first-hand reads are listed in section 2.
* **Machine rules.** One heavy process at a time, nice 10, ulimit -v 700000. Disk use 1.1 MB, and nothing was written to /tmp or /dev/shm. No prime lists were stored, only counts.

## Files
* src/cnt.c: window sieve. Pairs mod 3,4,5,7,8,9,11,16; triples mod 3,4,5.
* src/mr2.c: Miller-Rabin gate.
* src/model3.c: sieve model with 8 moduli and triples.
* src/pairmodel.py (X20, unchanged) and src/pairtail.py: pair heuristic and tail.
* src/los.py (X20) and src/los2.py: LOS1 constants. data/los_constants_new.json holds q = 9, 11, 16.
* src/lib21.py, calib.py, calibz.py, predict21.py, evaluate21.py, blind.sh, gate_below.sh.
* data/: model outputs A-F, pair_z*.json, calib_x20blind*.json, gates, blind counts, blind_eval.*.
