# X22 referee report on X20 and X21 (consecutive-prime residue biases, all-orders Hardy-Littlewood model)

Agent X22, 2026-12-18, 02:13 to 02:26 UTC. Work directory: /home/bas/tien-experimenten/nacht/x22_consec_paper. All scripts and outputs named below are in that directory; downloaded papers and pages are in dl/ (treated as data).

## 0. Verdict in short

| item | verdict |
|---|---|
| Identity "sieve-model expected count = LOS eq. (2.11) to all orders with S_q truncated at z" | **Correct.** Re-derived by hand (section 2) and checked exactly by brute force for q = 3, z = 5, L = 8, every gap h <= 19: max difference 2.9e-17 (identity_check.py). |
| X20 forward recursion (src/model.c) | Correct as far as I can read it: pair weight rho(1-rho)^(survivors strictly between), warm-up 20000 integers is ample, ends counted over exactly one period. |
| Pair-truncated heuristic (src/pairmodel.py, "PAIR") | **Correct.** Reproduced by an independent O(h^2) direct sum at (q, z, L) = (3, 5, 8), (5, 13, 9), (4, 11, 9): agreement to 2e-16 (pair_check.py). |
| Pair-level tail correction HLc = SIEVE(z) + PAIR(S_inf) - PAIR(S_z) | A first-order approximation, not exact; the stated justification needs a qualifier (section 3). Works well at z = 113, only partially at z = 23 (for q = 7 it removes none of the 23 -> 113 drift). |
| Stored counts -> reported numbers | **All reproduced** from the count files with my own parser (check_x22.py): every E value in X20's blind table and X21's blind table, all same-last-digit shares, LOS1 sign-error counts, triple errors. |
| Registered prediction file = what the method says | X20 1e15: recombining model_z23 + pair_zinf - pair_z23 gives the registered HLc exactly (max difference 0). |
| Registration before data, hashes | **OK** for both rounds (section 5). |
| Errors found | Two numerical misstatements in X20's summary, one substantive over-interpretation shared by X20 and the brief, one misattribution in X21's novelty section (section 6). None affects a PASS/FAIL verdict. |

## 1. What I re-ran (no re-sieving)
* check_x22.py: parses data/blind_*.txt of both agents and the registered PREDICTIONS files with my own code (no imports from their src/), recomputes delta(a,b) = phi(q)^2 N(a,b)/N - 1, RMS errors, sign counts, same-last-digit shares; recombines HLc from X20's components for one blind window (1e15) and two known windows ([1e11, 1.1e11], [1e12, 1.01e12]); checks the count files for internal consistency (cell sums = pairs for every q; q = 5 and q = 10 tables identical after relabelling). Output: check_x22.out.
* identity_check.py, pair_check.py, tail_check.py, decomp.py, noise_check.py: sections 2 to 4 and 6. Outputs *.out.

## 2. The identity, re-derived
Model (Granville 1995, as described in Banks-Ford-Tao section 1.2 and Granville-Lumley section 8): fix z with every prime factor of q at most z, P = prod_{p<=z} p, kappa = prod_{p<=z}(1 - 1/p). Integers n with (n, P) = 1 are declared prime independently with probability rho = 1/(kappa log y); all others are composite.

Correlations. For a finite set H and n restricted to n = a mod q with (a + h, q) = 1 for all h in H, averaging over n in a full period:
E prod_{h in H} X_{n+h} = rho^|H| P((n+h, P) = 1 for all h | n = a mod q) = rho^|H| prod_{p<=z, p not| q}(1 - nu_p(H)/p)
= (q/(phi(q) log y))^|H| S_{q,z}(H),
using rho prod_{p<=z, p not| q}(1 - 1/p) = q/(phi(q) log y) and S_{q,z}(H) = prod_{p<=z, p not| q}(1 - nu_p(H)/p)(1 - 1/p)^(-|H|). The conditional density q/(phi(q) log y) is exactly the c of LOS (2.4)-(2.8). Centred correlations follow by inclusion-exclusion: E prod (X - c) = c^|H| sum_{T in H} (-1)^{|H \ T|} S_{q,z}(T) = c^|H| S_{q,0,z}(H).

Consecutive pairs. For a fixed gap h, 1(n) 1(n+h) prod_{t in U_h}(1 - 1(n+t)), with U_h = {0 < t < h : (t + a, q) = 1}, is a polynomial in the indicators; LOS (2.6) expands it around c, which is an algebraic identity. Taking the model expectation term by term gives exactly LOS (2.9)/(2.11) with S_{q,0} replaced by S_{q,0,z}, local form (constant log y). For each h the expansion is finite, so no convergence question arises; summing over h is a sum of probabilities. Hence

**sum over all A, T of LOS (2.11) with S_{q,0,z} = expected number of consecutive pairs (a, b) in the model, exactly.**

Exact check (identity_check.py, q = 3, a = 1, z = 5, L = 8, all admissible h <= 19, all 2^|U_h| subsets): model and full expansion agree to 2.9e-17. The same run shows that the pair truncation alone gives non-zero values for impossible odd gaps (h = 3, 7, 9, 13, ...), e.g. -2.3e-3 at h = 13, which the higher terms cancel exactly.

Remarks for the write-up:
* The identity requires every prime factor of q to be at most z (true: z = 23 for q <= 8, z = 113 for q <= 16).
* It is the local (constant-density) form of LOS's heuristic, the same as LOS (2.6) "ignoring the small differences between log n, log(n+h), log(n+t)".
* The z -> infinity limit is not a probability model (rho > 1 once kappa log y < 1), so "LOS to all orders with the full S_q" is defined here only as the limit of the corrected z-models. That is a modelling choice, not a theorem.
* Banks-Ford-Tao state the correlation part explicitly ("Granville's set satisfies the analog of (1.4) with S(H) replaced by S_A(H)"), Granville-Lumley state it for admissible k-tuples with k <= z. The new step is only the identification with LOS's expansion, which is one line once stated.

## 3. The pair-level tail correction
X20's justification: "the factor of a large prime p in a k-point singular series is, to first order, a product of pair factors". More precisely: for p > z write the local factor f_p(H) = (1 - nu_p(H)/p)(1 - 1/p)^(-|H|). If no three elements of H coincide mod p, f_p(H) = prod_{pairs} f_p({h_i, h_j}) (1 + O(|H|^2/p^2)). If three or more coincide mod p (possible once the span exceeds 2p, i.e. h > 226 for z = 113, weight about e^(-226/L) ~ 0.5 percent at L = 44), the factor is 1 + (m-1)/p instead of 1 + binom(m,2)/p for m coinciding points, so the product form fails already at order 1/p. In addition, HLc uses the pair-truncated expansion for the change, so the tail's coupling to the 3+-point small-prime structure is dropped. Both errors are second order (tail size times a higher-order factor) but neither is controlled analytically.

Numerical behaviour (tail_check.py on X21's registered predictions at 1e18 to 1e19):
* tail term itself |PAIR_inf - PAIR_113| = 7e-5 to 2.4e-4 RMS, i.e. 1 to 2 sigma_cell: the blind round tests it, but only weakly;
* z = 71 -> 113: HLc moves 1.1e-5 to 9.5e-5, PAIR moves 8e-6 to 2.0e-4: the correction removes most of the drift for q >= 5 but not for q = 3, 4 (already tiny);
* z = 23 -> 113: HLc moves 1.2e-4 to 6.5e-4 against 3.6e-4 to 1.8e-3 at pair level; for q = 7 the two are equal (3.6e-4 vs 3.7e-4), i.e. at z = 23 the correction does not help q = 7 at all. This is X20's residual (R8) and is why z = 23 left 2 to 4 sigma residuals.
* Data: E_HLc < E_SIEVE113 in 24/24 X21 cases; the gain is large for q = 3, 4 (about 14x), modest for q = 5 to 16 (1.1x to 1.5x).

Conclusion: the tail correction is a good empirical first-order patch for z >= 71; describe it as such.

## 4. Data checks
All numbers in X20's blind table (section 4) and X21's blind table (section 4) are reproduced to the printed precision from the stored counts. Selected values (check_x22.out):

| window | q | E_LOS1 | E_PAIRinf | E_HLc | same last digit: data / HLc / LOS1 |
|---|---|---|---|---|---|
| 1e15 | 3 | 0.00635 | 0.00264 | 0.00011 | |
| 1e15 | 5 | 0.01031 | 0.00684 | 0.00035 | 0.20526 / 0.20535 / 0.20906 |
| 1e17 | 5 | 0.00820 | 0.00554 | 0.00033 | 0.20960 / 0.20969 / 0.21268 |
| 1e19 | 3 | 4.35e-3 | 1.92e-3 | 4.69e-6 | |
| 1e19 | 5 | 6.78e-3 | 4.66e-3 | 8.07e-5 | 0.21309 / 0.21311 / 0.21565 |
| 1e19 | 11 | 2.61e-2 | 9.64e-3 | 1.81e-4 | |

* The same-last-digit share computed from the q = 10 table and from the q = 5 table agree (0.20526 at 1e15), as they must.
* LOS1 closed form for q = 3, delta(1,1) = -(log L + log(2 pi/3))/(2L), matches the registered LOS1 in every X20 window (e.g. -0.06198 at 1e15).
* Known windows, recombined independently from model_z23.txt, pair_z23.json, pair_zinf.json: [1e12, 1.01e12] E_HLc = 0.00018, 0.00019, 0.00039, 0.00077, 0.00030 (q = 3, 4, 5, 7, 8); [1e11, 1.1e11] 0.00010, 0.00012, 0.00056, 0.00073, 0.00028. Identical to X20's known-range table.
* Count files: cell sums equal the pair count for every q in all five files checked; prime counts at window starts were gated by Miller-Rabin by both agents (I checked the gate files exist with equal counts; I did not re-run MR).
* Noise level: the multinomial sigma_cell = phi(q)/sqrt(N) is used throughout. A crude check from X20's 1e9-blocks (second differences of the mean diagonal delta over 9 consecutive blocks, 7 values; noise_check.py) gives observed/expected 0.35 to 1.4: right order, not precisely tested. X21's q = 3, 4 residuals at z = 113 are 0.10 to 0.16 sigma in four of six cases, which is lucky under the multinomial sigma (roughly p ~ 0.005) [open question]; for q = 3 the four cells carry essentially one degree of freedom, and the true sampling variance of consecutive-pair counts need not be multinomial. I found no sign of leakage (timestamps, hashes and code paths below).

## 5. Registration order and hashes
* X20: `sha256sum -c REGISTRATION_x20.sha256` OK (REGISTRATION_x20.md, PREDICTIONS_x20.json). Registration mtime 01:24:53; PREDICTIONS 01:23:49; first blind gate 01:25:00 (logs/blind.log), blind windows finished 01:26:38 to 01:32:40. The only prime data near the blind range before registration are the two 1e6 MR gates below 1e15 and 1e17 (01:24:07), outside every window, as declared. Minor: src/evaluate.py (01:25:22) and src/blind.sh (01:25:00) were written after the registration and are not hashed; the rules themselves are in the hashed text, and I re-derived the verdicts independently, so this has no effect.
* X21: `sha256sum -c REGISTRATION_x21.sha256` OK; all 25 entries of data/registered_files.sha256 (code, model outputs, PREDICTIONS_x21.json, pred_table.md) OK. Registration 01:54:13; first blind gate 01:54:16; windows finished 01:58:52, 02:04:19, 02:10:50. Tolerances and z = 113 were tuned on X20's (by then public) 1e13..1e17 results, as X21 states; 1e18, 4e18, 1e19 and q = 9, 11, 16 are genuinely blind.

## 6. Errors and corrections

**E1 (substantive, X20 sections 1-2, and the brief's framing).** X20 writes that LOS's unexplained lower-order terms "are accounted for ... by the singular-series terms with |A|+|T| >= 3", that these "are the whole second-order effect", and that the 1e15 correction of -0.0062 for q = 3 (1,1) "comes entirely from the HL terms with three or more points". This is not what the numbers say. The shift HLc - LOS1 splits into
* PAIRinf - LOS1: LOS's own retained terms (|A|+|T| <= 2) evaluated exactly instead of by the asymptotics of their Proposition 2.1 and the simplifications (2.17)-(2.19), where LOS drop O(loglog y/log y) terms of D;
* HLc - PAIRinf: the |A|+|T| >= 3 terms (plus the tail).

At 1e15, q = 3, (1,1): LOS1 -0.06198, PAIRinf -0.06569, HLc -0.06821, data -0.06833. So 0.00371 (60 percent) of the -0.00623 shift is pair-level and 0.00253 (40 percent) is from three or more points. Projected share of the pair-level part, all blind windows (decomp.py): q = 3, 4: 0.56 to 0.61; q = 5: 0.33 to 0.38; q = 7: 0.88 to 0.91; q = 8: 0.74 to 0.78; q = 9: 0.63; q = 11: 0.77; q = 16: 0.99. Correct statement: both pieces are second order (relative size (loglog y)^k/log y in D) and comparable; the 3+-point terms are necessary (PAIRinf alone misses by 9 to 400 times E_HLc) but not the whole effect.

**E2 (substantive, interpretation of R2).** LOS1's wrong signs (8/36 cells for q = 7 in every window; 6, 6, 4 of 100 for q = 11; 8/64 for q = 16) are already corrected by PAIRinf in every case except 2 cells of q = 11 at 1e19 (decomp.py). They are an artefact of truncating LOS's asymptotic expansion of the pair-level sum at order 1/log y, not evidence for the 3+-point terms. X20's "HLc gets those cells right" is true but should not be read as credit to the all-orders part.

**E3 (numerical, X20 section 4).** "E_LOS1/E_HLc = 33 to 118": the stored data give 25.0 (1e17, q = 5) to 118.7 (1e14, q = 7); also 27 (1e13 q = 5), 28 (1e15 q = 8), 26 (1e16 q = 8). The brief repeats "33-118x". "E_HLc is 1.6 to 4.5 sigma_cell": actual 1.8 to 4.6. "E_PAIRinf/E_HLc = 9 to 30": actual 9.0 to 31.2 (rounding only).

**E4 (novelty section of X21, and the brief).** "In a 2018 comment Tao suggests rerunning the numerics in a 'modified Cramer model'" is attached to the LOS bias. I read the comment (6 July 2018, on the 2016 LOS post): it is about a different bias (squarefree numbers and twin-prime midpoints, arXiv 1807.00406), not about LOS. The relevant prior remarks on that page are earlier and closer to the present work: Tao (23 Mar 2016) computes the bias of a random model on integers ending in 1, 3, 7, 9; a commenter (27 Dec 2016) does the same after removing multiples of 2, 3, 5; Tao replies (28 Apr 2017) that removing 7, 11, 13, ... gives "not-quite-correct predictions" that "do indeed seem ... [to] converge fairly rapidly to the numerical data", and that "this is basically the analysis that Lemke Oliver and Soundararajan actually do". So the idea that a sieved random model reproduces LOS, with HL as its z -> infinity limit, is informally on record since 2017 (X21 quotes the phrase but not the context).

**E5 (minor).** X21 calls the correlation identity "immediate from Banks-Ford-Tao eq. 1.8". BFT's (1.8) is V_H(z) = P(H in S_z) for their random-residue model; the statement for Granville's thinned model is in their prose ("satisfies the analog of (1.4) with S(H) replaced by S_A(H)"). Cite that sentence, and Granville-Lumley section 8.

Nothing else found: the sieve, gates, model code, pair code, evaluation and verdicts stand.

## 7. Novelty (full-text reading; details in PAPER_consec.md section 1)
Read from arXiv LaTeX sources in dl/: Wu 1908.07095 (sections 2, 3 and 4, i.e. preliminaries, the analysis of the conjecture with Theorem 1 and its proof, the proofs of the lemmas, and appendices A and B in full; introduction skimmed), Granville-Lumley 2009.05000 (the section on Cramér's heuristic and its modification, "Applying the modified Cramér heuristic", the opening of "Is the model valid?" and the closing remarks of that appendix; the rest by section titles only), Banks-Ford-Tao 1908.08613 (introduction subsections on Granville's model, the new model, Hardy-Littlewood from the model, the cutoff z(t); rest by titles), LOS 1603.03720 (section 2 in full, from X20's copy), Holt 2405.03540 (abstract and grep of the body), Tao's 2016 post and all 72 visible comments (dl/tao2016.txt). Lichtblau 2019: the chapter is not accessible (ResearchGate 403, no arXiv version); read his 2016 ACMES abstract and his Wolfram Community post, which give a small-prime (mod 3 and 7) exclusion heuristic and say the slides contain "some amount of analysis that shows reasonable agreement with observed frequencies".

Known before: the model; the k-point identity for it; the informal statement that sieving by more primes converges to LOS (Tao 2017); that the |A|+|T| >= 3 terms may matter, with a plan to include 3-point terms in D1 and truncate at D5 (Wu 2019, appendix A: singular series computed up to 5-term sets with max H <= 150 "prepared for future work", no numerical result); a curve-fitted (loglog x/log x)^2 term (Wu); qualitative sieve-census agreement (Holt).

Not found anywhere I read: the exact identification of LOS (2.11) with the model expectation; its exact numerical evaluation to all orders (forward recursion over a period or long stretch); the pair-level tail correction; the quantitative, pre-registered agreement at 1e13 to 1e19 to 5e-6 to 6e-4; the split of LOS1's second-order error into a pair-level part and a 3+-point part. Residual risk: Lichtblau's chapter (unread), Wu's 2018 version, Granville 1995, theses.
