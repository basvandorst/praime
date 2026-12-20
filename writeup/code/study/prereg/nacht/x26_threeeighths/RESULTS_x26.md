# X26 results: the three-point constant 3/8 (9/4) — literature, derivation, R-A4 rerun

Agent X26, 2026-12-18, 03:20 to 03:55 UTC. Work directory /home/bas/tien-experimenten/nacht/x26_threeeighths. Derivation details: THEORY_x26.md. Registration: REGISTRATION_x26.md + .sha256 (read-only, frozen 03:29:54 UTC). Pure arithmetic on explicit singular-series sums; no prime data, no sieving of prime ranges (u3sum's internal sieve to 1e7 for the Euler-product constants only).

## 1. Normalisation (what the claim says)
* X24's u3(0,t1,t2) = S(0,t1,t2) - S(0,t1) - S(0,t2) - S(t1,t2) + 2 is exactly Montgomery-Soundararajan's S_0 of the 3-set {0,t1,t2} (the connected 3-point function). Nothing else is subtracted.
* Anchored sum U(H) = sum_{0<t1<t2} u3 e^{-t2/H} ~ A log^2 H; unordered triples sum_{1<=d1<d2<d3<=h} S_0 ~ A h log^2 h with the same A; ordered distinct triples (R_3(h) of MS, Kuperberg, de la Breteche) = 6 times that.
* **A = 3/8 is equivalent to R_3(h) ~ (9/4) h log^2 h.** X24's "R_3(h) ~ (3/8) h log^2 h" is right only for unordered triples; X25's convention note (CHECKS_x25 item 3) is correct.

## 2. Literature verdict: KNOWN for Q = 1 (proved); class version not found stated
Read at full text (arXiv PDFs, text extracted into dl_dlb/ and dl_kup/):
* **R. de la Breteche, arXiv 2410.02480 ("Repartition conjointe de trois nombres premiers et applications", v1 3 Oct 2024, v2 3 Nov 2026), Theoreme 1.1:** "Lorsque h > 3, nous avons R_3(h) = (9/4) h (log h)^2 (1 + O((log_2 h)^12 / log h))", with R_k(h) = sum over distinct d_1..d_k in [1,h] of S_0 (MS's definition, ordered). Unconditional. He notes: "La valeur 9/4 correspond a celle conjecturee par Kuperberg [9][section 5] apres des calculs numeriques." Theoreme 1.3 (conditional on uniform 3-tuple HL) gives the third moment of primes in short intervals with the term -(9/4)(log h)^2. On progressions he writes that Leung's generalisations with d_j ≡ a mod r are within reach of his method ("Il est clair que nos methodes fonctionnent dans ce cadre"), without stating a constant.
* **V. Kuperberg, Algebra & Number Theory 19 (2025) 617-666, arXiv 2109.03767:** R_3(h) << h (log h)^5 (Thm 1.2); conjecture R_k ≍ h^{(k-1)/2}(log h)^{(k+1)/2} for odd k (Conj. 1.1); "we do not know, even heuristically, which terms contribute to the main term ... we do not know what the constant should be"; Section 5: best-fit A = 0.373727 for (1/6) R_3(h) = sum_{d1<d2<d3<=h} S_0 over h <= 20000; Questions 6.5/6.6 ask for the smooth-weight and arithmetic-progression versions.
* MS04's R_k asymptotic (odd k: O(h^{k/2 - 1/(7k) + eps})) taken from de la Breteche's statement (1.1); MS04 itself not opened. Leung (arXiv 2402.07941) and Ugurdogan (arXiv 2611.37224, fixed endpoints {0,a,h}: one log only) seen at abstract level. Not checked in the time: Bloom-Kuperberg 2312.09021 full text, Gallagher, Bogomolny-Keating, de la Breteche-Fiorilli.

**Verdict.** The constant is **known**: numerically since Kuperberg (0.3737 unordered), and **proved** by de la Breteche (9/4 ordered). X24's "new constant" claim and PAPER_consec_v2 (1.3 item 5, 6.3, the [check] in 1.2) must cite de la Breteche Thm 1.1 and Kuperberg §5 and claim no priority for the constant. The (0,0)-class version with S_Q and coefficient (3/8) theta_Q^2, and the vanishing of the other classes, is **not found stated** (de la Breteche: method applies; Kuperberg: posed as Question 6.6), so it is at most partly known. The application to the consecutive-prime bias (d1 = (3/4) c1) appears in none of these.

## 3. Derivation (heuristic, all constants computed; THEORY_x26 §3)
* Box sum over (t1,t2) ∈ [-H,H]^2 minus the three coincidence lines, in MS's frequency expansion. Rule (as in MS's k = 2 argument): a line or plane sum is ≈ 0 if the relevant denominator is << H and ≈ its origin term if >> H. This gives the weight Phi = max(#small denominators - 1, 0).
* Measure: Z(s) = sum over (r1,r2,r3), sum r_i ∈ Z, of prod mu(q_i)/phi(q_i) q_i^{-s_i} = zeta(1+s1+s2) zeta(1+s1+s3) zeta(1+s2+s3)/zeta(1+s1+s2+s3) × G(s), with G(0) = 1 exactly (local factor 1 + 3/(p-1) - (p-2)/(p-1)^2 = p^2/(p-1)^2 for every p).
* The 1/zeta (primes dividing all three denominators) turns the cone integral into a boundary integral: 6A = 3 ∫_0^1 max(a, 1-a) da = 9/4, so **A = 3/8, R_3(h) ~ (9/4) h log^2 h**. The same rule gives MS's -(1/2) log H for pairs.
* Residue classes with S_Q: the origin terms survive only in the class (0,0), and G_Q(0) = theta_Q^2. So A_{0,0} = (3/8) theta_Q^2 and A_{w1,w2} = 0 for every other class pair, odd Q included.
* Status: heuristic at the level of the MS diagonal argument. For Q = 1 the result is a theorem (de la Breteche). A naive real-space version (mean of u3 = -s(t1)/t2 assumed uniformly) gives 1/2 and is ruled out by the numbers; the non-uniformity is real (THEORY §3.6).

## 4. Registered R-A4 rerun (R26)
Registered 03:29:54 UTC (sha256 6fa2cfd6...ab6e for REGISTRATION_x26.md, f96cebe3...21ce for fit_x26.py, u3sum binary 521cacab...ea91). Prediction: off-class A = 0. Disclosed before registration: the same fit at N = 10000 gives Q = 5 A_00 = 0.214, max off-class 0.215.

Runs (u3sum unchanged, nice 19, ulimit -v 500000):
* Q = 5, N = 40000: 03:29:59 to 03:32:41 UTC (23 s CPU); fit 03:32:52.
* Q = 1, N = 40000: 03:33:11 to 03:36:17 UTC.
* Q = 5, N = 100000: computed in five sequential chunks (each under 5 min wall) by u3chunk.c, which is u3sum.c with a y-range argument and nothing else changed; rows y = 2..40000 are byte-identical to the registered binary's N = 40000 output (checked with cmp). Chunks ran 03:36:50 to 03:46:52 UTC (wall 269, 250, 39, 38, 6 s); fit 03:47:01 UTC.

| rule | prediction | result | verdict |
|---|---|---|---|
| R26-1 (primary) | Q = 5, N = 40000: all off-class \|A\| < 0.084 | max 0.0883 (class (1,2)); then 0.0698 ((1,4) and (3,4), equal by symmetry) and 0.0684 ((3,1)); the other 20 pairs <= 0.035 | FAIL (by 0.004) |
| R26-2 (primary) | max off-class \|A\| below the N = 10000 value 0.215 | 0.0883 | PASS |
| R26-3 | Q = 5, N = 40000: A_00 in [0.2256, 0.2544] | 0.2233 (-7.0%) | FAIL |
| R26-4 | Q = 1, N = 40000: A in [0.3600, 0.3900] | 0.3676 (-2.0%) | PASS |
| R26-5 | Q = 5, N = 100000: off-class \|A\| < 0.084 and A_00 in band | max off-class 0.0594 (class (1,2)); A_00 = 0.2323 (-3.2%) | PASS |

**Registered verdict on the R-A4 question: inconclusive** by the pre-stated rule (R26-1 failed, R26-2 passed). Description: going from H <= 270 to H <= 1081 the off-class log^2 coefficients shrink across the board (max 0.215 -> 0.088, the typical one to below 0.035), as expected if they are fit artefacts and not as expected for a genuine off-class log^2 of size 0.2 to 0.26. But the 4-parameter fit is still too noisy to certify zero at the 0.35 A_00 level: residuals up to 2e-2 remain (the smoothed sums carry an oscillating remainder that the D/H term does not model, cf. X24's rho.json), and the (0,0) coefficient itself lands 7% low with this design, outside its band.

Trend across the three H ranges (same fit design; N = 10000 values were disclosed before registration):

| N (H max) | A_00 (pred. 0.24) | max off-class \|A\| | ratio to A_00 |
|---|---|---|---|
| 10000 (270) | 0.2140 | 0.2149 | 1.00 |
| 40000 (1081) | 0.2233 | 0.0883 | 0.40 |
| 100000 (2703) | 0.2323 | 0.0594 | 0.26 |

R26-5 (Q = 5 at H up to 2703) passes both parts. Read together: A_00 climbs towards 0.24 and the largest off-class coefficient falls monotonically (by 2.4x, then 1.5x) while the fit window grows; this is the pattern of fit bias decaying, not of a genuine off-class log^2. Final reading: **R-A4's failure was fit instability at H <= 270; the data are consistent with off-class log^2 = 0 and the registered evidence for it is moderate** (primary rule missed by 0.004 at N = 40000, secondary passed at N = 100000).

**Post hoc (not registered), sum rule.** The derivation also predicts that the anchored sum over all classes (the whole S_5 series, no class restriction) has the same log^2 coefficient (3/8) theta_5^2 = 0.24 as the class (0,0) alone, i.e. the off-class coefficients sum to 0. This aggregate fits much more cleanly (posthoc.py, posthoc_sumrule.out):

| N | A(total) | A(sum of off-class) | max residual (total) |
|---|---|---|---|
| 10000 | 0.2505 | +0.0365 | 2e-4 |
| 40000 | 0.2440 | +0.0207 | 9e-4 |
| 100000 | 0.2421 (+0.9%) | +0.0099 | 1.4e-3 |

The summed off-class log^2 halves with each step towards 0, and the total matches 0.24 to 1%.

## 5. Consequences for the programme
* Replace "new constant" by a citation: R_3(h) = (9/4) h (log h)^2 (1 + o(1)) is de la Breteche's Theorem 1.1 (Kuperberg's numerical constant 0.3737 for unordered triples). What X24 adds is (i) the residue-class form (3/8) theta_Q^2 in class (0,0) (numerical, not found in print) and (ii) its use in d1 = (3/4) c1.
* The class (0,0) statement now has a heuristic derivation predicting exactly theta_Q^2 and zero elsewhere; this supports X24's assumption (iv) theoretically, while the numerics (R26) only show the off-class coefficients decreasing, not vanishing within the registered tolerance.
* Since de la Breteche's method reportedly extends to progressions, a rigorous version of the class statement is plausibly within reach; X24's d1 would then rest only on the uniform HL hypothesis and the block power counting.

## Files
REGISTRATION_x26.md, REGISTRATION_x26.sha256, fit_x26.py (all read-only); THEORY_x26.md; u3chunk.c; posthoc.py; fit_Q5_N40000.out, fit_Q1_N40000.out, fit outputs for N = 100000; u3_Q*_N*.txt (raw sums); q1look.py; flate.py (PDF text extraction); dl_dlb/, dl_kup/ (extracted paper text). One slip: a dry run of fit_x26.py wrote two *_fit26.json files into x24_consec_theory/out/; I deleted them immediately (my own files) and changed the script to write locally.
