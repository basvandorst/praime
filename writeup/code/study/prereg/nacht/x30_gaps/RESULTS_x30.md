# X30 results: blind test of the all-orders Hardy-Littlewood (truncated-sieve model) prediction for the joint law of consecutive prime gaps

Agent X30, 2026-12-18. All times UTC.

## 1. Timeline (proof that registration preceded the blind data)
| event | time (file mtime / log) |
|---|---|
| PREDICTIONS_x30.json frozen | 10:06:31 |
| REGISTRATION_x30.md + REGISTRATION_x30.sha256 written, all registered files chmod a-w | 10:07:40 |
| blind.sh started; gate [2e17, 2e17+1e6) MR = sieve | 10:07:44 / 10:07:45 |
| data/blind_2e17.txt finished | 10:11:35 |
| gate 7e18 PASS / data/blind_7e18.txt finished | 10:11:38 / 10:17:16 |
| gate 1.5e19 PASS / data/blind_1.5e19.txt finished | 10:17:23 / 10:25:34 |
| evaluation with the registered src/evaluate30.py | about 10:26 |
No data/blind_* file existed at registration (the registration text says so; the first blind file has mtime 10:07:44). After the runs, `sha256sum -c` on REGISTRATION_x30.sha256 and data/registered_files.sha256 is OK for every registered file (code, frozen predictions, model files, calibration counts).

## 2. Novelty (levels marked; details in data/novelty_x30.md)
A literature sub-agent did the check (09:12-09:20). I did not re-read the sources myself, so every level below is the sub-agent's.
* **Marginal gap law: well covered.**
  * Brent 1974, Math. Comp. (abstract only): k-tuple inclusion-exclusion to all orders, single gaps up to 80, compared with counts.
  * Goldston-Ledoan 0910.2960 and Funkhouser-Goldston-Ledoan 1802.07609 (full text, summarised): pair-level corrections only.
  * Wolf 1102.0481 (full text, summarised): exponential ansatz, data to 2.8e14.
  * Odlyzko-Rubinstein-Wolf 1999 (title and secondary sources only).
  * Granville-Lumley 2009.05000 (most of the full text, summarised): our base model, but used for maximal gaps and interval counts.
  * Banks-Ford-Tao 1908.08613 (abstract only).
* **Joint law of consecutive gaps: little coverage.**
  * W. Banks, Integers 23 (2023) A50 (full text, crude extraction): singular-series expansion of the (h,k) gap indicator, leading terms only, no numerics.
  * Lemke Oliver-Soundararajan 1603.03720 (full text, summarised): the same machinery for residues, truncated at pairs, no gap tables.
  * Ares-Castro cond-mat/0310148 and Kumar-Ivanov-Stanley cond-mat/0303110 (full text, summarised): mod-6 heuristics and empirical histograms only.
  * Holt 2405.03540 (HTML, summarised): single-gap populations; states that ordered pairs are not addressed.
* **Closest precedent, grey literature, must be cited.** github.com/joe-meyer/primes-research (README only). It simulates the Granville model by Monte Carlo (z = 100 and z = 1e4) against windows at 1e9-1e13, and reports that it reproduces:
  * the lag-1 gap correlation;
  * the equal-gap share of about 0.48 of the independent rate;
  * the (g, g') chi^2.
  * It also notes that z = 100 misses about 10% of the correlation.
* **Verdict: the qualitative claim is not new.** "The Granville model reproduces the consecutive-gap dependence" exists informally, by simulation, up to 1e13. What I found nowhere:
  * the exact model expectation (not Monte Carlo) with a correction for primes above z;
  * the z-convergence analysis, including the sampling-height artefact for large z (section 4);
  * a pre-registered blind test at 2e17-1.5e19.
* **Not opened:** Brent and ORW full texts, Granville 1995, Szpiro, Gallagher, Shiu.

## 3. Statistic chosen and why
The joint law of consecutive gaps (g1, g2) is the target. The marginal already has an all-orders treatment (Brent), while the joint law has only leading-order or informal work. It also probes the 3-point and higher structure directly: (g1, g2) involves the triple {0, g1, g1+g2} and its whole interior.

Five registered statistics per window. M, J and D are chi^2 statistics; the lag-1 correlation and the equal-gap share are scalars.
* **D (primary):** chi^2 of the dependence ratio R(g1,g2) = F/(f f), using the observed marginals, over 700 admissible cells with g1, g2 <= 60.
* **J:** chi^2 of the raw joint law over the same cells.
* **M:** chi^2 of the marginal law, 151 cells.
* **Lag-1 Pearson correlation of consecutive gaps**, with no gap cut.
* **Share of g1 = g2.**

## 4. Prediction (frozen)
* **HLc2003:** the exact expectation of the thinned truncated-sieve model at z = 2003, plus X21's pair-level tail PAIR(S_inf) - PAIR(S_2003), renormalised.
  * The model expectations come from src/gmodel.c. Given a prime in the middle, the left and right gaps are independent in the model, so the joint law is an exact sum over coprime patterns.
  * One sieve pass serves all heights, and the moments come from geometric recursions.
  * The stretch is an average of four 4e9 stretches at n0 = 1.2e19 to 1.7e19.
* **How z was chosen (seen windows only):**
  * X21's z = 113 fails for gaps. At the full X21 window [1e19, 1e19+1e11) it gives chiM/dof 13, chiD/dof 2.4, and a correlation 59 sigma too weak.
  * The correlation deficit falls roughly like 1/z: 2.0e-3 (z = 71), 1.2e-3 (113), 1.3e-4 (1009), 5.7e-5 (2003), 2.9e-5 (4001). The pair tail removes only about a third of it.
  * Larger z needs a stretch at a large starting height, because a stretch near n0 is a faithful sample of the coprime pattern only when u = log n0/log z is large (Buchstab omega(u) against e^-gamma).
  * Example: z = 10007 sampled at n0 = 1e12 (u = 3) has 0.5% too many coprimes (244.79M against 243.5M expected) and fails badly (chiM/dof 486). By contrast, z = 1009 gives the same answer at n0 = 1e12 and at 1e18.
  * I checked gmodel against a brute-force Python evaluation of the model on a 3e5 stretch: they agree to about 1e-13 (relative).
* **Stretch averaging.** A single 4e9 stretch carries model sampling noise at blind size (chi^2 distance J about 80 per model), hence the average of four.
* **Tolerances** combine:
  * data noise;
  * stretch sampling, from the four-stretch model against its two-stretch half;
  * z drift, from HLc2003 against HLc4001;
  * a calibration excess term, which came out zero for the chi^2 statistics and 1.85e-5 for the correlation.

  Calibration used seen heights only (X20/X21 heights 1e13-1e19 with 1e10 windows, and the full 1e19 window). There HLc2003 gave chiM/dof 0.92-1.18, chiJ/dof 0.96-1.06, chiD/dof 0.92-0.97, |z_corr| <= 3.1 and |z_eq| <= 1.4.

## 5. Blind results (data/blind_eval.md, data/blind_eval.json)
About 2.26-2.51e9 gaps per window. The MR gates in each window passed.

| window | statistic | data | HLc2003 | tol | NAIVE (HL x exp) | PAIRinf | CRAMER | HLc113 (X21 z) |
|---|---|---|---|---|---|---|---|---|
| 2e17 | chiD (dof 700) | - | 690.2 | 964.9 | 657365 | 8.2e7 | 2.5e8 | 1928 |
| 2e17 | chiJ (dof 700) | - | 736.8 | 987.6 | 4.5e6 | 9.9e7 | 3.7e8 | 4520 |
| 2e17 | chiM (dof 151) | - | 130.3 | 229.4 | 7.9e6 | 2.6e6 | 3.2e8 | 2211 |
| 2e17 | lag-1 corr | -0.013739 | -0.013672 (+6.7e-5) | 1.46e-4 | -0.003919 | -0.003738 | 0 | -0.012481 |
| 2e17 | share g1 = g2 | 0.014059 | 0.014058 (-1.2e-6) | 8.9e-6 | 0.013664 | 0.024027 | 0.025749 | 0.014056 |
| 7e18 | chiD | - | 659.6 | 931.3 | 458478 | 6.9e7 | 2.1e8 | 1702 |
| 7e18 | chiJ | - | 724.4 | 949.5 | 3.5e6 | 8.2e7 | 3.2e8 | 3967 |
| 7e18 | chiM | - | 153.1 | 225.5 | 6.3e6 | 2.1e6 | 2.9e8 | 2153 |
| 7e18 | lag-1 corr | -0.012473 | -0.012437 (+3.7e-5) | 1.44e-4 | -0.003587 | -0.003453 | 0 | -0.011264 |
| 7e18 | share g1 = g2 | 0.013024 | 0.013022 (-1.9e-6) | 8.9e-6 | 0.012674 | 0.022106 | 0.023589 | 0.013020 |
| 1.5e19 | chiD | - | 708.0 | 925.5 | 424590 | 6.6e7 | 2.1e8 | 1725 |
| 1.5e19 | chiJ | - | 727.6 | 943.0 | 3.3e6 | 7.9e7 | 3.0e8 | 3617 |
| 1.5e19 | chiM | - | 132.3 | 224.8 | 6.0e6 | 2.0e6 | 2.9e8 | 2043 |
| 1.5e19 | lag-1 corr | -0.012233 | -0.012200 (+3.3e-5) | 1.44e-4 | -0.003523 | -0.003398 | 0 | -0.011032 |
| 1.5e19 | share g1 = g2 | 0.012824 | 0.012820 (-4.0e-6) | 8.9e-6 | 0.012481 | 0.021734 | 0.023173 | 0.012818 |

* **Data sigma of the correlation:** 2.0-2.1e-5 (jackknife 1.9-2.6e-5).
* **Data sigma of the equal-gap share:** 2.35e-6 (jackknife 2.1-2.3e-6).

## 6. Verdict per rule (all registered)
| rule | test | result |
|---|---|---|
| R1 | null (Cramer, independent gaps) rejected | 3/3, PASS |
| R2 (PRIMARY) | HLc chiD within tolerance | 3/3, PASS |
| R3 | HLc chiJ within tolerance | 3/3, PASS |
| R4 | HLc chiM within tolerance | 3/3, PASS |
| R5 | lag-1 correlation within tolerance | 3/3, PASS |
| R6 | equal-gap share within tolerance | 3/3, PASS |
| R7 | HLc beats NAIVE, PAIRinf and CRAMER by 10x in excess chi^2 (D and J), and NAIVE by 5x in the correlation | 3/3, PASS |
| R8 | sharp: chiD at noise level (<= 812.2) without model allowance | 3/3, PASS (rule needed 2/3) |

Every chi^2 of HLc2003 is at or below its dof, so the joint law of consecutive gaps is matched at noise level on about 2.3e9 gaps per window. The competitors miss by orders of magnitude:
* The naive leading-order HL x exponential form gets the lag-1 correlation wrong by a factor of 3.5 (-0.0035 against -0.0122).
* The pair-truncated inclusion-exclusion puts mass on mod-3-inadmissible pairs.

## 7. Honest notes and post hoc observations (not part of the registered verdict)
* **The correlation residual has one sign in all three windows.** HLc2003 minus data is +6.7e-5, +3.7e-5, +3.3e-5, so the model anticorrelation is slightly too weak, as the 1/z trend predicts.
  * HLc4001, registered only as the z-drift comparator, gives +3.1e-5, +1.8e-6, -1.9e-6. This is consistent with z-convergence.
  * HLc4001's J and D chi^2 values (748-806) are higher than HLc2003's, which fits the larger sampling noise of its two-stretch average.
  * At z = 2003 the model is therefore not fully converged in the correlation. The residual is about 0.25-0.45 of the tolerance.
* **The PAIR tail correction is not testable at z = 2003.** SIEVE2003 without the tail also passes every tolerance. At z = 113 the tail correction helps (chiM 13 against 38 at 1e19f), but it is far from enough.
  * So for gaps, "large z" carries the method, not the pair tail. This differs from X21's residue pairs, where z = 113 plus the tail was enough.
* **Equal-gap share relative to independence** (post hoc, src/posthoc30.py, data/posthoc30.out): data 0.5081, 0.5121, 0.5130 against HLc2003 0.5080, 0.5120, 0.5128 and NAIVE 0.5125, 0.5161, 0.5168.
* **Example dependence ratios at 1.5e19** (statistical relative error about 0.05%):

| cell | data | HLc2003 | NAIVE |
|---|---|---|---|
| R(6,6) | 0.8188 | 0.8188 | 0.8288 |
| R(2,4) | 1.6393 | 1.6401 | 1.6576 |
| R(2,10) | 1.8888 | 1.8889 | 1.8648 |
| R(6,30) | 0.9457 | 0.9465 | 0.9324 |

* **Change of plan before registration.** The original plan was to reuse X21's z = 113. Calibration on seen windows showed it fails, and z = 10007 failed for the sampling-height reason above. Both are documented, and z = 2003 with high-height stretches was chosen before any blind data.
* **The z = 10007 at n0 = 1e12 failure is a real pitfall** for anyone evaluating Granville-type models by sampling a stretch. It may also affect Monte Carlo studies that sieve near small heights with large z, such as the z = 1e4 runs in the grey-literature repository at 1e9-1e13.

## 8. What is rigorous and what is heuristic
* **Rigorous / exact computation:**
  * the prime counts (segmented sieve, cross-checked against deterministic 64-bit Miller-Rabin in and below every window, and pi(1e10));
  * the model expectations for a given stretch (deterministic; checked against brute force);
  * the singular-series arithmetic.
* **Heuristic:**
  * that primes follow the thinned sieve model, which is the content of the Hardy-Littlewood conjecture to all orders;
  * the pair-level tail correction;
  * the 1/z convergence;
  * the Buchstab explanation of the large-z artefact (supported by the measured 0.5% coprime excess, not proved here);
  * the tolerance construction. It uses chi^2 approximations; model sampling noise is estimated from one split; z drift is estimated from one higher z.
* **Not claimed:** any theorem. The test shows that, at 2e17-1.5e19, the k-tuple conjecture summed to all orders through the model predicts the joint consecutive-gap law at the statistical noise level of about 2.3e9 gaps per window.

## 9. Files
* REGISTRATION_x30.md, REGISTRATION_x30.sha256, PREDICTIONS_x30.json, data/registered_files.sha256, data/pred_frozen.json
* Code in src/:
  * gcnt.c: window gap counter
  * mrg.c: MR cross-check
  * gmodel.c, gmodel_big.c: exact model expectations
  * lib30.py: singular series, PAIR, NAIVE, CRAMER
  * pred30.py, eval30.py, calib30.py, evaluate30.py, blind.sh, gate_below.sh, combine.py
  * posthoc30.py: post hoc
* Data:
  * data/blind_*.txt, data/blind_gate_*: blind counts and gates
  * data/calib_*.txt: calibration counts
  * data/model_*.txt: model expectations, including the rejected z = 71, 113, 1009 and 10007 runs, kept
  * data/blind_eval.md, data/blind_eval.json
  * data/novelty_x30.md
