# X25 checks for PAPER_consec_v2.md

Agent X25, 2026-12-18, about 03:10 to 03:25 UTC. Directory /home/bas/tien-experimenten/nacht/x25_paper_v2. Only light computation on stored files (each script under 20 s, `nice -n 19`, `ulimit -v 500000`). No sieving of prime ranges, no writes outside this directory, no network.

## 1. Inputs used
* Counts: x20_consecutive/data/blind_1e13..1e17.txt, x21_consec2/data/blind_1e18.txt, blind_4e18.txt, blind_1e19.txt (last block of each file = whole window).
* Registered predictions: x20_consecutive/PREDICTIONS_x20.json, x21_consec2/PREDICTIONS_x21.json (LOS1, PAIRinf, HLc, tol, registered L).
* Registered (buggy) constants: x20_consecutive/data/los_constants.json, x21_consec2/data/los_constants.json + los_constants_new.json.
* Corrected constants: x24_consec_theory/out/los_constants_fixed.json.
* X24 model and SOE outputs (x24 out/, x21 data/model*.txt) only through X24's own scripts, re-run unchanged.

## 2. Scripts and outputs (all in this directory)
| script | output | what it computes |
|---|---|---|
| regen.py | regen.out, regen_rows.json | all LOS1-dependent numbers, both constant sets, all 49 window-modulus cases |
| tables_v2.py | tables_v2.out | the markdown tables of sections 5.1, 5.2, 6.3 and Appendix A (pasted, not retyped) |
| check_s0c.py | check_s0c.out | independent direct-sum check of S0c(q, v) and c2 for q = 3, 7 |
| check_c2_all.py | check_c2_all.out | the same check of c2 for q = 4, 5, 8, 9, 11, 16 and S0c(16, odd v) |
| sign_pred.py | sign_pred.out | X21's exploratory "predicted" sign counts (LOS1 sign vs HLc sign) with both constant sets |
| small_checks.py | small_checks.out | tail estimate, (LL/L)^3, R-A deviations |
| (X24) hlc2_data.py, re-run unchanged | hlc2_rerun.out | HLc113 and HLc2 against data at 1e15..1e19, z = 113 pair shares |
| (X24) tail2.py, re-run unchanged | tail2_rerun.out | z-drift tables of section 3.2 |

## 3. Method of regeneration (regen.py)
* delta(a,b) = phi^2 N(a,b)/N - 1 over unit cells, from my own parser of the count files (same convention as X20, X21, X22).
* LOS1 = c1 LL/L + c2/L, with L = the registered L of each window (X20: W["L"]; X21: W["L"]).
* **Gate:** recomputing LOS1 with the registered constants reproduces the registered LOS1 in every cell of every window and modulus exactly (max difference 0.00e+00). So the only change between v1 and v2 is the constants.
* Constants that differ (max |c2_fixed - c2_registered|): q = 7: 3.9416; q = 3, 4, 5, 8, 9, 11, 16: 0.0000 (q = 9, 11 differ by 1e-14).
* E_X = RMS over cells of (delta_X - delta_data); wrong-sign counts by comparing signs cell by cell; share(i) = sum (PAIRinf - LOS1)(HLc - LOS1) / sum (HLc - LOS1)^2 (X22's decomp.py definition), with the registered PAIRinf and HLc.
* d1 term (post hoc): 0.375 (1 - phi [a = b]) (LL/L)^2 added to fixed LOS1.

## 4. Regenerated numbers

### 4.1 q = 7, per window (registered constants -> corrected constants)
| window | E_LOS1 | E_LOS1/E_HLc | wrong-sign cells vs data | share(i) |
|---|---|---|---|---|
| 1e13 | 6.91e-2 -> 1.47e-2 | 116.5 -> 24.8 | 8 -> 0 of 36 | 0.88 -> 0.50 |
| 1e14 | 6.39e-2 -> 1.29e-2 | 118.7 -> 23.9 | 8 -> 0 | 0.89 -> 0.52 |
| 1e15 | 5.95e-2 -> 1.14e-2 | 104.7 -> 20.0 | 8 -> 0 | 0.90 -> 0.54 |
| 1e16 | 5.57e-2 -> 1.01e-2 | 106.4 -> 19.3 | 8 -> 0 | 0.90 -> 0.55 |
| 1e17 | 5.25e-2 -> 9.10e-3 | 112.5 -> 19.5 | 8 -> 0 | 0.91 -> 0.56 |
| 1e18 | 4.96e-2 -> 8.24e-3 | 317.7 -> 52.8 | 8 -> 0 | 0.91 -> 0.57 |
| 4e18 | 4.79e-2 -> 7.73e-3 | 409.7 -> 66.0 | 8 -> 0 | 0.91 -> 0.57 |
| 1e19 | 4.70e-2 -> 7.50e-3 | 396.8 -> 63.3 | 8 -> 0 | 0.91 -> 0.58 |

E_LOS1 registered / corrected: 4.69 to 5.77 (round 1), 6.02 to 6.26 (round 2).
In every window PAIRinf and HLc have 0 wrong-sign cells for q = 7.

### 4.2 q = 16
Every number identical: E_LOS1 1.83e-2, 1.71e-2, 1.64e-2; ratios 106.9, 105.0, 106.2; wrong signs 8/64 in each window; share 0.99. Reason (code reading, confirmed numerically): c2(16; a, b) uses S0c(16, v) only for even v (v = b - a, w with w + a odd, and v2 - v1, all even for odd a, b); these come from characters mod 8, 4, 2, which X20's routine builds correctly. S0c(16, odd v) in the registered file is wrong by up to 0.1756 against direct sums (corrected file: 0.0006), but never enters c2.

### 4.3 Ranges over all cases (corrected constants)
* Round 1, E_LOS1/E_HLc: 19.3 (1e16, q = 7) to 78.2 (1e13, q = 4). v1: 25.0 (1e17, q = 5) to 118.7 (1e14, q = 7).
* Round 2, E_LOS1/E_HLc: 52.8 (1e18, q = 7) to 1004.3 (1e19, q = 4). v1: 76.2 (1e19, q = 9) to 1004.3.
* Unchanged (no LOS1): round 1 E_PAIRinf/E_HLc 9.0 to 31.2, E_HLc/sigma 1.78 to 4.56, E_HLc 9.75e-5 to 5.93e-4; round 2 E_PAIRinf/E_HLc 17.8 to 409.3, E_HLc/sigma 0.10 to 1.28, E_HLc 4.12e-6 to 2.25e-4.
* E_LOS1/E_PAIRinf for q = 7 with corrected constants: 1.31 to 1.37 (round 1), 1.39 (round 2).

### 4.4 Registered rules, re-evaluated post hoc (verdicts stay as registered)
* X20 R2: sign agreement 340/380 = 0.8947 with registered constants (FAIL, as registered); 380/380 with corrected constants. All diagonal cells negative in both.
* X20 R3: 25/25 with both. The q = 7 diagonal mean of delta_data - LOS1 is identical (-0.01833, -0.01628, -0.01466, -0.01324, -0.01197 for 1e13..1e17): the corrected and registered c2(7) have the same diagonal mean even though the registered diagonal entries were not constant.
* X20 R5: 25/25 with both. X21 S3: 24/24 with both.
* X21 exploratory sign counts: q = 7 observed 8 -> 0 of 36 in all three windows; q = 11: 6, 6, 4 (unchanged); q = 16: 8, 8, 8 (unchanged). HLc-based prediction (sign_pred.out): q = 7 8 -> 0 in all eight windows; q = 11 and 16 unchanged. PAIRinf has 2 wrong-sign cells for q = 11 at 1e19, otherwise 0. HLc has 0 everywhere.
* X21 registered separation |HLc - LOS1| for q = 7, in units of the frozen tol: 75.1 -> 12.4 (1e18), 72.5 -> 11.7 (4e18), 70.8 -> 11.2 (1e19).

### 4.5 Pair-level share (section 7), corrected constants, registered predictions
q = 3: 0.59-0.61 (round 1), 0.56 (round 2); q = 4: 0.61, 0.60; q = 5: 0.35-0.38, 0.33-0.34; q = 7: 0.50-0.56, 0.57-0.58 (v1 0.88-0.91); q = 8: 0.76-0.78, 0.74; q = 9: 0.63; q = 11: 0.77; q = 16: 0.99. With X24's z = 113 HLc at 1e15..1e17 instead of the registered z = 23 HLc (hlc2_rerun.out): q = 7 0.55-0.57, round 2 0.57-0.58.

### 4.6 Example cells (q = 7)
| window | cell | data | HLc | PAIRinf | LOS1 registered | LOS1 corrected |
|---|---|---|---|---|---|---|
| 1e13 | (4,1) | +0.0908 | +0.0913 | +0.0745 | -0.0213 | +0.0842 |
| 1e13 | (1,1) | -0.2928 | -0.2918 | -0.2879 | -0.2646 | -0.2748 |
| 1e15 | (4,1) | +0.0793 | +0.0798 | +0.0669 | -0.0164 | +0.0751 |
| 1e19 | (4,1) | +0.0649 | +0.0647 | +0.0564 | -0.0102 | +0.0620 |
| 1e19 | (1,1) | -0.2204 | -0.2205 | -0.2173 | -0.2027 | -0.2097 |

### 4.7 Post hoc d1 comparison
E_LOS1fixed / E_(LOS1fixed + d1 term) against data: q = 3: 2.52-2.80; 4: 2.73-3.09; 5: 1.71-1.96; 7: 1.18-1.20; 8: 2.25-2.63 (8 windows each); 9: 1.08-1.09; 11: 0.99; 16: 1.03 (3 windows each).

## 5. Independent check of the corrected constants (check_s0c.py, check_c2_all.py)
Own implementation, not importing X20 or X24 code: s(t) = S_q({0,t}) - 1 with S_q({0,t}) = [2 if q odd and t even, 0 if q odd and t odd, 1 if q even] × C2 / prod_{odd p | q} (p(p-2)/(p-1)^2) × prod_{odd p | t, p ∤ q} (p-1)/(p-2), C2 = 0.6601618158 (twin-prime constant); smallest-prime-factor table to 2.6e5; S_0(q, v; H) = sum_{t >= 1, t = v (q)} s(t) e^{-t/H}, truncated at t = 32 H.
* Validation on q = 3 (unaffected): S0c(3,1), S0c(3,2) at H = 8000: -0.55837, +0.19209 against stored -0.55847, +0.19226. v = 0 after adding (phi/2q) log H: +0.07060 against the closed form +0.07048.
* q = 7, H = 2000 / 4000 / 8000 vs corrected vs registered (v = 1..6):
  * direct H = 8000: -1.16741, +0.03368, -0.49540, +0.21673, -0.31160, +0.88975;
  * corrected (X24): -1.16778, +0.03380, -0.49499, +0.21700, -0.31179, +0.88979 (max difference 4.1e-4);
  * registered (X20): -0.68605, +0.09938, -0.40034, -0.33031, -0.18746, +0.67081 (max difference 0.55).
  * v = 0: +0.40765 (after the log term) against the closed form +0.40731.
* c2(7) rebuilt from the direct sums with my own copy of the c2 formula (LOS (2.20) as implemented by X20): max |direct - corrected| = 0.0029, max |direct - registered| = 3.9403. Direct values, rows 1 and 4: (1,1) +0.271, (1,2) -3.518, (1,3) +3.106, (1,4) -0.933, (1,5) +2.269, (1,6) -1.195, (4,1) +0.821, (4,2) -2.643, (4,3) +3.983, (4,4) +0.270, (4,5) -5.536, (4,6) +3.106 (X24 table: +0.2701, -3.5203, +3.1071, -0.9304, +2.2699, -1.1964, +0.8224, -2.6440, +3.9835, +0.2701, -5.5391, +3.1071).
* Other moduli, max |direct - registered = corrected| for c2: q = 4: 1e-4; 5: 0.0026; 8: 0.0024; 9: 0.0085; 11: 0.0164; 16: 0.0133. These residuals are of the size q × O(1/H) expected from the smoothed-sum remainder; the bug produced O(1) differences.

## 6. X24 numbers re-checked
* hlc2_data.py re-run unchanged (hlc2_rerun.out): reproduces RESULTS_x24 table 3.2. |HLc2 - HLc| = 8.8e-6 to 6.4e-5. HLc2 better than HLc113 for q = 7 in all six windows (1.48 vs 1.76, 1.46 vs 1.77, 1.59 vs 1.65, 1.36 vs 1.56, 0.97 vs 1.17, 1.07 vs 1.18, units 1e-4); not uniformly for q = 3, 4, 8.
* E_LOS1fixed / E_HLc113 for q = 7: 65, 57, 55 (1e15..1e17, post hoc z = 113), 53, 66, 63 (round 2). **RESULTS_x24 and CORRECTION_20261218_q7.md say "60 to 80"; correct is 53 to 66** (and 19 to 25 against the registered round 1 HLc at z = 23). Conclusion (R5, S3 still pass) unaffected.
* tail2.py re-run unchanged (tail2_rerun.out): z-drift 23 -> 113 reduction factor HLc -> HLc2 is 2.5 (q = 3, L = 29.9) to 10.9 (q = 4, L = 43.7), not "3 to 11"; 71 -> 113 factor 1.4 to 5.2 (X24: "1.5 to 5"), HLc2 71 -> 113 drift 3.7e-6 to 2.3e-5 over all L (3.7e-6 to 1.3e-5 at L = 43.7; X24: "4e-6 to 1.4e-5"). Minor; the paper uses the re-run values. PAIR113 recomputed by soez.c matches the stored pair_z113.json to 1e-9.
* Tail estimate (small_checks.out): (4/3)(1.5)^3 e^{-2z/43}/(43^2 log z) = 2.7e-6 (z = 113), 2.1e-5 (z = 71), 2.7e-4 (z = 23). Matches X24's 3e-6, 2e-5, 3e-4. The formula is stated for z ≳ H, so the z = 23 value is indicative only.
* (LL/L)^3 = 1.46e-3 at L = 29.94 and 6.44e-4 at L = 43.75 (ratio 2.27), consistent with X24's (Lam/H)^3 column (1.5e-3, 6.6e-4 to 6.8e-4).
* R-A: `sha256sum -c REGISTRATION_x24.sha256` OK (registration, u3sum.c, fit_u3.py, lsq.py). Registration mtime 03:02:59.04; u3_Q3/Q5/Q6 outputs and fits 03:03:04.9 to 03:03:13.3, after it. Fitted A_00 vs (3/8) theta^2: Q = 1 +0.38%, Q = 2 +0.90%, Q = 4 +2.56% (identification set); Q = 3 +3.76%, Q = 5 -0.05%, Q = 6 +3.95% (registered test; bands 4%, 4%, 6%). R-A4: Q = 3 max off-class |A|/A_00 = 0.259 (pass), Q = 5 = 1.066 (class (3,1), fail).
* Not re-checked: the SOE-vs-HLc113 table (THEORY_x24 3.1), the lifted-modulus table (3.3), the free T3 fits, and the algebra of d1 (re-read, not re-derived independently). These are quoted in the paper with attribution to X24.

## 7. Further problems found (beyond the q = 7 bug)
1. "60 to 80" for the corrected q = 7 ratio (CORRECTION note, RESULTS_x24): should be 53 to 66 (z = 113) and 19 to 25 (registered round 1, z = 23).
2. X24's pair-level share 0.55 to 0.58 for q = 7 is for the z = 113 model; against the registered round 1 predictions it is 0.50 to 0.56.
3. X24's statement "R_3(h) ~ (3/8) h log^2 h" does not fix the normalisation. From the anchored sum U ~ (3/8) log^2 H, summing over unordered triples in [1, h] gives (3/8) h log^2 h; with the ordered-tuple convention of Montgomery-Soundararajan's R_3 it is (9/4) h log^2 h. The paper states both and flags it [check].
4. The d1 term improves LOS1 against data for q <= 8 (1.2 to 3.1 times) but not for q = 9, 11, 16 (0.99 to 1.09). X24 only reported q <= 8. Not a contradiction (d2, d3 unknown and of the same order), but it limits the practical value of d1 alone.
5. Minor ranges in X24's tail statements (section 6 above).
6. Version 1 abstract: "the exact evaluation of LOS's own retained terms ... already fixes all sign errors of the first-order law for q = 7, 11, 16" was wrong for q = 7 (no sign errors with correct constants); for q = 11 it misses 2 cells at 1e19.
7. The registered comparator constants were never independently checked before registration; the corrected ones now are (section 5).
