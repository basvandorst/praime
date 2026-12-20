# X21 registration: round 2 blind test of the all-orders Hardy-Littlewood (sieve-model) prediction for consecutive-prime residue biases

Agent X21, 2026-12-18. Written before any of the blind windows below was sieved (no file data/blind_*.txt exists at registration time). Registration time = mtime of this file / its .sha256 (UTC).

## 1. Frozen model (PRIMARY: HLc, z = 113)
Notation: delta(a,b) = phi(q)^2 N(a,b)/N - 1 over consecutive primes (p_n, p_{n+1}) with both residues units mod q; triples delta(a,b,c) = phi(q)^3 N(a,b,c)/N - 1. L = log of the window midpoint.
* SIEVE(z): expected counts in the random sieve model (integers coprime to all primes <= z are prime independently with probability 1/(L prod_{p<=z}(1-1/p))), summed exactly by the forward recursion of X20 (src/model3.c, an extension of X20's model2.c to q = 3,4,5,7,8,9,11,16 and triples mod 3,4,5) over the stretch [1e12, 1e12 + 2e9).
* Pair tail: HLc = SIEVE(113) + PAIR(S_inf) - PAIR(S_113), with PAIR = the pair-truncated LOS heuristic with exact singular series (X20's pairmodel.py, unchanged; src/pairtail.py wrapper).
* Triple tail (new, "Markov" pair-level correction): TC = SIEVE_T(113)(a,b,c) x (1 + e(a,b) + e(b,c)), e = (1 + d_PAIRinf)/(1 + d_PAIR113) - 1, renormalised.
* SECONDARY variants (reported, rule S8 only): HLc71 / TC71 (same with z = 71, X20's post-hoc choice), HLc23 (X20's registered model, re-evaluated on a stretch).
* Comparators: LOS1 (paper's c1 loglog L/L + c2/L, local form; constants for q = 9, 11, 16 computed with X20's los.py via src/los2.py, row sums vanish to 1e-14), PAIRinf (pair-truncated LOS heuristic).

Why z = 113: it is the largest z I validated cheaply, chosen before any blind data:
* stretch sampling error (two disjoint 2e9 stretches, z = 71): 5e-7 (q = 3) to 1.2e-5 (q = 11) RMS, far below sigma_cell;
* pair z-drift of the tail-corrected value 71 -> 113: 1e-5 to 9e-5 RMS (included in u below);
* on X20's blind data (1e13..1e17, now known) z = 113 fits at least as well as z = 71: pairs E/sigma_cell <= 1.47 (25/25), triples TC113 E/sigma_cell <= 1.47 (15/15). These calibration tables are in data/calib_x20blind_z113.json (z = 71: data/calib_x20blind.json).
* Caveat stated in advance: the triple model is NOT converged in z. TC71 -> TC113 moves by 1.8e-4 to 2.2e-4 RMS at the new heights (about 3 sigma_cell), and an internal check shows the Markov tail correction explains only about 10% of the z = 23 -> 71 change of SIEVE_T (3.0e-3 -> 2.75e-3 residual for q = 3). The triple tolerance includes this drift.

## 2. Blind windows and statistics
* Windows [X, X + 1e11) for X = 1e18, 4e18, 1e19 (about 2.3-2.4e9 consecutive pairs each). None of these has been computed in this programme.
* Pairs mod q = 3, 4, 5, 7, 8 and fresh moduli q = 9, 11, 16 (24 pair cases); triples mod 3, 4, 5 (9 triple cases).
* Sieve: src/cnt.c (new: bit-segmented, base-prime bitset to sqrt(hi), pair tables per modulus via residue mod 55440). Run order and commands: src/blind.sh.

## 3. Gates (already passed unless marked)
* pi(10^10) = 455052511 reproduced by src/cnt.c (data/gate_pi1e10.txt). PASSED.
* cnt.c equals X20's pairs.c on [1e17, 1e17+1e6) in all P (3,4,5,7,8) and T (3,4,5) cells (data/xcheck_1e17_1e6.txt). PASSED.
* Miller-Rabin (12 bases, deterministic for 64-bit; src/mr2.c) vs sieve on [X - 2e6, X - 1e6) for each X: prime counts 24005, 23195, 22923, and all residue-pair (8 moduli) and triple tables equal. PASSED.
* TO DO after registration: MR vs sieve on [X, X + 1e6) of each blind window, all classes. A mismatch voids that window.

## 4. Numeric tolerances (frozen; derived from X20's blind 1e13..1e17 data, not from the known range)
* c_pair = max over X20's 25 blind cases of sqrt(max(0, E_HLc113^2 - sigma_cell^2))/phi(q) = 2.950e-5.
* c_triple = same for triples with phi(q)^1.5 = 2.944e-5.
* sigma_cell = phi(q)/sqrt(N_pairs) (triples: phi(q)^1.5/sqrt(N)). u = sqrt(u_sampling^2 + u_zdrift^2), u_sampling = RMS(z=71 stretch n0=3.14e12 minus n0=1e12), u_zdrift = RMS(HLc71 - HLc113) (triples: TC71 - TC113).
* tol = 3 sqrt(sigma_cell^2 + (c_pair phi(q))^2 + u^2); triples tol_T = 3 sqrt(sigma_cell^2 + (c_triple phi^1.5)^2 + u_T^2). Values per case: data/pred_table.md and PREDICTIONS_x21.json (tol computed with the expected N; the evaluation recomputes sigma_cell from the observed N but uses the frozen tol).
* E_X = RMS over all unit cells of (delta_X - delta_data).

## 5. PASS/FAIL rules
* S1: RMS bias > 50 sigma_cell in all 24 pair cases.
* S2 (PRIMARY): E_HLc <= tol in >= 22 of 24 pair cases and E_HLc <= 2 tol in all 24.
* S2s (sharp): E_HLc <= 2 sqrt(sigma_cell^2 + u^2) in >= 20 of 24 (calibration: E/sigma <= 1.47 in 25/25).
* S3: E_HLc < E_LOS1/10 in >= 22/24.
* S4: E_HLc < E_PAIRinf/4 in >= 22/24.
* S5 (triples): E_TC <= tol_T in >= 8/9 and <= 2 tol_T in all 9.
* S6 (triples, tail correction helps): E_TC < E_TS113 (uncorrected sieve) in >= 7/9. (Calibration: 14/15.)
* S7 (fresh moduli 9, 11, 16 only): E_HLc <= tol in >= 8/9.
* S8 (secondary): HLc71 <= tol in >= 22/24.
* Exploratory, reported: number of cells where LOS1 has the wrong sign relative to the data, against the count predicted from HLc (q = 7: 8/36, q = 11: 4-6/100, q = 16: 8/64, others 0); share of consecutive primes with equal last digit (q = 5 diagonal).
Evaluation code: src/evaluate21.py (unchanged after registration; any further analysis goes in new files labelled post hoc).

## 6. Expected separations (stated before computing)
Predicted share of equal last digits: 1e18 HLc 0.21145 (LOS1 0.21424, PAIRinf 0.21331); 4e18 0.21247 (0.21510, 0.21424); 1e19 0.21311 (0.21565, 0.21482). Null 0.25.
In tolerance units, |HLc - LOS1| = 12 to 75 tol, |HLc - PAIRinf| = 3.1 to 11.5 tol (smallest for q = 16 and q = 8), |HLc - HLc23| = 0.4 to 0.65 tol (not separable at the tolerance level, separable at the sharp level for q = 3,4,5), |HLc - HLc71| <= 0.09 tol (not separable). Triples: |TC - LOS1| = 9 to 16.5 tol, |TC - TS113| <= 0.19 tol and |TC - TC71| <= 0.30 tol (the triple tail correction is NOT testable at tolerance level; S6 tests it only directionally).
Full table (data/pred_table.md):

| window | q | L | exp. pairs | sigma_cell | u_model | tol | RMS|HLc| | sep LOS1 | sep PAIRinf | sep HLc23c | sep HLc71 | sep SIEVE113 | LOS1 wrong-sign cells (pred.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e18 | 3 | 41.447 | 2.41e+09 | 4.1e-05 | 1.3e-05 | 2.2e-04 | 0.0586 | 21.7 tol | 9.5 tol | 0.65 tol | 0.06 tol | 0.35 tol | 0/4 |
| 1e18 | 4 | 41.447 | 2.41e+09 | 4.1e-05 | 1.2e-05 | 2.2e-04 | 0.0549 | 20.8 tol | 8.3 tol | 0.57 tol | 0.05 tol | 0.34 tol | 0/4 |
| 1e18 | 5 | 41.447 | 2.41e+09 | 8.1e-05 | 2.5e-05 | 4.4e-04 | 0.1016 | 17.0 tol | 11.5 tol | 0.59 tol | 0.06 tol | 0.31 tol | 0/16 |
| 1e18 | 7 | 41.447 | 2.41e+09 | 1.2e-04 | 4.6e-05 | 6.6e-04 | 0.1253 | 75.1 tol | 9.0 tol | 0.56 tol | 0.07 tol | 0.26 tol | 8/36 |
| 1e18 | 8 | 41.447 | 2.41e+09 | 8.1e-05 | 3.0e-05 | 4.4e-04 | 0.0834 | 13.5 tol | 4.5 tol | 0.41 tol | 0.07 tol | 0.26 tol | 0/16 |
| 1e18 | 9 | 41.447 | 2.41e+09 | 1.2e-04 | 5.0e-05 | 6.6e-04 | 0.1401 | 17.6 tol | 8.2 tol | 0.46 tol | 0.07 tol | 0.29 tol | 0/36 |
| 1e18 | 11 | 41.447 | 2.41e+09 | 2.0e-04 | 9.6e-05 | 1.1e-03 | 0.1779 | 25.8 tol | 9.6 tol | 0.58 tol | 0.09 tol | 0.21 tol | 6/100 |
| 1e18 | 16 | 41.447 | 2.41e+09 | 1.6e-04 | 5.8e-05 | 8.8e-04 | 0.1257 | 20.8 tol | 3.4 tol | 0.41 tol | 0.07 tol | 0.20 tol | 8/64 |
| 4e18 | 3 | 42.833 | 2.33e+09 | 4.1e-05 | 1.3e-05 | 2.2e-04 | 0.0570 | 20.5 tol | 9.0 tol | 0.65 tol | 0.06 tol | 0.34 tol | 0/4 |
| 4e18 | 4 | 42.833 | 2.33e+09 | 4.1e-05 | 1.1e-05 | 2.2e-04 | 0.0534 | 19.6 tol | 7.9 tol | 0.56 tol | 0.05 tol | 0.32 tol | 0/4 |
| 4e18 | 5 | 42.833 | 2.33e+09 | 8.3e-05 | 2.3e-05 | 4.4e-04 | 0.0988 | 15.9 tol | 10.9 tol | 0.57 tol | 0.05 tol | 0.30 tol | 0/16 |
| 4e18 | 7 | 42.833 | 2.33e+09 | 1.2e-04 | 4.4e-05 | 6.6e-04 | 0.1219 | 72.5 tol | 8.5 tol | 0.54 tol | 0.07 tol | 0.25 tol | 8/36 |
| 4e18 | 8 | 42.833 | 2.33e+09 | 8.3e-05 | 2.9e-05 | 4.4e-04 | 0.0812 | 12.8 tol | 4.3 tol | 0.40 tol | 0.06 tol | 0.25 tol | 0/16 |
| 4e18 | 9 | 42.833 | 2.33e+09 | 1.2e-04 | 4.8e-05 | 6.6e-04 | 0.1361 | 16.6 tol | 7.7 tol | 0.45 tol | 0.07 tol | 0.28 tol | 0/36 |
| 4e18 | 11 | 42.833 | 2.33e+09 | 2.1e-04 | 9.1e-05 | 1.1e-03 | 0.1726 | 24.3 tol | 9.0 tol | 0.55 tol | 0.08 tol | 0.21 tol | 6/100 |
| 4e18 | 16 | 42.833 | 2.33e+09 | 1.7e-04 | 5.6e-05 | 8.8e-04 | 0.1221 | 19.4 tol | 3.3 tol | 0.40 tol | 0.06 tol | 0.19 tol | 8/64 |
| 1e19 | 3 | 43.749 | 2.29e+09 | 4.2e-05 | 1.3e-05 | 2.2e-04 | 0.0560 | 19.7 tol | 8.7 tol | 0.65 tol | 0.06 tol | 0.33 tol | 0/4 |
| 1e19 | 4 | 43.749 | 2.29e+09 | 4.2e-05 | 1.1e-05 | 2.2e-04 | 0.0525 | 18.9 tol | 7.6 tol | 0.56 tol | 0.05 tol | 0.32 tol | 0/4 |
| 1e19 | 5 | 43.749 | 2.29e+09 | 8.4e-05 | 2.3e-05 | 4.4e-04 | 0.0970 | 15.3 tol | 10.5 tol | 0.56 tol | 0.05 tol | 0.29 tol | 0/16 |
| 1e19 | 7 | 43.749 | 2.29e+09 | 1.3e-04 | 4.2e-05 | 6.6e-04 | 0.1197 | 70.8 tol | 8.1 tol | 0.53 tol | 0.06 tol | 0.24 tol | 8/36 |
| 1e19 | 8 | 43.749 | 2.29e+09 | 8.4e-05 | 2.8e-05 | 4.4e-04 | 0.0799 | 12.3 tol | 4.1 tol | 0.40 tol | 0.06 tol | 0.25 tol | 0/16 |
| 1e19 | 9 | 43.749 | 2.29e+09 | 1.3e-04 | 4.7e-05 | 6.7e-04 | 0.1335 | 15.9 tol | 7.4 tol | 0.44 tol | 0.07 tol | 0.27 tol | 0/36 |
| 1e19 | 11 | 43.749 | 2.29e+09 | 2.1e-04 | 8.8e-05 | 1.1e-03 | 0.1693 | 23.4 tol | 8.6 tol | 0.53 tol | 0.08 tol | 0.20 tol | 4/100 |
| 1e19 | 16 | 43.749 | 2.29e+09 | 1.7e-04 | 5.4e-05 | 8.8e-04 | 0.1199 | 18.6 tol | 3.1 tol | 0.38 tol | 0.06 tol | 0.19 tol | 8/64 |

| window | q (triples) | sigma_cell | u_model | tol | sep LOS1 | sep TS113 (no tail) | sep TC71 | Markov check: z23->z71 change, residual after Markov propagation |
|---|---|---|---|---|---|---|---|---|
| 1e18 | 3 | 5.8e-05 | 1.9e-04 | 6.5e-04 | 11.3 tol | 0.17 tol | 0.29 tol | 3.04e-03 -> 2.75e-03 |
| 1e18 | 4 | 5.8e-05 | 1.8e-04 | 6.1e-04 | 11.5 tol | 0.17 tol | 0.29 tol | 2.22e-03 -> 1.98e-03 |
| 1e18 | 5 | 1.6e-04 | 1.8e-04 | 1.0e-03 | 16.5 tol | 0.19 tol | 0.18 tol | 2.14e-03 -> 1.95e-03 |
| 4e18 | 3 | 5.9e-05 | 2.1e-04 | 7.0e-04 | 10.0 tol | 0.15 tol | 0.30 tol | 3.07e-03 -> 2.75e-03 |
| 4e18 | 4 | 5.9e-05 | 1.9e-04 | 6.5e-04 | 10.2 tol | 0.15 tol | 0.29 tol | 2.24e-03 -> 1.96e-03 |
| 4e18 | 5 | 1.7e-04 | 2.0e-04 | 1.0e-03 | 15.2 tol | 0.18 tol | 0.19 tol | 2.19e-03 -> 1.99e-03 |
| 1e19 | 3 | 5.9e-05 | 2.2e-04 | 7.3e-04 | 9.2 tol | 0.14 tol | 0.30 tol | 3.09e-03 -> 2.75e-03 |
| 1e19 | 4 | 5.9e-05 | 2.0e-04 | 6.8e-04 | 9.5 tol | 0.14 tol | 0.30 tol | 2.25e-03 -> 1.96e-03 |
| 1e19 | 5 | 1.7e-04 | 2.0e-04 | 1.1e-03 | 14.4 tol | 0.17 tol | 0.19 tol | 2.22e-03 -> 2.02e-03 |

## 7. Hashes of the registered code and inputs (sha256)
```
99dfa22d1e3e5423b41bfe5525143caceb4363edc6067768262fa8ac1bf8870b  src/cnt.c
c44386568153f8a29b1dd7afca4a4911cb2b002d6b88e69c4814e289909fd56b  src/mr2.c
13d02cf3956382c2ed0a81f76edf42975f66cda3b17395207eb5125211555d3d  src/model3.c
7ad7b34fef3e0ee2fabf32583253e5d2e8b3aaa43c7806ec6ba20d10a56a141c  src/pairmodel.py
54a54fdd178f486a3fbe67f50323c5fa97460bd223fa5fd627cea23efc48a1ac  src/pairtail.py
7b339303812c3e4cdb9deb025ef85ca3eebf8bc46ba2f06d923feb3aae1c83f4  src/los.py
8decd38d406b4e0db97c9de2bc367d4df676e097618abd255c395fae1878683b  src/los2.py
9480e509358b892afabc548625ecaac540fd8edb2d3ab8c27836b7207920a19c  src/lib21.py
7a8b10447ab5b567e56023be17e46c08ddcc9b1ae7dd39085088e70b9a913d8c  src/calib.py
821d0daf01199dd95f031c774c70cf424f987a3b0daaab0f289cf44cc49a3acf  src/calibz.py
e83e35143d7ff42243700a6fdef9a17a92c08716832a3f3fa2a1ff4f569f175a  src/predict21.py
c7eedb8bd44cb9cb3be65dfaab60d20bdac1ff9ca18bd6de0c67003c4a8e3242  src/evaluate21.py
69d11b7f65ec91810b325b8583f170b73311a4340b0ce8d02d7a798519377704  src/blind.sh
c41fdc651a8a6fc140bc2f8c1e6ce9d26daa4fe093c7230e020c670de1d8f1f8  src/gate_below.sh
64ba24ec441b4b44298fb5400d995876df745f4575487ddfb19ea8f8fd88d732  PREDICTIONS_x21.json
e0ca9a059504180220d3e06676a364779ebc96e8e4b649535b6a9024db339635  data/modelB_z71_n1e12.txt
9d668cc68a8951e192428093f9ad818b3849a94bb31324d439672d5476453b71  data/modelC_z71_n3e12.txt
aee33ca2802f724b82cb38e404a71f0e06d884432ad2521a967f7bdda4b95d15  data/modelD_z113_n1e12.txt
410ca770e747af9dc7b62c8fd3fb349686755fcab9c4c54d797dd77f0edfe048  data/modelE_z23_n1e12.txt
9e5197b32bffb5654052d1b0458c24e1519f187a72dce836dbb788760aa15216  data/modelA_z71_x20heights.txt
10576df14cb537c1a299836c03a3858a65b30cb8b3d7d8a25d5e085045a69c3e  data/modelF_z113_x20heights.txt
ff388f3c99c8bb5f951fefc0bd785fe4b36bcc2c3eaa57c82a2cef1ee2acb491  data/pair_z23.json
1f263af33bac709cc921a0dd1de01a033934eb0322ac8679df35ccb14d51a02a  data/pair_z71.json
f755474e6585056fc273fa9b49b31faea71af3f5d7544f253b66299cbd160fe2  data/pair_z113.json
069e0110f416c75ee4c323396706a164e75dcee8cfc40e4b44fc2381f42a713f  data/pair_zinf.json
53b5d4b2a8fb86bc0c180207f0feff35cfcd76158ed19278a003fb0af56ea3ac  data/los_constants.json
60509aca8ce69dec364c0cf2e72705c925d8ca579ceeab60232185f498e24fa3  data/los_constants_new.json
d18aa2f892018cb1351cabee9c7acd9a14f2026d0a8b838b1c30218b3ffbf1e6  data/calib_x20blind.json
4659be59326ad8be27c8a06358a7096a74de5890397edc59f0908b844cd3089b  data/calib_x20blind_z113.json
b589d7f77310eccd639aa7a381c47c856bb0c8ef739b49672590b7481fc87c2d  data/pred_table.md
```
