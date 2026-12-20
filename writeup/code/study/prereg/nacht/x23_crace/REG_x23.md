# X23 registration: blind race c = 3 (M_const) vs c = a2 + b2/log x (M_ab2) on denoised kappa with hl17 T4

Registered 2026-12-18 (time = mtime of REG_x23.sha256). Nothing below may be edited after registration; corrections go
in new dated files.

## Status at registration

* Fresh x, fixed order: 140000000, 180000000, 250000000, 320000000, 360000000, 400000000. NO prime data of any kind
  (energy5, lin, psi, sieve) exists at these x, in this directory or (per the brief) anywhere in the programme.
  X18's hl7 theory files at 1.4e8 and 1.8e8 exist (theory only) and serve only as a no-weight cross-check of T4.
* The only theory run started before registration: queue_hl.sh (hl17 at 140000000 started 02:25:13, theory only).
* Engines are byte copies (sha256 below): energy5.c and lin.c from X15, hl17.c from X17. Compiled: gcc -O2 (energy5,
  lin), gcc -O2 -march=native (hl17).
* Gates (done 02:24-02:25, known x only): energy5 at 4194304 gives kappa 0.262459914 (file identical to X15 gate/e22.txt);
  lin 4194304 2310 1024 identical to X15 lin_train/l4194304_2310.txt; hl17 16777216 1024 424242 identical to X17
  val/hl17_16777216.txt in every byte.

## Per-x prediction pipeline (mkpred23.py, from hl/hl17_{x}.txt only)

* hl17 x 1024 seed = (x mod 1000003) + 1717, ulimit -v 1300000, nice 10 (queue_hl.sh).
* D_th = smooth diagonal diag_th(x) (tab15.py, as X15). T3 = n3x2_hl/D_th, W1 = 2 sumS2W/D_th (identical sums to hl7),
  T4 = (d4cf_est + eps (d4cf_est + sumS2W2))/D_th, eps = 0.307494878758893164/C4p - 1 (X17 C4p correction),
  se_T4 = d4cf_se/D_th. m0 = 1 + T3 + T4.
* Model constants frozen exactly as X15 (copied from X15 PRED files): K = 1.8246993251660262, a2 = 1.2085420693742845,
  b2 = 27.694758897343146, B2 = 48.303310830749524, c02 = 2.81683716561643, sig_dev2 = 0.001776010289256257; models
  M_const (c = 3), M_ab2, M_B2, M_c02, M_ab_x5 (X5 constants). pred_m = m0 + c_m(x) W1.
* sigma^2 = sig_dev2^2 + se_T4^2 + (|m0 + 3 W1 - 1| 5e-4)^2 + (6.5/sqrt x)^2 (X15 formula, se_T4 from hl17).
  sigma_raw as X15 with 0.0045 in place of sig_dev2 (secondary only).
* PRED_{x}.json written, sha256 -> PRED_{x}.sha256, chmod a-w, BEFORE energy5/lin at that x (queue_data.sh).

## Measurement (per x, after its PRED is registered)

* energy5 x data/e{x} 22 and lin x 2310 1024 > data/l{x}_2310.txt (ulimit -v 700000, nice 10). At most one hl17 and one
  energy5/lin at the same time.
* kappa_c = kappa - (V - K x^2/D), V = sumElin2/D, D = exact data diagonal (X15 correction, lam = 1, Q0 = 2310).
* c_corr = (kappa_c - m0)/W1.

## Stopping rule (fixed now)

* hl17 of a further x is started only if UTC < 04:15 (queue_hl.sh). Data of an x is started only if UTC < 04:35
  (queue_data.sh). Any data run still unfinished at 04:50 UTC is killed by PID and that x is "not computed".
* The verdict uses all x whose data completed (n of them), in the registered order.

## Decision rule (verdict23.py = X15 verdict15b.py with only the x list, limit table to n = 6 and output file changed)

* Gate: sumR relerr < 1e-12 at every completed x.
* PRIMARY: chi2_m = sum ((kappa_c - pred_m)/sigma)^2. A model is REJECTED if chi2_m exceeds the 99 percent chi2 point
  for n (1: 6.63, 2: 9.21, 3: 11.34, 4: 13.28, 5: 15.09, 6: 16.81). M_const vs M_ab2 (the question) and M_const vs
  M_B2: lower chi2 WINS if the difference is >= 4, else UNDECIDED (both rejected -> "both rejected").
* Secondary, no weight: weighted corrected c, D1/D2 denoise checks as X15, raw race, hl7 vs hl17 T4 at 1.4e8 and 1.8e8.

## Expected separation (stated before any data; W1/D interpolated from known theory files, se_T4 about 0.00125)

| x | W1/D | c_const - c_ab2 | kappa difference | sigma | separation |
|---|---|---|---|---|---|
| 1.4e8 | 0.01460 | 0.315 | 0.00460 | 0.00227 | 2.0 |
| 1.8e8 | 0.01421 | 0.334 | 0.00475 | 0.00225 | 2.1 |
| 2.5e8 | 0.01371 | 0.359 | 0.00493 | 0.00224 | 2.2 |
| 3.2e8 | 0.01333 | 0.377 | 0.00503 | 0.00223 | 2.3 |
| 3.6e8 | 0.01315 | 0.386 | 0.00507 | 0.00223 | 2.3 |
| 4.0e8 | 0.01299 | 0.393 | 0.00511 | 0.00222 | 2.3 |

Total over 6 x: about 5.4 sigma, expected |dchi2| about 29 if one of the two models is true (about 4-8 with 1-2 x).
M_const vs M_B2: larger. Caveat stated now: sig_dev2 still contains training MC error (conservative), and the M_ab2
constants were fitted on hl7 T4 (X17: hl17 and hl7 agree, pooled +0.00025 +- 0.00126).

## Hashes

86340acda39e66d039a1d276dcd28a5f0a758514dc996d6b39acf27544db1948  mkpred23.py
2095c2f2cb4131eced434e602d39434725a913602025844aba1069033ed6fbd5  verdict23.py
2094f80cd786b75fe264bef876584a326860a06daf6dcdf6b8b4bcb368e93368  queue_data.sh
70fd7fbd17114d27fcf58e9125dc52b514460dd773bff30e27bd3f9acc121610  queue_hl.sh
95a3559b4243e692fd5ea73baa3f896e5ed1839d0ec699413dabbbf4219b66ef  tab15.py
6ca9434e3e27415ad6d5ec671c943eb7a419f5b36deaf65edc70aaa217087b87  hl17.c
c2a1ccd2358d93f744c86e9604e9e93c09de4fbcd39b3f520af963dcf7364ad4  energy5.c
de3dba9cf777cc529bc33845ddc05218c14e3be543e66761808ef4288d3c987b  lin.c
