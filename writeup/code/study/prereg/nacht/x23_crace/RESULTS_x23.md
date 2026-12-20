# X23 results: blind race c = 3 vs c = a2 + b2/log x, denoised kappa (X15) with hl17 T4 (X17)

## Outcome

**M_const (c = 3) is REJECTED (chi2 30.59 > 16.81, n = 6). M_ab2 WINS over M_const by dchi2 = 26.81 (rule: >= 4).**
M_ab2 has chi2 3.78 for 6 points. The expected separation, registered in advance, was about 29.
Weighted corrected c = 2.661 +- 0.066 (3 lies 5.1 sigma away). M_ab2 predicts c = 2.685 to 2.607 at these x.

## Timeline (UTC, 2026-12-18; all hashes re-checked OK at 03:48)

* Gates 02:24-02:25 (known x only). energy5 at 4194304 gives kappa 0.262459914 and a file identical to X15's gate.
  lin at 4194304 is identical to X15's training file. hl17 at 2^24 with seed 424242 is byte-identical to X17's
  val/hl17_16777216.txt.
* REG_x23.md + REG_x23.sha256 written and made read-only at **02:26:18**. Before that, only hl17 at 1.4e8 was running
  (theory only, started 02:25:13).

| x | hl17 done | PRED registered | data start | energy5 done | lin done |
|---|---|---|---|---|---|
| 140000000 | 02:31:06 | 02:31:08 | 02:31:08 | 02:34:01 | 02:34:02 |
| 180000000 | 02:39:08 | 02:39:12 | 02:39:12 | 02:43:57 | 02:43:58 |
| 250000000 | 02:50:55 | 02:50:58 | 02:50:58 | 02:59:56 | 02:59:58 |
| 320000000 | 03:07:45 | 03:07:48 | 03:07:48 | 03:23:11 | 03:23:14 |
| 360000000 | 03:26:43 | 03:26:44 | 03:26:44 | 03:45:23 | 03:45:26 |
| 400000000 | 03:48:15 | 03:48:16 | 03:48:16 | 04:08:59 | 04:09:02 |

All 6 x completed, well inside the stopping rule (hl cutoff 04:15, data cutoff 04:35). The verdict was written by the
registered verdict23.py at 04:09:02, run automatically by the registered queue.

## Table (corrected kappa_c = kappa - (V - K x^2/D); sigma from the X15 formula with se_T4 from hl17)

| x | T4 (hl17) | se_T4 | W1/D | kappa | dev f | kappa_c | c_raw | c_corr | M_ab2 c | z vs M_const | z vs M_ab2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.4e8 | -0.81179 | 0.00130 | 0.01459 | 0.30002 | -0.00230 | 0.30233 | 2.511 | 2.669 +- 0.157 | 2.685 | -2.10 | -0.10 |
| 1.8e8 | -0.80771 | 0.00115 | 0.01419 | 0.31004 | +0.00460 | 0.30544 | 3.075 | 2.751 +- 0.155 | 2.666 | -1.60 | +0.55 |
| 2.5e8 | -0.80336 | 0.00123 | 0.01369 | 0.30861 | -0.00016 | 0.30877 | 2.864 | 2.876 +- 0.163 | 2.641 | -0.76 | +1.45 |
| 3.2e8 | -0.79609 | 0.00122 | 0.01333 | 0.30959 | -0.00093 | 0.31052 | 2.544 | 2.613 +- 0.166 | 2.623 | -2.33 | -0.06 |
| 3.6e8 | -0.79548 | 0.00136 | 0.01316 | 0.31205 | +0.00177 | 0.31028 | 2.752 | 2.617 +- 0.174 | 2.614 | -2.20 | +0.02 |
| 4.0e8 | -0.79059 | 0.00108 | 0.01301 | 0.31307 | +0.00131 | 0.31176 | 2.516 | 2.415 +- 0.164 | 2.607 | -3.57 | -1.17 |

sigma per x: 0.00213-0.00229. The gate holds: sumR relerr <= 5e-16 at every x. D/D_th - 1 is between -1e-4 and +3e-5.

## Verdict (verdicts23.txt, verbatim numbers)

* PRIMARY, corrected, n = 6: chi2 M_const 30.59 (REJECTED), M_ab2 3.78, M_B2 9.31, M_c02 10.02, M_ab_x5 4.11
  (rejection limit 16.81).
  * M_const vs M_ab2: dchi2 = -26.81, so **M_ab2 WINS**.
  * M_const vs M_B2: dchi2 = -21.28, so M_B2 WINS. (M_B2 is not rejected, but its chi2 is 5.5 above M_ab2's. No
    rule was registered for comparing M_ab2 with M_B2.)
* Secondary, no weight:
  * Denoise checks: D1 gives rms 0.00174 about M_ab2 and 0.00497 about M_const. D2 gives 1.81e-5 against raw
    5.93e-5. Both pass.
  * Raw race (uncorrected kappa, sigma_raw): M_const 6.47 vs M_ab_x5 2.69, dchi2 -3.78, UNDECIDED (same direction).
  * hl7 vs hl17 T4 (xcheck_hl7.py, X18 theory files): 1.4e8 gives diff -0.00180 (z -0.57); 1.8e8 gives +0.00326
    (z +1.26). T3 and W1 are identical.

## Caveats

* The race depends on the X15 dev correction. Without it the raw race is UNDECIDED (dchi2 -3.78), but it points the
  same way. The correction moved kappa by -0.0023 to +0.0046 per x, with a mean of +0.0007. It cannot by itself
  produce the all-negative residuals against M_const.
* All six residuals against M_const are negative, with a mean of about -0.0045 in kappa. A common shift of that size
  in T4 would rescue c = 3. X17 found hl17 and hl7 agree (pooled +0.00025 +- 0.00126) and validated hl17 against exact
  rows, which excludes such a bias at about 3.5 sigma. The 1.4e8/1.8e8 cross-check above shows no offset either.
* K comes from the training mean (sd 0.443 over 16 x, so se about 0.11). That gives a shared systematic of about
  0.0006 in kappa, which is not in sigma. It is small next to the 0.0045 gap.
* sig_dev2 still contains training MC error, so sigma is conservative. Consistent with that, chi2 of M_ab2 is 3.78
  for 6 points.
* This rejects exactly c = 3 in the sense of X15's frozen pipeline. It does not show that a + b/log x is the true
  form: M_B2 and M_ab_x5 are also acceptable. The lowest c is at the largest x (2.415 at 4e8), 1.2 sigma below M_ab2.
* K = 1024 everywhere, as registered (K = 2048 was not used).

## Files

REG_x23.md/.sha256 (registration), mkpred23.py, verdict23.py, queue_hl.sh, queue_data.sh, PRED_{x}.json/.sha256,
hl/hl17_{x}.txt/.sha256, data/e{x}.txt, data/l{x}_2310.txt, pipeline.log, verdicts23.txt, xcheck_hl7.py, gate/.
