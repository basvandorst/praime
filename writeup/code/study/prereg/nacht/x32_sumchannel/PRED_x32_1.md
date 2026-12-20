# PRED_x32_1 (registered before opening X15's training c table and X29's fresh results)

Model M_log: c(x) = A - 0.1679 ln x. Slope frozen from THEORY_x32.md. A is fitted on X23's six c_corr values only
(2.669, 2.751, 2.876, 2.613, 2.617, 2.415 at x = 1.4e8, 1.8e8, 2.5e8, 3.2e8, 3.6e8, 4.0e8): A = 5.908.

Out-of-sample test set T1: every denoised c_corr at x < 1.0e8 that exists on disk from X15 (training x >= 2^20)
and X29 (calibration x <= 2^24), computed with the registered pipelines of those experiments, with their sigma.
Predictions: 2^20: 3.58, 2^22: 3.35, 2^24: 3.11, 2^26: 2.88 (formula for any x).

Rules (chi2 with the stored per-x sigma, n = number of points in T1):
* P1a PASS if chi2(M_log)/n <= 2.0.
* P1b PASS if chi2(M_log) < chi2(M_const, c = 2.661), i.e. the drift is seen out of sample.
* P1c (informative, not pass/fail): compare with M_ab2 (1.2085 + 27.69/ln x), which was FITTED on part of T1,
  so it has an unfair advantage; report dchi2.
* Free-slope fit on T1 plus X23: report slope +- se; PASS P1d if 0.1679 lies within 2 se.
Known weakness: small x carries o(1) corrections my theory does not compute; a failure of P1a at the smallest x
only would be reported as such, not explained away.
