# X32 results (main session, Fable 5.2), 2026-12-18

## Registered test PRED_x32_1 (hash 12:32:40, before opening X29 calibration and fresh tables)
Model M_log: c(x) = 5.908 - 0.1679 ln x (slope from THEORY_x32.md, cutoff Q ~ x).
Test set: X29 calibration, 9 x in 2^20..2^24, c_corr = 3.08 3.04 3.01 2.96 2.98 2.99 3.04 3.03 2.88 (sd 0.059).
* P1a (chi2/n <= 2): FAIL. chi2 = 311 (sigma 0.059) or 108 (sigma 0.10) for n = 9. The predicted drift across
  this range (-0.47) is not there; the data are flat at 3.00.
* P1b (beats c = const 2.661): PASS, marginal (311 vs 349).
* P1c: M_ab2 (fitted partly on this range) has chi2 19.5.
* P1d (free slope within 2 se of -0.1679): FAIL. Slope over all 27 points -0.071 +- 0.011 per ln x.
verdict1.py, verdict1.txt.

## What survives (post hoc, not blind)
* The framework reproduces known numbers: zeta mode alone = 3.3685 (X18's c_win), X28's K(6) - K(2), and the
  identity W1 = 2 x^2 prod(1 + 1/(p-1)^3).
* The sum-channel term per modulus, -(x/2)(2 log 2 - 1), comes out the same from two independent derivations
  (zeros with digamma/Abel sums; Goldbach singular-series sums). It is negative and missing from difference-only HL.
* The measured slope is -0.071 +- 0.011, i.e. 0.42 +- 0.07 of the predicted -0.1679. Half the slope (cutoff
  Q ~ sqrt(x)) would fit (1.2 se), but I have no derivation for a sqrt(x) cutoff; the real-space argument gives Q ~ x.
* Band profile (bandfit.py): zeta-mode profile per X29 band 4.54, 3.89, 2.96, 1.72; sum-channel unit profile
  -0.593, -0.453, -0.328, -0.171. Two-parameter fit (sum-channel amplitude a_s, flat rest a_d):
  fresh x: a_s = 3.25 +- 0.38, a_d = 0.69, chi2 1.45 (2 dof); small x: a_s = 2.70 +- 0.09, a_d = 0.76, chi2 22 (2 dof,
  bad). The 8-band fresh profile is not reproduced well (rms 0.31). The crude "flat rest" is too crude.

## Verdict
The simple version of the theory is falsified in its one sharp number (the slope). The mechanism (a Goldbach-type
sum channel, absent in characteristic 2) remains a candidate: sign and order of magnitude are right, the size is off
by a factor 2.4. Not a result yet.
