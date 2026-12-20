# X5 predictions: does the per-tuple excess c stay at 3 or decay? (registered 2026-12-17 10:24:14 UTC)

## Status at registration

* Prime data exists only for x <= 2^25 and x = 1e7, 2e7, 3e7 (X1, all training now). No prime data at any x listed
  below has been computed. The theory side for the new x (hl/hl*.txt: singular-series sums and the four-point HL by
  sampling, no prime data) was computed before this file.
* Definitions are those of PREDICTIONS_x1.md unchanged (f = Lambda on odd n <= x, R(h) for all even h < x, E = R - S(h)(x-h),
  D the exact diagonal, kappa = sum E^2 / D, Z-type model kappa = 1 + T3 + T4 + c W1/D, W1 = 2 sum S^2 (x-h)).
* Corrections to X1 found here (THEORY_x5.md section 3): T3_HL had a factor-2 bug in hl4.c (T3 low by 0.0003 at 2^25),
  the four-point tables were float (bias in T4 growing like x/log^2 x), C4' tail error. All training T3/T4 below are
  recomputed with hl6.c (double tables, exact divisor expansion, regression estimator). The training kappa values are
  the X1 ones (the new block engine reproduces kappa(2^22..2^24) to all 9 printed digits, see gate/).

## Corrected training table (T3, T4, W1 normalized by the data diagonal; c = (kappa - M0)/(W1/D))

| x | kappa | T3 | T4 (se) | W1/D | M0 | c |
|---|---|---|---|---|---|---|
| 65536 | 0.19846 | 0.13402 | -1.08903 (0.00325) | 0.04548 | 0.04499 | 3.375 +- 0.071 |
| 131072 | 0.21008 | 0.12486 | -1.04350 (0.00319) | 0.03967 | 0.08136 | 3.245 +- 0.080 |
| 262144 | 0.22682 | 0.11728 | -1.01275 (0.00355) | 0.03504 | 0.10453 | 3.490 +- 0.101 |
| 524288 | 0.24078 | 0.11026 | -0.97535 (0.00349) | 0.03109 | 0.13491 | 3.405 +- 0.112 |
| 1048576 | 0.24321 | 0.10431 | -0.94794 (0.00324) | 0.02785 | 0.15637 | 3.118 +- 0.116 |
| 2097152 | 0.25173 | 0.09884 | -0.92258 (0.00308) | 0.02506 | 0.17626 | 3.012 +- 0.123 |
| 4194304 | 0.26246 | 0.09395 | -0.89839 (0.00291) | 0.02267 | 0.19557 | 2.950 +- 0.128 |
| 8388608 | 0.27049 | 0.08954 | -0.87641 (0.00305) | 0.02062 | 0.21312 | 2.782 +- 0.148 |
| 16777216 | 0.28219 | 0.08551 | -0.86150 (0.00266) | 0.01883 | 0.22401 | 3.089 +- 0.141 |
| 33554432 | 0.28925 | 0.08182 | -0.84127 (0.00264) | 0.01726 | 0.24055 | 2.822 +- 0.153 |
| 10000000 | 0.27808 | 0.08850 | -0.87211 (0.00250) | 0.02015 | 0.21639 | 3.062 +- 0.124 |
| 20000000 | 0.27966 | 0.08454 | -0.85347 (0.00290) | 0.01841 | 0.23107 | 2.639 +- 0.157 |
| 30000000 | 0.28442 | 0.08240 | -0.84242 (0.00241) | 0.01750 | 0.23998 | 2.540 +- 0.138 |

Training fits: weighted least squares in kappa units with the X1 tolerance convention, sigma_i^2 = sigma_dev^2 +
se_i^2 + (6.5/sqrt x)^2 (the prime-power term at full size, so 2^16..2^19 carry little weight).
sigma_dev = 0.0045: rms residual of the training about the best two-constant fit (0.0041) inflated by sqrt(13/11);
it holds the zero (psi) noise plus the training MC error. Training rms / chi2 (13 points) per model:
M_const rms 0.00874 chi2 8.67; M_B rms 0.01086 chi2 6.57; M_ab rms 0.00476 chi2 3.18; M_c0 rms 0.00903 chi2 8.63; 
With the prime-power term downweighting small x, training alone does not separate the models (the corrected c values
fall from 3.4 at 2^16 to 2.5-3.1 at 2^23..3e7; X1 reported this as the open question).

## Models (all constants fixed from training only)

* M_const: c = 3 (C1_int, no parameter)
* M_B: c = B/log x, B = 44.7977 (one constant, training WLS)
* M_ab: c = a + b/log x, a = 1.3203, b = 25.1363 (two constants, training WLS)
* M_c0: c = c0 = 2.9830 (constant fitted to training, secondary)
* M0 (c = 0) is reported only (excluded in X1 by 6-7 sigma).

Theory status (THEORY_x5.md): no derivation of 3 per tuple over Z was found; the identity E[sum E^2] = Z + (c4 - b2) W1
shows the excess is a per-tuple constant minus the per-pair one, and the boundary constants cancel. M_const is the
F_2[t] transfer (exact there); M_B is the relative-1/log x secondary-term reading; M_ab is the empirical training
shape (constant plus 1/log x).

## Predictions (BLIND)

Error budget per x: sigma^2 = sigma_dev^2 + sigma_MC^2 + sigma_D^2 + sigma_pp^2, sigma_D = |Z - 1| x 5e-4 (smooth
diagonal D_th used in the predictions), sigma_pp = 6.5/sqrt(x).

| x | T3 | T4 | W1/D_th | M0 | sigma_MC | sigma | M_const | M_B | M_ab | M_c0 | c: const / B / ab / c0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 67108864 | 0.07845 | -0.82764 | 0.01588 | 0.25080 | 0.00208 | 0.00503 | 0.29845 | 0.29029 | 0.29393 | 0.29818 | 3.000 / 2.486 / 2.715 / 2.983 |
| 100000000 | 0.07663 | -0.81771 | 0.01516 | 0.25892 | 0.00181 | 0.00491 | 0.30441 | 0.29579 | 0.29963 | 0.30415 | 3.000 / 2.432 / 2.685 / 2.983 |
| 134217728 | 0.07534 | -0.81164 | 0.01466 | 0.26370 | 0.00170 | 0.00485 | 0.30769 | 0.29880 | 0.30276 | 0.30744 | 3.000 / 2.394 / 2.663 / 2.983 |
| 268435456 | 0.07248 | -0.79925 | 0.01358 | 0.27323 | 0.00252 | 0.00519 | 0.31397 | 0.30457 | 0.30875 | 0.31374 | 3.000 / 2.308 / 2.615 / 2.983 |

Expected separation (stated before computing): sqrt(sum_x ((pred_i - pred_j)/sigma)^2), treating x as independent:

* M_const vs M_B: 3.51 sigma
* M_const vs M_ab: 1.95 sigma
* M_const vs M_c0: 0.10 sigma
* M_B vs M_ab: 1.56 sigma
* M_B vs M_c0: 3.41 sigma
* M_ab vs M_c0: 1.85 sigma

## Decision rule

* For each model: chi2_m = sum over the new x of ((kappa - pred_m)/sigma)^2 (n = 4 points).
* A model is REJECTED if chi2_m > 13.28 (the 99 percent point of chi2 with n = 4).
* Primary race M_const vs M_B and M_const vs M_ab: the model with the lower chi2 WINS if
  chi2_loser - chi2_winner >= 4 (2 sigma); otherwise UNDECIDED between them. If both are rejected, neither wins.
* Equivalent summary: mean c over the new x, c_bar = mean((kappa - M0)/(W1/D_th)), with sigma(c_bar) =
  sqrt(sum (sigma/(W1/D_th))^2)/n, reported against each model's mean predicted c.
* Gates before any verdict: block engine equals the direct engine at 2^22, 2^23, 2^24 (kappa to all printed digits:
  done, gate/); at every new x sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-12 relative.
* Secondary (no verdict weight): D/D_th - 1, tX, per-class E^2 shares.
