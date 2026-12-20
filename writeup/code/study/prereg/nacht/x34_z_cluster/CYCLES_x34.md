# CYCLES_x34 (agent X34, Z cluster expansion). All times UTC, 2026-12-18.

## Cycle 0 (development, not registered) 12:52 - 13:15
* 13:06 hl3.c: exact brute-force Hardy-Littlewood values (conditional on the residues mod W, exact singular series for
  the primes not dividing W, diagonals with Lambda^2 -> log n Lambda) of sum_h L_W(h)^2 and sum_h L_W(h) Q_W(h),
  x = 1024, 2048, 4096, W = 2, 6, 30. L_W(h) = sum_n phi_W(n) [f#_W(n+h) + f#_W(n-h)], phi_W = f - f#_W,
  f#_W = (W/phi(W)) 1[(n,W)=1], Q_W = E - L_W.
  - HL[sum L_2^2]/(2x^2) = -3.2628, -3.2689, -3.2707 (x32's -3.2761 confirmed as limit).
  - HL[sum L_6^2]/(2x^2) = -3.6796 at 4096 = 1.125 x (W=2 value) to 4 digits; W = 30: -3.6976 (closed form -3.7152).
  - HL cross term 2 sum L_W Q_W / W1 = 0.073, 0.041, 0.023 (W=2), 0.090, 0.052, 0.030 (W=6), 0.093, 0.056, 0.032 (W=30)
    at x = 1024, 2048, 4096: decays roughly like 1/x. NOT an O(x^2) term. The starting hypothesis (HL value of the
    cross term is the missing negative term) is dead on arrival: wrong order and wrong sign.
* 13:09 tr.c (FFT, exact per-h L_W and E on the true primes; sumE2 reproduces x29's 4.685374329306e14 at x = 2^22):
  true 2 sum L_W Q_W / W1 = -0.0001, -0.0009, -0.0014, -0.0010, +0.0011, +0.0013 for W = 2, 6, 30, 210, 2310, 30030.
  True sum L_W^2 / W1 = 0.038, 0.104, 0.189, 0.490, 0.698, 1.010.
* 13:15 ana34.py on the seven calibration x <= 2^23 (x29 cal files for D, T3, T4; own tr for L_W):
  K_first(W) = (true - HL)[sum L_W^2]/W1 = 2.892, 3.330, 3.480, 3.553, 3.554, 3.552 for W = 2, 6, 30, 210, 2310, 30030
  (saturates); r(W) = c_raw - K_first(W) - true cross = +0.064, -0.373, -0.523, -0.596, -0.599, -0.598 (+-0.02).
  r(2310) by band: -0.85, -0.78, -0.53, -0.26.

## Cycle 1: PRED_x34_1, registered 13:18:03, data 13:18 - 13:21, verdict 13:21:39 -> FAIL (P1c), P1a and P1b PASS
* P1a PASS: HL cross term at x = 8192: 0.0130, 0.0169, 0.0184 (W = 2, 6, 30), all inside the windows (ratio to
  x = 4096: 0.56, 0.57, 0.57).
* P1b PASS: true cross term at six fresh x, six W: max |2 sum L_W Q_W / W1| = 0.0078 (limit 0.012).
* P1c FAIL: mean K_first over the six fresh x = 2.937, 3.370, 3.556, 3.622, 3.647, 3.635. Saturation holds
  (K(30030) - K(210) = +0.012, window +-0.05; the x32 log drift would give -0.14), but the absolute windows were
  missed: K(2310) = 3.647 and K(30030) = 3.635 against [3.48, 3.63], K(2) = 2.937 against [2.87, 2.92].
  Cause: the true sum L_W^2 fluctuates from x to x more than the seven calibration x showed (x = 5e6 has
  true sum L_2^2/W1 = 0.20 against 0.03 to 0.06 elsewhere). My windows were too tight; the failure stands.
  All 13 x pooled: K_first(210, 2310, 30030) = 3.585, 3.597, 3.590.

## Cycle 2: PRED_x34_2, registered 13:27:17, data 13:27 - 13:37, verdict 13:37:15 -> FAIL (P2a, P2c), P2b PASS
* P2a FAIL (my primary choice was wrong): eight small x with exact T4 (32768 .. 370728):
  r(210) = -0.280, -0.292, -0.252, -0.352, -0.329, -0.416, -0.318, -0.424.
  mean(obs - model): M_lin +0.048, M_inv -0.097, M_inv2 -0.194; SSE 0.030, 0.124, 0.421. The data follow the
  log-drift line r = 0.409 - 0.068 ln x that was fitted at 2^20 .. 4.6e8, down to x = 3e4. The 1/ln x forms are out.
* P2b PASS: r(2310) = -0.845, -0.899, -0.839 at x = 2.4e7, 3.4e7, 4.8e7 (mean -0.861, window [-0.90, -0.66]).
* P2c FAIL: at small x the shape is not a(1 - theta): band a = 0.62, 0.56, 0.48, 0.07 against a_tot 0.50. The
  band theta > 1/2 has r = -0.02 at x near 1e5 (-0.26 at 3e6, -0.32 at 3.4e7, -0.39 at 2e8).
* Post hoc reading (not registered): the SLOPE in ln x is proportional to 1 - theta. Band slopes between
  ln x = 11.6 and 19.2: -0.107, -0.082, -0.068, -0.049; divided by the band mean of 1 - theta: 0.114, 0.103, 0.110,
  0.147. So r(theta, x) = -lambda (1 - theta) ln x + mu(theta) with lambda near 0.11.

## Cycle 3: PRED_x34_3, registered 13:42:03, data 13:42 - 13:46:46, verdict 13:46:53 -> PASS
Question: arithmetic weight of the residual. Classes of h by 3|h and 5|h, exact T3/T4 per class, true diagonal per
class, absolute units. Eight fresh x (40000 .. 448000).
* Delta = r(3 not| h) - r(3|h) = -0.357 +- 0.031 (per x: -0.31, -0.33, -0.24, -0.24, -0.46, -0.45, -0.39, -0.44);
  registered rule Delta <= -0.125: PASS. The S^2 weighting (same r in every class) is rejected at 11 sigma.
* Class means of r (none, 5|h, 3|h, 15|h): -0.557, -0.431, -0.171, -0.139; relative to r_tot = -0.280:
  1.99, 1.54, 0.61, 0.50. Weight S would give 1.63, 1.22, 0.81, 0.61; weight S^0 2.31, 1.30, 0.58, 0.33.
  The data sit between S^0 and S^1: the missing term is NOT a multiple of W1 = sum S^2.

## Cycle 4: PRED_x34_4, registered 13:48:13, data 13:48 - 14:00:42, verdict 14:00:42 -> PASS (all three)
Replication of the class structure at two larger fresh x (600000, 850000), exact T4 per class.
* P4a: Delta = r(3 not| h) - r(3|h) = -0.356, -0.406 (mean -0.381, window [-0.65, -0.30]): PASS.
* P4b: ratio r(3|h)/r(3 not| h) = 0.500, 0.423 (mean 0.461, window [0.20, 0.50]): PASS, near the upper edge.
* P4c: r_tot = -0.474, -0.433 (mean -0.453, window [-0.50, -0.30]): PASS.
* r by class (none, 5|h, 3|h, 15|h): -0.797 -0.517 -0.403 -0.247 and -0.771 -0.554 -0.342 -0.197; relative to
  r_tot: 1.73, 1.19, 0.82, 0.49 (weight S: 1.63, 1.22, 0.81, 0.61). At these x the weight is that of S^1.
* Post hoc (10 x of cycles 3 and 4): slope per ln x of r(3 not| h) -0.118 (0.026), of r(3|h) -0.074 (0.018).
* Post hoc (eps34.py, 14:01): in units of D the residual is nearly constant in x: eps = -r W1/D = 1.40, 1.49,
  1.26 percent in the three groups above 2^20; by class at 600000/850000: -r_c W1_c/D_c proportional to
  0.48, 0.44, 0.46, 0.36 (flat), against 0.78, 0.54, 0.37, 0.22 in W1 units.

## Cycle 5: PRED_x34_5 registered 13:55:19 (before q5 started at 14:00:50); PRED_x34_6 registered 14:03 while q5 was
## running and unopened. Data x = 7e7 and 1e8.
Data 14:00:50 - 14:16:14, verdicts 14:16:23 (verdict5.py) and 14:16:24 (verdict6.py).
* Cycle 5 -> PASS (all three). Means over 7e7 and 1e8:
  c measured 3.216 3.167 2.494 1.832 | total 2.665;  line 3.449 3.191 2.518 1.882 | total 2.745.
  P5a |c_tot - line| = 0.080 <= 0.125: PASS. P5b band deviations -0.234 -0.024 -0.024 -0.049 (all <= 0.30): PASS.
  P5c r_tot = -0.935 in [-0.96, -0.70]: PASS. Per x: c = 2.632, 2.699; r = -0.950, -0.920.
  The measured c is below the line by 0.08, as it was at 2.4e7 .. 4.8e7 (-0.05); the constant-eps reading gives
  r = -0.89 here, the line -0.83, measured -0.935.
* Cycle 6 (same data, not independent) -> PASS: eps = 1.501, 1.396 percent, mean 1.448 in [1.18, 1.58].
