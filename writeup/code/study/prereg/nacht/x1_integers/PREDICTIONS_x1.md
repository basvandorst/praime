# X1 predictions: normalized twin-shift energy of the rational primes vs model Z_int (registered 2026-12-17 08:38 UTC)
## Status at registration

* Prime data computed so far: x = 2^10 .. 2^22 only (train/e*.txt). No prime data at x = 2^23, 2^24, 2^25 has been
  computed or looked at. The theory side for the blind x (singular-series sums, four-point HL by sampling) was computed
  before this file was written (blind/hl23..25.txt); it contains no prime data.

## Definitions (integer analog of ronde4 / W4b kappa)

* f(n) = Lambda(n) for odd n <= x, f = 0 otherwise (von Mangoldt, prime powers included, powers of 2 dropped so every
  odd shift is identically zero). Lambda rather than the prime indicator because then the HL density is exactly 1, the
  four-point volumes are exact lattice counts, and the sum rule cancels the x log x terms (see below).
* R(h) = sum_{n} f(n) f(n+h) (both n, n+h <= x), h even, 2 <= h < x: ALL shifts of the space (regime (i)); exact by one
  real FFT of length x (odd subsequence). Check: sum_h R(h) = (psi_odd^2 - sum f^2)/2 to rounding.
* HL main term: S(h) (x - h), S(h) = 2 C2 prod_{p | h, p > 2} (p-1)/(p-2). E(h) = R(h) - S(h)(x-h).
* D = diag = sum_{h even > 0} sum_n f(n)^2 f(n+h)^2 = ((sum f^2)^2 - sum f^4)/2 (exact; the Poisson/diagonal size).
* kappa(x) = sum_{h even} E(h)^2 / D.  (Poisson-like errors would give kappa = 1.)
* Exact decomposition: sum R^2 = D + 2 N3 + Q4, with 2 N3 the three-term-AP configurations (d = +-h) and Q4 the
  four-distinct-point configurations {n, n+h, n+d, n+d+h}; kappa = 1 + 2N3/D + (Q4 - sum S^2 w^2 - 2X)/D,
  X = sum_h S(h)(x-h) E(h) (the S-weighted sum rule, the analog of ksr / BDH-Hooley).

## Model Z_int (frozen)

    kappa_Z(x) = 1 + T3 + T4 + c W1/D,  c = 3

* T3 = 2 N3_HL / D: three-point HL, N3_HL = sum_{h even, 3|h} S3(h) sum_{h < m <= x-h} log m,
  S3(h) = 9 C3' prod_{p | h, p >= 5} (p-1)/(p-3), C3' = prod_{p>=5} (1-3/p)(1-1/p)^-3 = 0.635166354300828.
* T4 = [sum_{h} sum_{d even, d != 0, +-h, |d| < x-h} S4(h,d)(x-h-|d|) - sum_h S(h)^2 (x-h)^2]/D: the four-point HL
  deficit, S4 the singular series of {0,h,d,d+h} (exact local factors at 2 and 3, C4' = prod_{p>=5}(1-4/p)(1-1/p)^-4
  = 0.307494878464523, correction factors (p-2)/(p-4), (p-3)/(p-4), (p-1)/(p-4) for p dividing h or d, d+h or d-h,
  both). Computed exactly for x <= 2^18 (checked against a direct Python factorization at x = 512 to 3e-7) and by a
  stratified ratio estimator (32 strata in h, full d-sum per sampled h) for larger x; its standard error is reported.
* W1 = sum over the same (h,d) set of S4(h,d) (each tuple counted once, no volume) = 2 sum_h S(h)^2 (x-h) (1 + O(x^-0.9)).
  c W1 is the conjectured per-tuple finite-size excess: every non-degenerate four-point configuration has c = 3 extra
  positions (CONJECTURE C1_int, the integer transfer of W4b's C1 "3/N", read as "3 extra positions per tuple";
  in F_2[t] every tuple has the same number N of positions so "relative 3/N" and "3 positions per tuple" coincide;
  over Z they do not, and training decides the form: see below).
* D in the prediction is the smooth value D_th from sum_{odd n<=x} Lambda^2 = x log x - x - (log 2)^2 floor(log2 x),
  sum Lambda^4 = x(L^3 - 3L^2 + 6L - 6) (training: D/D_th - 1 = -4e-4 at 2^22).
* X (the cross / sum-rule term) is set to its HL value 0, and the zero fluctuation of the linear part (psi(t) - t, and
  L(s,chi) for small moduli: the BDH/Montgomery-Hooley piece, called dev in W4b) is NOT modelled (no zero tables here):
  it is the unmodelled noise of the tolerance.

### How the form was chosen on training (x <= 2^22)

* Pure four-point HL (M0 = 1 + T3 + T4, the analog of k4/B4) undershoots kappa at every training x, by 0.54 (2^10)
  down to 0.072 (2^22).
* The h-profile and the S(h)-class split of that residual at x = 2^16 (per shift, exact): residual / W1 is the same in
  all four classes (3|h, 5|h) (3.34, 3.43, 3.72, 3.67) while residual / diag varies by a factor 2.9. So the excess is
  carried by four-point tuples with S4 weight, one unit per tuple (W1 form), not by a relative 6/x on the volumes
  (literal F2 3/N form: wrong h-profile, coefficient 1.8) and not diagonal-like.
* c_eff = (kappa - M0)/(W1/D): 3.56, 3.39, 3.34, 3.47, 3.15, 2.89, 3.18 at 2^16..2^22 (training mean 3.28). The
  discrete value c = 3 is the registered conjecture; the small-x excess over 3 (+0.012..0.025 at 2^16..2^19) is
  attributed to prime powers (the three-point part shows the same: T3(data) - T3(HL) = (0.71 to 0.75)/sqrt(x) over
  2^10..2^16), size b/sqrt(x) with b ~ 6.5; unmodelled, carried in the tolerance.

## Alternatives registered (reported, secondary)

* M0: pure HL, c = 0 (no parameter).
* MB: c = 3.28098765 (training mean, one fitted constant).
* MC: c = B/log x, B = 42.9804178 (training fit, decaying form).
* MD: residual = A/log^3 x, A = 232.334187 (training fit).

## Tolerance (derived, not guessed)

sigma^2 = sigma_dev^2 + sigma_MC^2 + sigma_pp^2 + sigma_D^2 with
* sigma_dev = 0.0068: rms of the training residual about the one-constant model MB at 2^16..2^22 (contains the
  zero-fluctuation dev, MC error of training and any trend misfit: conservative),
* sigma_MC = standard error of the sampled four-point sum at that x (from the run),
* sigma_pp = 6.5/sqrt(x) (the unmodelled prime-power term, its full size),
* sigma_D = 0.75 x 5e-4 (smooth diagonal error times |kappa - 1|).
Window = Z +- 3 sigma.

## Training table (prime data, x <= 2^22; T3, T4, W1 normalized by the data diagonal)

| log2 x | kappa (data) | T3 HL | T4 HL | M0 = 1+T3+T4 | kappa - M0 | W1/D | c_eff = (kappa-M0)/(W1/D) | MC se |
|---|---|---|---|---|---|---|---|---|
| 10 | 0.10871 | 0.20774 | -1.63479 | -0.42705 | +0.53576 | 0.13008 | 4.119 | 0.0000 |
| 11 | 0.14362 | 0.19306 | -1.49979 | -0.30673 | +0.45036 | 0.10592 | 4.252 | 0.0000 |
| 12 | 0.12836 | 0.17470 | -1.36593 | -0.19123 | +0.31959 | 0.08590 | 3.720 | 0.0000 |
| 13 | 0.15378 | 0.16278 | -1.28736 | -0.12458 | +0.27836 | 0.07245 | 3.842 | 0.0000 |
| 14 | 0.15265 | 0.14968 | -1.20199 | -0.05232 | +0.20497 | 0.06084 | 3.369 | 0.0000 |
| 15 | 0.17935 | 0.13999 | -1.14645 | -0.00646 | +0.18581 | 0.05245 | 3.543 | 0.0000 |
| 16 | 0.19846 | 0.13081 | -1.09388 | 0.03693 | +0.16153 | 0.04544 | 3.555 | 0.0000 |
| 17 | 0.21008 | 0.12247 | -1.04677 | 0.07571 | +0.13438 | 0.03967 | 3.387 | 0.0000 |
| 18 | 0.22682 | 0.11543 | -1.00570 | 0.10973 | +0.11710 | 0.03504 | 3.342 | 0.0039 |
| 19 | 0.24078 | 0.10886 | -0.97592 | 0.13294 | +0.10784 | 0.03109 | 3.469 | 0.0039 |
| 20 | 0.24321 | 0.10324 | -0.94762 | 0.15563 | +0.08758 | 0.02785 | 3.145 | 0.0038 |
| 21 | 0.25173 | 0.09802 | -0.91882 | 0.17921 | +0.07252 | 0.02506 | 2.894 | 0.0037 |
| 22 | 0.26246 | 0.09333 | -0.90289 | 0.19044 | +0.07202 | 0.02267 | 3.176 | 0.0039 |

## Predictions (BLIND)

| log2 x | T3 | T4 | W1/D_th | M0 (HL only) | **Z_int (c=3)** | MB | MC | MD | sigma_MC | sigma_pp | sigma | window Z +- 3 sigma |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 23 | 0.08902 | -0.87790 | 0.02061 | 0.21112 | **0.27295** | 0.27874 | 0.26669 | 0.26846 | 0.00377 | 0.00224 | 0.00810 | [0.24866, 0.29725] |
| 24 | 0.08512 | -0.86060 | 0.01882 | 0.22452 | **0.28099** | 0.28628 | 0.27315 | 0.27499 | 0.00401 | 0.00159 | 0.00806 | [0.25680, 0.30518] |
| 25 | 0.08153 | -0.84016 | 0.01726 | 0.24138 | **0.29315** | 0.29800 | 0.28419 | 0.28602 | 0.00390 | 0.00112 | 0.00793 | [0.26937, 0.31694] |

(W1 from 2 sum S^2 (x-h); the independent sampled W1 agrees: 2^23: 0.02061, 2^24: 0.01882, 2^25: 0.01726.)

## Verdict rules

* P1 (main): kappa(2^23), kappa(2^24), kappa(2^25) each inside its Z_int window. PASS = all three.
* P2: pure four-point HL fails: kappa - M0 > 3 sigma at all three x (expected: the gap is about 3 W1/D = 0.05-0.06).
* P3: per-tuple coefficient. c_meas(x) = (kappa - M0)/(W1/D_th), mean over the three x must lie in
  3 +- 3 x 0.247 = [2.259, 3.741] (sigma of the mean = sqrt(sum (sigma/(W1/D))^2)/3 = 0.247).
  This excludes c = 0 (pure HL), c = 6 (3 positions per odd position) and c = 12 (F2 full-space count).
* P4 (secondary, no verdict weight): which of Z_int, MB, MC, MD is closest at each x (differences are 0.005-0.01, at or
  below sigma: not expected to discriminate).
* Gates before verdicts: sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-9 relative; kappa(2^22) recomputed equals
  0.262459914; T3(data) - T3(HL) within 2/sqrt(x).
* Fraction of the HL miss explained: (Z_int - M0)/(kappa - M0), reported per x.
