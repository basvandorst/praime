# RESULTS_x35: null control of the sum_h E^2 pipeline (agent X35, 2026-12-18)

## Answer in short
* The pipeline is UNBIASED in both regimes (registered rule, PRED_x35_1, 17:07:01 UTC; verdict 17:29:35 UTC).
  On a random sieve for which truncated Hardy-Littlewood holds exactly, the same code path as X29/X34 gives
      exact mode (x = 2^17, 2^18, 2^19; 3000 realisations):  eps_null = -0.008 +- 0.035 percent of D, c_null = -0.04 +- 0.04,
      MC/GREG mode (x = 2^20, 2^22; 1600 realisations):      eps_null = +0.041 +- 0.047 percent of D, c_null = -0.08 +- 0.07
  (with the covariance of shared seeds: +- 0.041 and +- 0.048). The primes' residual, 1.3 to 1.5 percent of D, is 30
  standard deviations away from what the measuring pipeline can produce. It is not an artefact of the energy FFT, of
  the three- and four-point engines (exact or Monte Carlo/GREG), of the D or W1 normalisation, of the band split or
  of the estimator. Band by band the control is also flat (table below); the primes have 2.0, 1.8, 1.2, 0.6.
* The same holds with logarithmic weights and a 1/log n density (cycle 6, registered 17:48:56, verdict 18:00:32):
  eps_null,log = +0.13 +- 0.17 percent of D at x = 2^18, and the engine's lgamma three-point term agrees with the
  exact one of the control to 1e-6 of D. UNBIASED.
* What no random control reaches: the closed form of HL[sum L_W^2] at W = 2310 beyond X34's brute-force range
  (x <= 8192), and the prime powers.
* Half-pinned hybrid (true sieve a_l = 0 up to z0, thinning in place of the large primes), registered 17:14:59:
  NOT FROM SMALL PRIMES. |eps_hyb| <= 0.007 percent of D in all seven cases with z0 <= x^(1/4) (x = 2^18 .. 2^22), and
  the control with its primes up to 31 pinned differs from unpinned by +0.06 +- 0.08 percent (NO-EFFECT).
* Unplanned finding, the one thing here that points at a mechanism: the WINDOW AT THE ORIGIN of a pinned sieve has
  less bilinear energy than a typical window. For the unthinned sieve with a_l = 0, sum_h (E - L_W)^2 at W = 210 and
  2310 is 0.81 to 0.88 of the average over random translates and below every single translate, in twelve cases out
  of twelve (z0 = 19 .. 101, x = 2^18 .. 2^22, z = -2.5 to -11.5). I had registered the opposite (cycle 5: my prediction
  failed); the follow-up prediction on four unseen cases passed. HL is the average over translates; the primes are
  the origin. The deficit has the sign of eps and the W-dependence of X34's r (hidden at W = 2, constant from
  W = 210); it grows towards the primes (0.03 percent of D at z0 = x^0.24, 0.8 to 1.1 percent at z0 = x^0.37; the primes,
  z0 = x^0.5, have 1.4); and it has the primes' profile in theta (registered test, cycle 8, passed): 1.33, 1.14, 0.90,
  0.50 percent of the band's D against the primes' 2.00, 1.79, 1.22, 0.60. It does NOT have the primes' class weight
  (registered test, failed): 3 not| h to 3 | h is 0.82 in the sieves and 1.6 for the primes.
* Not shown: that the primes' eps is this effect (the class weight speaks against a complete identification).
  Beyond z0 = x^0.4 the constant-weight sieve is no longer a clean probe (two registered predictions failed there,
  cycles 7 and 7b), and I have no derivation. Decisive test for the primes themselves: X34's measurement in a
  window [y, y + x] with y >> x, where neither end is at the origin.
* The HL reference is soft at this scale (cycle 3, deterministic): cutting every product at z = x^0.56 instead of
  using the full product moves the bilinear reference by +4.5 percent of D at W = 2 (2^17, 2^18; my registered window
  1 to 3 percent failed) and by +0.4 to +0.6 percent at W = 210, 2310 (x = 8192 only; registered bound 0.35 failed).

## The control, and what it does and does not test
Random sieve: for every odd prime l <= z one uniformly random residue class is removed from the odd n <= x; the
survivors carry the constant weight w = 2 prod_{3<=l<=z} l/(l-1) (mean 2 on odd n, like f = Lambda). For independent
uniform residues every k-point expectation is exactly the z-truncated singular series, for every x and z, so
  E[sum_h E^2] = D_z + T3_z + T4_z,  E = R - S_z(h)(x-h),  D_z = w^2 sum_h S_z(h)(x-h),
with no zeros and no pinning. z = z_main(x): the z whose w is nearest to ln x (z = x^0.56: 719, 1061, 1579, 2351,
5153, 7621 for 2^17 .. 2^23), so the set has the density and the weight of the primes at that x.
Same code path as X29/X34:
* null35.c = X34's energy5.c with only the input changed (random sieve instead of primes, S_z instead of S): FFT
  autocorrelation, E(h), the 32 theta bins and the band split B1..B4 are untouched.
* hl29z.c = X34's hl29.c with every product over primes cut at z (one macro; with z unset it is the original code
  path): the exact mode (x <= 2^19) and the Monte Carlo/GREG mode with K = 2048 and the crossfit band estimates
  (x >= 2^20), exactly the two modes behind X34's numbers. T3 with the constant weight.
* Estimator: X34's c, K_first, r and eps in absolute units (and X29's ratio convention as a cross-check):
  c_null = (sum E^2 - D - T3 - T4)/W1, K_first_null = (sum L_2^2 - HL[sum L_2^2])/W1, r_null = c_null - K_first_null,
  eps_null = -r_null W1/D in percent.
Tested by the control: the energy FFT, the three- and four-point engines in both modes (including the GREG
regression and the stratification), the D and W1 normalisations, the band split, the arithmetic of the estimator.
NOT tested by this control, because they are specific to Lambda:
* the logarithmic weights (three-point term with log n on the doubled point, diagonal with log^2 weights, density
  1/log n): these got their own control in cycle 6, see below;
* the closed form of HL[sum L_W^2] at W = 2310 (constants gamma, log 2 pi; X34 checked it by brute force up to
  x = 8192 only). In the control the linear part is subtracted at W = 2 with its own exact value (two-point sums with
  S_z; gated by full enumeration). The ensemble mean of (true - HL)[sum L_W^2] is zero for every W by construction,
  so nothing is lost for the null question;
* the prime powers in Lambda, the C4p tail correction (2e-7 relative) and lin29.c/tr.c (the measured linear part at
  W = 2310 for the primes; my null35c.c does the same job for the sieves and is gated against direct sums).

## Gates (before any control number; CYCLES_x35.md, cycle 0)
* Full enumeration over ALL residue choices (independent brute-force code, direct O(x^2) sums):
    x = 1024, z = 7 (105 choices):   mean sum_h E^2 = 127639.3907335   engine D+T3+T4 = 127639.3907295
    x = 1024, z = 11 (1155):         432769.9599535                    432769.9599541
    x = 2048, z = 13 (15015):        2348805.828603                    2348805.828605
  also band by band, the mean diagonal against w^2 sum S_z (x-h), and the mean of sum L_2^2 against my exact
  HL[sum L_2^2] (442467.0176794 against 442467.0176787).
* Random residues, tiny x: x = 4096, z = 31 (4000 realisations): +0.029 +- 0.041 percent of D; x = 4096, z = 101
  (2000 realisations through the full pipeline and the frozen script): eps_null = +0.077 +- 0.062 percent.
* FFT path against direct sums for single residue choices: equal to 12 digits.
* Real primes, full product: hl29z with z unset is byte-identical to X34's c2/hl32768.txt in exact mode and
  reproduces X29's cal/hl1048576.txt in MC mode (seed 51502) to 2e-12 (X34's own binary gives exactly my output;
  X29's file differs in the last digit, compiler flags).

## Registered rule and verdict (cycle 1)
PRED_x35_1.md, sha256 with the frozen verdict1.py, q1.sh and the C sources, registered 2026-12-18 17:07:01 UTC, before
the first non-gate control number. Rule per regime, on the pooled total: BIASED if |eps_null| > 2.58 sd and > 0.5
percent; UNBIASED if |eps_null| <= 0.35 percent and <= 2.58 sd and |c_null| < 0.2 and (my tightening) sd <= 0.25
percent; otherwise UNDECIDED. Fixed in advance: x and z, 1000 realisations per x (600 at 2^22), seeds 1..n, 8 engine
runs per x in the MC regime, noise = realisation-to-realisation scatter plus the seed scatter of the engine.
Verdict 17:29:35 UTC (verdict_x35_1.txt, no reruns):

regime  x      z     n     T3/D    T4/D    eps_null (percent of D)       c_null             K_first_null(W=2)
exact   2^17   719   1000  0.112  -0.727   -0.010 +- 0.064               +0.016 +- 0.064    +0.013 +- 0.054
exact   2^18   1061  1000  0.106  -0.713   -0.022 +- 0.059               +0.006 +- 0.070    -0.002 +- 0.059
exact   2^19   1579  1000  0.100  -0.699   +0.010 +- 0.056               -0.134 +- 0.069    -0.131 +- 0.058
        pooled                             -0.008 +- 0.035 (0.041)       -0.037 +- 0.039    -> UNBIASED
MC      2^20   2351  1000  0.095  -0.686   +0.005 +- 0.055 (eng 0.018)   -0.085 +- 0.074    -0.083 +- 0.062
MC      2^22   5153  600   0.087  -0.665   +0.076 +- 0.066 (eng 0.031)   -0.075 +- 0.122    -0.036 +- 0.102
        pooled                             +0.041 +- 0.047 (0.048)       -0.080 +- 0.072    -> UNBIASED
(in brackets after the pooled eps: sd with the covariance of shared seeds across x, see protocol notes.)

Bands (pooled per regime, eps_null in percent of the band's D, covariance included):
              B1 (theta < 1/8)   B2 (1/8 - 9/32)   B3 (9/32 - 1/2)   B4 (> 1/2)       total
exact         +0.019 +- 0.044    +0.011 +- 0.041   -0.002 +- 0.046   -0.057 +- 0.056  -0.007 +- 0.041
MC            +0.142 +- 0.069    +0.065 +- 0.061   +0.004 +- 0.071   -0.040 +- 0.066  +0.041 +- 0.048
primes (X34)   2.00               1.79              1.22              0.60             1.39   (2^20 .. 2^24)
The largest band value, B1 in the MC regime, is 2.1 sd (one of ten numbers) and a tenth of the primes' B1.

Registered secondary checks:
* P2, engine only: T4 from the MC/GREG mode (8 runs, K = 2048) minus T4 from the exact mode at x = 2^18, z = 1061:
  +0.004 +- 0.026 percent of D: PASS (bands +0.03 +- 0.05, +0.08 +- 0.08, -0.07 +- 0.03, -0.02 +- 0.03).
* eps_null in X29's ratio convention (data rescaled by D/D_realised) differs from the absolute one by at most 0.008
  percent at every x: the D normalisation is not a source of bias either.
* Without the linear subtraction: eps = +0.095 +- 0.116 (exact), +0.176 +- 0.150 (MC): three times noisier, zero.
* The true cross term 2 sum L_2 Q_2/W1 lies between -0.0006 and +0.0004 at every x.
For orientation, the control against the primes at the same x (X29's calibration files): x = 2^18: control
T3/D = 0.106, T4/D = -0.713, W1/D = 0.0296; primes 0.117, -1.010, 0.0350. x = 2^20: control 0.095, -0.686, 0.0239;
primes 0.104, -0.948, 0.0279. The control is the same kind of object (diagonal-dominated, T4 of order -D); its T4 is
smaller in size because its product stops at z_main (cycle 3).

## Cycle 6: the control with logarithmic weights (registered 17:48:56, verdict 18:00:32): UNBIASED
The constant-weight control leaves out what exists only because Lambda carries log n: the three-point term with
log n on the doubled point (the lgamma form in hl29.c), the diagonal with log^2 weights, a density that falls like
1/log n. X34 describes its residual as a fraction of D, so these pieces deserved their own control.
Control: random sieve to z0 = 31, survivors thinned independently with probability w0/log(n+2) and weighted
max(log(n+2), w0): mean 2, density 1/log n, logarithmic weights, truncated HL exact in expectation
(E[sum E^2] = E[diag] + T3_g + T4 with T4 unweighted). hl29zl.c = hl29z.c with the original lgamma weight.
x = 2^18, 1500 realisations, exact regime:
    eps_null,log = +0.13 +- 0.17 percent of D (0.8 sd)   -> UNBIASED by the rule of cycle 1
    engine three-point term (lgamma form) minus the exact T3 of the control: 0.0000 percent of D
Gate at x = 1024 (20000 realisations): +0.06 +- 0.07. The thinning makes this control noisy (6.5 percent of D per
realisation), so the bound is 0.4 percent at 2.58 sd, against 0.1 for the constant-weight control; one x only.

## Scale of the residual against one random-sieve realisation (seen in the cycle 1 data, not registered)
* One realisation of the control scatters by 1.6 to 2.0 percent of D in eps_null (2.0 to 2.3 W1 in c_null), with a
  skewed distribution (skew -1.0 to -1.2, median +0.25 to +0.33 percent): 20 to 25 percent of the realisations show
  eps >= 1.4 percent at a given x. So a residual of 1.4 percent at ONE x would be an ordinary value for a random sieve.
* What a random sieve does not do is hold it: the same realisation at x and 2x has correlation 0.20 to 0.27 in
  eps_null, at 4x 0.08 to 0.10, at 8x 0.02. The primes hold 1.3 to 1.5 percent over 14 octaves with an x-to-x scatter
  of about 0.1 percent (X34), i.e. they are 15 to 20 times more rigid than the control in this statistic. The
  residual is a persistent offset of a very rigid object, not a fluctuation.

## Cycles 2, 4, 5, 7, 7b, 8: half-pinned hybrids, "the window at the origin against a typical window"
Two exact remarks fix what a hybrid can show.
* Translation. By the Chinese remainder theorem a random sieve by the primes l <= z0 is the pinned sieve (a_l = 0)
  shifted by a uniform k0 mod P(z0). When P(z0) << x the window holds many periods and pinned = random up to boundary
  terms: the null control already contains the deterministic small-prime structure for every modulus W << x.
  Pinning can only matter for P(z0) >> x, as "the window at the origin against a typical window".
* Hybrid A (the one asked for: true sieve up to z0, independent thinning with q = w0/ln x in place of the large
  primes) has a closed expectation, E[sum_h E^2] = (1/q^2 - 1) D# + (1/q - 1) T3# + sum_h (M - S_z0 (x-h))^2
  (D#, T3#, M: the unthinned pinned sieve; checked by simulation at x = 1024: 3.30996e7 +- 3.7e4 against 3.31149e7),
  and the pipeline value is the same expression averaged over translates. So the thinning contributes exactly
  nothing; the hybrid's residual is the deterministic number
      eps_hyb = -100 q^2 [G_pinned - mean over translates of G]/D,  G = bilinear energy of the unthinned sieve,
  i.e. the position of the pinned sieve among its translates, diluted by q^2 = 0.12 .. 0.45.

### Cycle 2, hybrid A (registered 17:14:59, verdict 17:40:41): NOT FROM SMALL PRIMES
Rule: SMALL-PRIME ORIGIN if some case with u = ln x/ln z0 >= 4 has eps_hyb >= +0.5 percent with the pinned sieve
2.58 translate-sd below its translates; NOT FROM SMALL PRIMES if |eps_hyb| <= 0.35 percent in all seven cases with
u >= 4. Result: the seven values are +0.0007, +0.0073 (2^18: z0 = 13, 19), -0.0001, +0.0007, +0.0064 (2^20: 13, 19,
31), +0.0001, +0.0036 (2^22: 13, 31) percent of D: at most 0.007 percent, 200 times below the primes' residual.
The true sieve up to z0 with thinning in place of the large primes shows no eps as long as z0 stays in the
fundamental-lemma range.
The verdict is weaker than it sounds, and I did not see that when I registered the rule: in those seven cases the
WHOLE bilinear energy of the small-prime sieve is only 0.0003 to 0.11 percent of the hybrid's D (translate mean,
after dilution), so no pinning effect could have reached 0.35 percent. What the verdict establishes is a bound: the
primes up to x^(1/4) cannot make 1.4 percent of D whatever they do. The bilinear energy of the sieve reaches the
percent level only for z0 = 61 .. 101 (0.8 to 4 percent of D), and there the W = 2 statistic is no longer clean.
Below u = 4 (reported as registered, not in the verdict) the hybrid acquires a NEGATIVE eps, an energy excess that
grows quickly with z0: -0.5, -1.3, -1.4 percent at 2^18 (z0 = 47, 61, 101), -0.7, -8.7 at 2^20 (61, 101), -0.04, -4.8
at 2^22 (47, 101). It comes with a linear energy sum L_2^2 that is 50 to 700 times that of a translate: the pinned
sieve stops counting like a random one (density mismatch 2e-4 to 5e-3), and what the W = 2 subtraction leaves of
that first-order term is the excess. At z0 = 101 it has the size of the primes' whole excess c W1 (8 percent of D
at 2^20). This is K_first physics, with the sign of K_first, not of eps.

x     z0   u     q^2    eps_hyb (pct of D)   translate sd   sum (E-L_2)^2 pinned/mean, z, rank     sum L_2^2 pinned/mean
2^18  13   4.86  0.175   +0.0007 *            0.0012         0.887   -0.59    53 of 200             0.56
2^18  19   4.24  0.220   +0.0073 *            0.0054         0.871   -1.40     9 of 200             0.93
2^18  31   3.63  0.275   +0.0555              0.0176         0.833   -3.13     0 of 200             3.2
2^18  47   3.24  0.334   -0.5195              0.0577         1.490   +8.85   200 of 200             65
2^18  61   3.04  0.371   -1.2643              0.0933         1.692  +13.00   200 of 200             81
2^18  101  2.70  0.453   -1.4361              0.2156         1.409   +7.58   200 of 200             50
2^20  13   5.40  0.141   -0.0001 *            0.0003         1.096   +0.47   140 of 200             0.51
2^20  19   4.71  0.178   +0.0007 *            0.0014         0.944   -0.54    61 of 200             0.56
2^20  31   4.04  0.223   +0.0064 *            0.0045         0.941   -1.44     9 of 200             12
2^20  47   3.60  0.270   +0.0428              0.0166         0.900   -2.57     0 of 200             8.9
2^20  61   3.37  0.301   -0.7066              0.0276         1.905  +25.35   200 of 200             123
2^20  101  3.00  0.367   -8.7098              0.0763         5.173  +109.7   200 of 200             426
2^22  13   5.95  0.117   +0.0001 *            0.0000         0.766   -1.26     4 of 120             0.49
2^22  31   4.44  0.184   +0.0036 *            0.0014         0.892   -2.66     0 of 120             0.95
2^22  47   3.96  0.224   -0.0446              0.0051         1.269   +8.78   120 of 120             62
2^22  101  3.30  0.303   -4.8280              0.0295         5.784  +161.0   120 of 120             696
(* = in the registered verdict. eps_hyb with the registered G = sum E^2 - sum L_2^2; the three right-hand blocks are
post hoc: position of the pinned sieve among its translates.)

Two things in this table were not predicted and are post hoc:
* Where the density mismatch is negligible, the LINEAR energy of the pinned sieve is half that of a translate
  (0.49 to 0.56). That has a one-line reason: in k = (n-1)/2 the class removed by a_l = 0 is centred, so the count
  of a divisor class in a window that starts at the origin is a rounding (error variance 1/12), for a random
  residue a flooring (1/6).
* The BILINEAR energy at W = 2 of the pinned sieve is 6 to 23 percent below the translate mean in eight of the
  nine cases in which the linear energy is not blown up (the ninth, 2^20/13, is 10 percent above), and it is the
  lowest of all translates in three of them. Same sign as the primes' eps. Cycles 4 and 5 are about this.

### Cycle 2, hybrid B (same registration, verdict 17:45:56): NO-EFFECT
The control itself with its small primes pinned: a_l = 0 for l <= 31, random residues for 31 < l <= 2351, x = 2^20
(MC regime), 600 realisations, against 30 fixed random residue sets for l <= 31 (40 realisations each), same
frozen estimator. eps pinned = +0.047 +- 0.070, translates -0.010 +- 0.041, between-translate sd 0;
Delta eps = +0.057 +- 0.081 percent of D (bands +0.12 +- 0.08, +0.06 +- 0.08, +0.04 +- 0.10, +0.01 +- 0.11).
Pinning the primes up to 31 at the true residue changes nothing measurable; a 1.4 percent effect is excluded at
16 sd. (P(31) = 1e11 >> x, so this is a real test of "origin against translate", unlike any modulus W << x.)

### Cycles 4, 5, 7, 7b, 8: the window at the origin has less bilinear energy than a typical window
The comparison is exact and needs no HL engine: one deterministic sieve (a_l = 0 for all odd l <= z0, no thinning,
constant weight), its window [1, x], against the same sieve with random residues (= random translates). Statistic:
sum_h (E - L_W)^2 with L_W built from the realisation's own residues mod the primes of W (X34's definition of the
linear part; null35c.c, gated against direct O(N^2) sums at W = 2, 210, 2310).

Cycle 5 (PRED_x35_5 registered 17:36:32, verdict 17:58:39). I had seen the deficit at W = 2 in the cycle 2 data and
suspected it of being a linear effect (at W = 2 the "bilinear" part still holds the linear modes of the characters
mod q > 2, which the origin halves), so I predicted TYPICAL at W = 210, 2310: at least six of the seven cases with
3.55 <= u <= 4.3 inside the middle 90 percent of their translates. The prediction FAILED and the registered
alternative, ORIGIN DEFICIT, holds: 7 of 7 in the lowest 5 percent at both W. P5b (registered 17:51:30 on the four
cases not yet seen: rank 0 and ratio in [0.80, 0.90] at W = 2310): PASS, 0.865, 0.872, 0.866, 0.831.

x     z0   u     n    | W = 2: ratio  rank  L-ratio | W = 210: ratio  rank | W = 2310: ratio  z      rank  L-ratio | Q_2310/D   deficit (pct of D)   translate sd
2^18  19   4.24  200  |  0.871    9      0.9 |  0.832    1 |  0.806   -2.52    0      0.9 |  0.136     +0.026              0.010
2^18  31   3.63  200  |  0.833    0      3.2 |  0.876    0 |  0.868   -3.59    0      1.1 |  0.794     +0.104              0.029
2^18  47   3.24  200  |  1.490  200     65.3 |  0.850    0 |  0.838   -5.92    0     15.9 |  2.252     +0.364              0.061
2^18  61   3.04  200  |  1.692  200     81.2 |  0.841    0 |  0.822   -7.90    0     21.6 |  3.486     +0.621              0.079
2^18  101  2.70  200  |  1.409  200     50.2 |  0.860    0 |  0.866   -6.28    0     15.7 |  6.702     +0.900              0.143
2^20  31   4.04  100  |  0.936    3     11.2 |  0.898    0 |  0.882   -4.03    0      2.6 |  0.356     +0.042              0.010
2^20  41   3.73  100  |  0.878    0      5.3 |  0.895    0 |  0.873   -4.75    0      1.7 |  0.731     +0.093              0.020
2^20  47   3.60  100  |  0.900    0      7.9 |  0.871    0 |  0.859   -6.71    0      2.5 |  1.213     +0.171              0.025
2^20  61   3.37  100  |  1.903  100    102.7 |  0.874    0 |  0.865   -7.28    0     29.4 |  2.032     +0.274              0.038
2^20  101  3.00  100  |  5.177  100    424.7 |  0.897    0 |  0.872   -8.23    0    128.0 |  4.418     +0.566              0.069
2^22  47   3.96  60   |  1.271   60     58.6 |  0.872    0 |  0.866   -8.32    0     15.1 |  0.606     +0.081              0.010
2^22  71   3.58  60   |  0.905    0     15.5 |  0.823    0 |  0.831  -11.49    0      4.7 |  1.499     +0.253              0.022
(ratio = pinned/translate mean of sum (E - L_W)^2; rank = number of translates below the pinned sieve; L-ratio =
the same ratio for the linear energy sum L_W^2; deficit = -(pinned - mean) in percent of the sieve's D.)

* At W = 2310 the origin window has 0.81 to 0.88 of the bilinear energy of an average translate in all twelve cases
  (mean 0.854) and less than every one of its 60 to 200 translates, z = -2.5 to -11.5.
* The fraction does not move with z0 (19 to 101), x (2^18 to 2^22) or u (2.7 to 4.2), and it is blind to the
  linear energy: the L-ratio runs from 0.9 to 128 while the bilinear ratio stays at 0.86.
* At W = 2 the deficit is visible only while the linear energy is near normal (ratio 0.83 to 0.94) and is buried
  under an excess (1.3 to 5.2) once the pinned sieve's density mismatch blows the linear modes up. That is the
  W-dependence X34 found for the primes: r(W = 2) = +0.06, r(W >= 210) = -0.60.
* In units of the sieve's own D the deficit grows with z0 like the bilinear energy itself: 0.03, 0.10, 0.36, 0.62,
  0.90 percent at 2^18 (z0 = 19 .. 101), 0.04 to 0.57 at 2^20, 0.08 and 0.25 at 2^22.

Cycle 4 (PRED_x35_4, registered 17:33:45, the same comparison with the W = 2 statistic on fresh z0): NOT RUN for lack
of time, and superseded by cycle 5. From the three of its seven P4a cases that cycles 2 and 5 contain: 2^22/47 fails
(ratio 1.27, above every translate), 2^20/41 and 2^22/71 pass (0.878 and 0.905, rank 0). No verdict.

Cycles 7 and 7b (registered 17:54:35 and 18:01:50, verdicts 18:02:46 and 18:06:13): towards the primes, u -> 2.
Both registered predictions FAILED, in the direction announced as the risk in their own registrations.
* Cycle 7 (same statistic, z0 = 151 .. 509 at 2^18, 151 and 211 at 2^20): P7 fails, 1 of 4. Only 2^20/151 (u = 2.76) is
  still clean: ratio 0.847, below all 80 translates, deficit 1.10 +- 0.12 percent of D. In the others the pinned
  sieve's density mismatch (linear energy 200 to 650 times a translate's) leaves an excess in Q_W: ratios 1.03, 1.27,
  1.54, 1.23 at 2^18 (z0 = 151, 211, 307, 509), 0.99 at 2^20/211.
* Cycle 7b (every realisation normalised to mean 2 in its own window; null35d.c, gated): P7b fails, 4 of 6.

x     z0   u     n    | W = 2: ratio  rank  L-ratio | W = 210: ratio  rank | W = 2310: ratio  z      rank  L-ratio | Q_2310/D   deficit (pct of D)   translate sd
2^18  61   3.04  100  |  0.909    1     37.9 |  0.816    0 |  0.803   -8.44    0      4.9 |  3.487     +0.685              0.081
2^18  101  2.70  100  |  0.886    0     24.1 |  0.862    0 |  0.872   -5.59    0      3.3 |  6.714     +0.859              0.154
2^18  151  2.49  100  |  0.952    6     13.6 |  0.972    9 |  0.984   -0.82   18      2.3 | 10.123     +0.166              0.203
2^18  211  2.33  100  |  1.309  100     92.6 |  1.074  100 |  1.092   +4.81  100     11.4 | 13.099     -1.205              0.251
2^18  307  2.18  100  |  2.217  100    347.9 |  1.169  100 |  1.184  +10.07  100     40.6 | 16.449     -3.033              0.301
2^18  509  2.00  100  |  1.419  100    144.1 |  1.190  100 |  1.218  +12.02  100     18.1 | 21.293     -4.645              0.386
2^20  101  3.00  60   |  1.170   60    109.0 |  0.806    0 |  0.811  -11.08    0     14.6 |  4.418     +0.833              0.075
2^20  211  2.59  60   |  1.107   60     61.8 |  0.916    0 |  0.925   -5.12    0     10.1 |  9.796     +0.734              0.143
2^20  509  2.22  60   |  2.940   60    584.2 |  1.197   60 |  1.201  +14.17   60     76.6 | 17.456     -3.511              0.248
2^20  1021 2.00  60   |  2.378   60    438.8 |  1.518   60 |  1.552  +41.04   60     61.1 | 23.469    -12.945              0.315
  (self-normalised; columns as above.) The deficit holds down to u = 2.6 (0.80, 0.87 at 2^18/61, 101; 0.81, 0.93 at
  2^20/101, 211; 0.7 to 0.9 percent of D) and is gone at 2^18/151 (0.98, rank 18 of 100); below u = 2.4 the pinned
  sieve shows an EXCESS that grows to 4.6 and 12.9 percent of D at u = 2. The cause is visible in the L-ratio: the
  linear energy of the pinned sieve is 10 to 600 times a translate's even after normalisation, because the density
  of z0-rough numbers is not flat across the window (below z0^2 they are the primes), and that smooth profile is
  not in L_W. At u = 2 the pinned set is the primes with a constant weight; Lambda's log n is what removes this
  term in X34's pipeline. So the constant-weight sieve is a clean probe of the origin effect only for u >= 2.6.
* Useful by-product: the translate-mean bilinear energy sum Q_2310^2 at u = 2 is 21.3 percent of D at 2^18 and 23.5
  at 2^20; the HL value for the primes from X34's and X29's numbers, D(1+T3+T4) + 2.845 W1, is 20.7 and 23.6.

Cycle 8 (registered 18:09:07, verdict 18:12:13): the two fingerprints of X34's residual, asked of the origin
deficit (null35e.c, gated; self-normalised; 2^18/101, 2^20/101, 2^20/151; pooled). MIXED.
    deficit in percent of the D of the cell     B1      B2      B3      B4      3 not| h   3 | h    total
    pinned sieves, origin against translates    1.33    1.14    0.90    0.50    0.87       1.06     0.84 .. 1.08
    primes, true against HL (X34)               2.00    1.79    1.22    0.60    ratio 1.63 : 1      1.39
* P8a (band profile like the primes, B4/B1 < 0.7): PASS, 0.37 against the primes' 0.30. Relative to B1 the sieve
  has 1 : 0.86 : 0.67 : 0.37 and the primes 1 : 0.90 : 0.61 : 0.30; by case 0.21, 0.47, 0.33.
* P8b (class weight like the primes, ratio 3 not| h to 3 | h in [1.2, 2.2]): FAIL, 0.82 (0.80, 0.87, 0.79 by case)
  against the primes' 1.63. The sieve's deficit is close to a plain fraction of D in each class (slightly more for
  3 | h); the primes' residual leans the other way.

## Cycle 3: how much of the HL reference hangs on the primes above z (registered 17:26:08; deterministic)
Engine files only, no realisations. d(.) = (all products cut at z) - (full product), constant weight ln x in both,
in percent of D. Part A, W = 2 (ana3.py, 18:09:24):

x = 2^18      z = 1061 (x^0.56)   4243 (x^0.67)   16001 (x^0.78)   131071 (x^0.94)   full product
T4/D             -71.19            -78.19           -82.00           -84.57            -85.19
HL[sum L_2^2]/D   +4.68             +0.51            -2.13            -4.27             -4.81
HLQ_2/D           34.71             31.88            30.70            30.28             30.19
d HLQ_2           +4.52             +1.68            +0.51            +0.09              0
(x = 2^17: d HLQ_2 = +4.51, +1.56, +0.42, +0.10 for z = 719, 2879, 11519, 65521.)

* P3a (d HLQ_2(z_main) in [+1.0, +3.0] percent of D): FAIL, +4.51 and +4.52. The direction is the predicted one, the
  size is not: the bilinear reference at W = 2 moves by 4.5 percent of D between z = x^0.56 and the full product,
  and still by 0.5 percent between z = x^0.78 and the full product.
* The four-point term moves by 14 percent of D and the linear term by 9.5; they cancel to two thirds.
* At the full product HL[sum L_2^2] is NEGATIVE (-4.8 percent of D here, -2.85 W1 with Lambda's weights in X34): the
  formal HL two-point model is not the second moment of any ensemble, so "the HL value of sum Q^2" for the primes
  is a formal number as well, and its distance to any honest finite sieve model is several percent of D at W = 2.

Part B, W = 210 and 2310 (X34's hl3.c with the product cut; x = 8192, z_main = 149; verdict 18:12:23). Reduced and
repaired: my run script had a shell bug (a function overwrote the variable z), so the z-cut runs for W = 210, 2310
were missing; I made those two by hand, and dropped x = 16384 and the cross-term run for time.
    d HL[sum Q_W^2] (z_main - full product) = +4.38 (W = 2), +0.57 (W = 210), +0.40 (W = 2310) percent of D
    (dT4 = +18.9, d HL[sum L_W^2] = +14.6, +18.4, +18.6: at W >= 210 the linear term takes 97 to 98 percent of it).
* P3b (|d| <= 0.35 percent of D at W = 210, 2310): FAIL, +0.57 and +0.40, one x instead of two, cross term ignored.
  The bilinear reference at X34's W is ten times more robust than at W = 2, but it still moves by 0.4 to 0.6 percent
  of D, a third of eps, between a sieve cut at x^0.56 and the full product; with the positive sign, so against an
  honest finite sieve the primes' deficit would be larger, not smaller. At x = 8192 only: I do not know how this
  scales with x.

## What this means for the 1.4 percent residual of the primes
1. It is not the pipeline. On objects for which truncated HL is exact, the same engines, normalisations, band split
   and estimator return eps = 0 to +-0.04 percent in the exact regime and +-0.05 in the MC/GREG regime, and with
   logarithmic weights 0.13 +- 0.17. X34's -eps D stands as a property of the primes (or of the two Lambda-specific
   pieces no random control reaches: the closed form of HL[sum L_W^2] at W = 2310 beyond x = 8192, and the prime
   powers).
2. It is not a fluctuation. One random-sieve realisation scatters by 1.6 to 2 percent of D, but loses its value
   within two octaves; the primes hold theirs over fourteen.
3. It is not made by the small primes in the fundamental-lemma range in the sense of the hybrid that was asked for:
   with thinning in place of the large primes, the pinned sieve up to x^(1/4) holds less than 0.1 percent of D of
   bilinear energy in total (cycle 2), and pinning the primes up to 31 inside the control changes nothing (0.06 +- 0.08).
4. Candidate mechanism, found here (cycles 5, 5b; limits in 7, 7b): HL is an average over residues, that is over
   translates of the sieve. The primes are the window at the ORIGIN of a sieve that is symmetric under n -> -n.
   For every pinned sieve with z0 <= x^0.37 the origin window has 13 to 14 percent less bilinear energy
   sum (E - L_W)^2 (W = 210, 2310) than the average translate, and less than every single translate (14 cases,
   60 to 200 translates each). In percent of D the deficit grows as z0 approaches sqrt x: 0.03, 0.10, 0.36, 0.62,
   0.90 at 2^18 (u = 4.2 .. 2.7), 0.6 to 0.8, 1.10 and 0.73 at 2^20 (u = 3.0, 2.76, 2.59). It has the sign of eps, sits where
   X34's r sits
   (in the bilinear part from W = 210 on; at W = 2 it is hidden under the linear modes, as r(W = 2) = +0.06 against
   r(W >= 210) = -0.60 for the primes), and has reached 0.7 to 1.1 percent of D at u = 2.6 .. 2.8; the primes, u = 2,
   have 1.4.
   For the primes the HL bilinear energy is D(1+T3+T4) + 2.845 W1 = 0.21 D at 2^18 and 0.24 D at 2^20 (X34's and X29's
   numbers, not recomputed; my random sieve at u = 2 has 0.213 D and 0.235 D), so eps is 6 to 7 percent of it: the
   fraction would have to fall from 13.5 percent at u = 2.7 to half of that at u = 2.
   No derivation. A heuristic for sign and size: a pair pattern {n, n+h} reflected at the origin is again a pair
   pattern with the same h, so the boundary error at the left end of [1, x] in the count of a pattern class mod
   d1 d2 nearly cancels between (d1, d2) and (d2, d1) as long as h << d1 d2 <~ x, while at a random translate the two
   ends are independent. Moduli d1 d2 >> x have no boundary to cancel, and they carry most of the bilinear energy
   near u = 2, which would make the fraction fall there. The linear analogue is exact and visible in the data: the
   linear energy of the pinned sieve is one half of a translate's (rounding instead of flooring). The heuristic
   predicts a deficit strongest at small h, and that is what cycle 8 finds (registered test, passed): by band the
   sieve deficit is 1.33, 1.14, 0.90, 0.50 percent of the band's D, the primes' eps 2.00, 1.79, 1.22, 0.60: the same
   profile at two thirds of the size, from sieves that stop at z0 = x^0.37.
   Against it (registered test, failed): the class weight. The sieve deficit is nearly the same fraction of D for
   3 | h and 3 not| h (ratio 0.82); the primes' residual is 1.6 times larger for 3 not| h (my conversion of X34's
   class values r = -0.557, -0.431, -0.171, -0.139 to units of the class D). So either the origin effect is only part
   of eps, or its class weight changes between u = 2.7 and u = 2; I cannot tell which.
5. What is NOT shown: that the primes' eps IS this effect. Between u = 2.7 and u = 2 my constant-weight sieves fail
   as a probe (cycles 7, 7b: both registered predictions failed there): the density of z0-rough numbers is no
   longer flat across the window, and what that leaves in Q_W is an excess several times larger than the deficit.
   The primes with Lambda weights do not have that problem, but for them "the average translate" is only available
   as HL.
6. The reference itself is soft at the scale of eps (cycle 3): the formal HL value of the bilinear part is not the
   mean of any ensemble (its linear companion is negative), and it differs from a real sieve cut at x^0.56 by 4.5
   percent of D at W = 2 and by 0.4 to 0.6 percent at W = 210, 2310 (x = 8192 only). That shift has the wrong sign to
   explain eps, but it means "true minus HL" at the 1 percent level is a statement about a formal reference.
7. Tests that would decide (not done):
   * the primes in a window [y, y + x] with y >> x, through X34's pipeline (weights log n, same HL reference): both
     ends are then generic, and if eps is an origin effect it must vanish, or drop to a fraction, there. This is
     the direct analogue of "pinned against translate" for the real primes and needs no new theory;
   * the class weight of the origin deficit as z0 grows (cycle 8 has it at u = 2.7 .. 3.0 only), and X34's class
     values in units of the class D computed directly instead of by my conversion;
   * the pinned sieve between u = 2.6 and u = 2 with weights that flatten the local density of the rough numbers
     (the analogue of Lambda's log n); cycles 7 and 7b show that a constant weight is not enough there.

## Protocol notes
* Ten PRED files (PRED_x35_1, 2, 3, 4, 5, 5b, 6, 7, 7b, 8), each with a sha256 file that also hashes the frozen analysis
  script, the run script and the C sources, all read-only; every registration time is in the .sha256 file and in
  CYCLES_x35.md. No reruns, no selection of realisations. Scoreboard of registered predictions: cycle 1 UNBIASED
  (rule from the task), P2 pass, hybrid A and B as predicted, cycle 6 as predicted, P5b pass, P8a pass; FAILED:
  P5 (my prediction TYPICAL; the registered alternative held), P7, P7b, P8b, P3a (window missed, direction right),
  P3b (on half of its data); P4 not run. Six of my own forecasts failed; none of them touches the cycle 1 verdict.
* Cycle 3 part B: a bug in my run script (a shell function overwrote z) left the z-cut runs for W = 210, 2310
  unmade; found at 18:10, the two runs at x = 8192 were made by hand, x = 16384 and the cross-term run dropped. The
  verdict file of part B was written from the frozen function, not by the frozen main.
* Not run: the optional extensions of cycle 1 (small z = 31 at 2^18 and 2^22; x = 2^23) and cycle 4 (q4.sh), both
  dropped for time when cycles 5 to 7b were put first. The registered x of cycle 1 stop at 2^22.
* Slips: (1) the realisations of cycle 1 at different x share seeds, hence the residues of the common primes, so the
  registered pooled sd (independence across x) is slightly too small; the corrected sd is given next to it and
  changes no verdict. (2) Tiny-x dry runs of the cycle 3 quantities were seen before PRED_x35_3; it says so.
  (3) Cycle 4 was registered on a statistic (W = 2) that I then recognised as contaminated by linear modes; cycle 5
  repeats it at W = 210, 2310. (4) Interim looks at running queues happened in cycles 2, 5, 7 and 8 and are logged
  with their times; PRED_x35_5b, 7 and 7b were written after such looks and say what had been seen. (5) The rule of
  hybrid A could not have come out otherwise for u >= 4 (see its section). (6) One gate35 crash (array bound),
  unused. (7) Waiting: one loop with `read -t` (90 s), one awk busy-wait (55 s, a second CPU-bound process next to
  my queue), later foreground until-loops with sleep 2 (five, 0.3 to 3.5 minutes each); otherwise background
  waiters. (8) The harness stores the output of background jobs under /tmp; my code wrote nothing there. (9) One
  shell line lost its `cd` (a stray `&`); it only listed files.
* Machine: one queue at a time, nice 10, ulimit -v 700000 (1300000 for hl29z/hl29zl), every run under 12 minutes.
  Overlaps with the running queue: a 48 s gate (bern_gate, tiny x), the 22 s of tiny-x gate runs of cycle 6, a few
  second-long dry runs, and the python analyses. Queues were stopped and re-chained seven times, always by PID
  of my own processes; a running run script was interrupted once (q3.sh in part B, 18:10:44). Monitor tool not used.
  No tool call was denied.
  Nothing written outside x35_null; X29/X34 files only read. `grep` and /usr/bin/time fail under the ulimit (their
  wrapper needs address space); awk and bash `time` used instead.

## Files (all in /home/bas/tien-experimenten/nacht/x35_null)
PRED_x35_{1,2,3,4,5,5b,6,7,7b,8}.md with .sha256 (read-only); CYCLES_x35.md (log with UTC times); verdict_x35_1.txt,
verdict_x35_2a.txt, verdict_x35_2b.txt, verdict_x35_3.txt, verdict_x35_3b.txt, verdict_x35_5.txt, verdict_x35_6.txt,
verdict_x35_7.txt, verdict_x35_7b.txt, verdict_x35_8.txt; corr_x35_1.txt, bands_x35_1.txt, posthoc_x35_2.txt, table_x35_2a.txt,
posthoc_x35_5.txt, table_x35_5.txt, table_x35_7b.txt, bands_x35_5.txt, mismatch_x35.txt.
Code: null35.c (X34's energy5.c on the random sieve), null35b.c (pinned/fixed residues, thinning, one-line output),
null35c.c (plus the W-level linear part), null35d.c (plus self-normalised weights), null35e.c (plus band and class
cells), hl29z.c (X34's hl29.c with the product cut at z), hl29zl.c (same with the lgamma three-point weight), hl3z.c (X34's hl3.c with the product cut at
z), gate35.c (brute-force gate), bern_gate.c (closed form of hybrid A); verdict1.py, verdict2a.py, verdict2.py,
ana3.py, ana3b.py, verdict4.py (not run), verdict5.py, verdict6.py, posthoc7.py, posthoc7b.py, verdict8.py, corr1.py, bands1.py,
posthoc2.py, posthoc5.py, bands5.py, table2.py, table5.py, table7b.py; q1.sh .. q8.sh, chain*.sh.
Data in c1/, c2/, c3/, c5/, c6/, c7/, c7b/, c8/; gates in g_*.txt, gt*/.
