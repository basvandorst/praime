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
