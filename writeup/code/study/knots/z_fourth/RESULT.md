# Registered Z test of the fourth-cumulant sign pattern (KNOTS 9gg twin)

Registration: PREDICTION.txt (Thu Dec 24 15:57:56 UTC 2026, before any run). Script zfourth.py, logs runA.log, runBC.log.
S_k = sum_{p in [x,2x], p = 1 mod 4} (p/k), k odd squarefree, weight Phi_4(k/M), k <= 4M. kappa4_c = m4 - 3 m2^2 (central).
s.e.: jackknife over 8 equal-weight k-blocks (underestimates shared-prime error).

| clause | x | M | N | m2/N | kappa4_c/N^2 | s.e. | -2/N (indep. signs) | corrected |
|---|---|---|---|---|---|---|---|---|
| (a) M=2x | 1500 | 3e3 | 95 | 1.018 | +0.0017 | 0.113 | -0.0211 | +0.023 |
| (a) | 3000 | 6e3 | 172 | 0.997 | -0.0671 | 0.048 | -0.0116 | -0.055 |
| (a) | 6000 | 1.2e4 | 324 | 1.018 | -0.0769 | 0.036 | -0.0062 | -0.071 |
| (b) M=4x^2 | 500 | 1e6 | 36 | 0.998 | -0.0521 | 0.0048 | -0.0556 | +0.0035 |
| (b) | 1000 | 4e6 | 67 | 0.999 | -0.0278 | 0.0033 | -0.0299 | +0.0021 |
| (b) | 2000 | 1.6e7 | 122 | 0.9995 | -0.0116 | 0.0011 | -0.0164 | +0.0048 |
| (c) M=10x^2 | 500 | 2.5e6 | 36 | 0.998 | -0.0531 | 0.0026 | -0.0556 | +0.0025 |
| (c) | 1000 | 1e7 | 67 | 0.999 | -0.0310 | 0.0015 | -0.0299 | -0.0011 |

## Verdict against the registration (as written)
- (a) negative at all three x, beyond 2 s.e. at two: FAIL (negative at 3000 and 6000 only; 2.1 s.e. at x = 6000, 1.4 at 3000; +0.002 +- 0.11 at 1500). Magnitude clause unusable (W ~ 0.1 or negative: the unweighted shell shows almost no second-moment excess, m2/N = 1.00-1.02).
- (b) positive, magnitude 0.01-0.1: FAIL. kappa4_c/N^2 is negative at all three x.
- (c) consistent with 0 within 2 s.e.: FAIL at both x.

## Diagnosis (post hoc, not registered)
The registration used the wrong baseline. For N independent signs +-1, kappa4 = N(1 - 3) = -2N exactly (kurtosis of a sign is 1), so the model value at k far above the primes is kappa4_c/N^2 = -2/N, not 0. The measured values at M = 4x^2 and 10x^2 are -1.87, -1.86, -1.42, -1.91, -2.08 in units of N: the independent-sign term. After subtracting it (last column): (b) is positive at all three x (+0.0035 +- 0.005, +0.0021 +- 0.0033, +0.0048 +- 0.0011), i.e. +0.13 N, +0.14 N, +0.58 N in units of N; the control (c) is +0.0025 +- 0.0026 and -0.0011 +- 0.0015, consistent with 0. (a) stays negative at the two larger x (-0.055 +- 0.048, -0.071 +- 0.036).
So the F_q[t] sign pattern (negative at the two-prime point, positive at the four-prime point, zero far above) is what the corrected numbers show, at 1-4 jackknife s.e., but this reading is post hoc: the registered test failed on its baseline. The F_q[t] comparison at d = 2n should likewise be read against -2/I (independent signs), not 0: at q = 3, n = 3 (I = 8) the exact +0.098 I^2 sits 0.35 I^2 above that baseline.

Magnitudes: the registered 0.01-0.1 of N^2 came from F_q[t] with I = 8-39; in Z the four-prime excess is of order N (0.1-0.6 N), so it scales like the diagonal, not like N^2: a fresh registration should state it as c N with c in [0.1, 1].
