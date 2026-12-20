# W1b registration 4 (written 2026-12-16, see sha256 file mtime). Linear analogue of X1.

Status of test data: D_n for n = 22..26 exist on disk; no residue-class statistic has been computed from them.

Observation behind it (training n = 14..21): the twin anticorrelation X1 has a linear counterpart. For the
irreducibles of degree n, let N_n(a) = #{P : P mod t^k = a} ('low' mode, classes a with a(0) = 1, 2^(k-1) classes)
or N_n(a) = #{P : top k coefficients below t^n of P = a} ('top' mode, 2^k classes, a short-interval count).
z_n(a) = (N_n(a) - mean_a N_n) / sqrt(mean_a N_n). corr(n, n') = Pearson correlation of z_n and z_n' over classes
(linlag.py). Training with k = 12, n = 15..21: lag 1 negative at 6/6 pairs in both modes (-0.023 .. -0.093),
lag 2 negative at 5/5 pairs in both modes (-0.025 .. -0.093). Sampling noise ~ 1/sqrt(#classes) = 0.022 (low),
0.016 (top), so the sign is significant per pair only at the 1.5-4 sigma level; hence the 4-of-5 clauses.

## X2 (k = 12)
X2a low, lag 1: corr(n, n+1) < 0 for at least 4 of the 5 pairs n = 21..25.
X2b low, lag 2: corr(n, n+2) < 0 for at least 4 of the 5 pairs n = 20..24.
X2c top, lag 1: corr(n, n+1) < 0 for at least 4 of the 5 pairs n = 21..25.
X2d top, lag 2: corr(n, n+2) < 0 for at least 4 of the 5 pairs n = 20..24.
Global: pooled over the 20 test correlations, the mean is below -0.02 (training pooled mean -0.064).
