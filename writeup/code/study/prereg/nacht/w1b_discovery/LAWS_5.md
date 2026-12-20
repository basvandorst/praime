# W1b registration 5 (2026-12-16 ~23:17 UTC; exact time = mtime of LAWS_5.sha256). Zero-bias law.

Status: D_n for n = 22..26 exist on disk. Residue-class statistics computed from them so far: only k = 12
(LAWS_4 test, signs). Nothing for k = 8, 10, 14, 16 or for any quantitative comparison.

Post-hoc explanation of X1/X2 (derived after the LAWS_4 test, from the training data and the L-function
structure): for a Dirichlet character chi mod t^k over F2 (all characters are even), L(u,chi) has the trivial zero
u = 1; for 1 <= m < k the mean over chi of sum_{all zeros} rho^m is 0 (no f = 1 mod t^k of degree m), hence the
mean over chi of sum_{nontrivial zeros} rho^m is exactly -1. With |rho| = sqrt 2 and the diagonal approximation,
corr(n, n+m) = -2^(-m/2) / dbar(k), dbar(k) = mean number of nontrivial zeros = k - 3 + 2^(2-k).
Training check (n = 16..21, pooled means, lag 1 / 2 / 3, prediction in brackets):
k=8: -0.128 (-0.141), -0.119 (-0.100), -0.089 (-0.071); k=10: -0.104 (-0.101), -0.107 (-0.071), -0.034 (-0.051);
k=12: -0.076 (-0.079), -0.066 (-0.056), -0.027 (-0.039); k=14: -0.050 (-0.064), -0.032 (-0.046), -0.016 (-0.032)
(k = 14 approaches the prediction as n grows: lag 1 at n = 20, 21 is -0.070, -0.081).

## Z1 (quantitative, 'low' mode = classes of P mod t^k)
For k in {8, 10, 14, 16} and lag m in {1, 2, 3}: pooled mean of corr(n, n+m) over the test pairs
(lag 1: n = 21..25; lag 2: n = 21..24; lag 3: n = 21..23) lies within pred +- tol,
pred = -2^(-m/2) / (k - 3 + 2^(2-k)), tol = 3 / sqrt(#classes * #pairs) + 0.01
(sampling noise of the pooled mean, plus 0.01 for the prime-power and finite-n effects seen at k = 14).
Pass = at least 10 of the 12 (k, m) cells within tolerance AND all four lag-1 cells within tolerance.

## Z2 ('top' mode = top k coefficients below t^n = low k+1 coefficients of the reversed polynomial)
Same prediction with k replaced by k + 1: pred = -2^(-m/2) / (k - 2 + 2^(1-k)).
For k in {8, 10, 14}, m in {1, 2, 3}, same pairs and tolerance (#classes = 2^k).
Pass = at least 7 of the 9 cells within tolerance AND all three lag-1 cells within tolerance.
