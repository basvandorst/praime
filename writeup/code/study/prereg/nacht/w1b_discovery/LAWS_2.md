# W1b registration 2 (2026-12-16 ~23:30 UTC, before any A(n,h) computation at n >= 22)

Data seen so far at n >= 22: only sigma(n) for n = 22..26 (the LAWS_1 test). No twin count A(n,h) at n >= 22 has
been computed. Code: dump.c (A, W, D tables), lags.c (correlations), sigpred.py (L1 predictor).

## T1 (existence: no empty admissible shift)
For every h != 0, deg h < n, t(t+1) | h: A(n,h) >= 1.
Training: true for every n = 4..21 (min_h A(n,h) = 2,4,4,8,10,16,26,42,74,140,238,444,776,1408,2528,4658,8446,15444).
Test: n = 22..26, all h. Pass = zero h with A = 0 at all five n.

## X1 (cross-degree anticorrelation of twin errors for a fixed shift)  [the main twin candidate]
Definitions. g ranges over 1 <= g < 2^(n-2) (h = t(t+1)g). S(g) = prod over irreducible P of degree e >= 2 dividing g
of (2^e - 1)/(2^e - 2). For each n and each d = deg g: c(n,d) = sum_{deg g = d} A(n,g) / sum_{deg g = d} S(g).
R_n(g) = (A(n,g) - c(n,d) S(g)) / sqrt(c(n,d) S(g)).
corr(a,b) = Pearson correlation of R_a(g) and R_b(g) over all 1 <= g < 2^(a-2) (a < b; same g, i.e. same h).
Training values (n = 10..21, lags.c): lag 1 negative at all 11 pairs, (n + 1/2) * corr(n,n+1) has mean -1.96,
sd 0.31 (corr ~ -2/n); lag 2 negative at all 10 pairs; lag 3 negative at all 9 pairs (smallest -0.005).
Sampling noise of a correlation over N = 2^19 shifts is ~0.0014, so the spread is structural; the band below is
the training mean +- 3 structural sd.
X1a test: for (n, n+1) = (21,22), (22,23), (23,24), (24,25), (25,26): (n + 1/2) * corr(n,n+1) in [-2.9, -1.0].
  Pass = all 5 inside.
X1b test: corr(n, n+2) < 0 for n = 20, 21, 22, 23, 24. Pass = all 5.
X1c test: corr(n, n+3) < 0 for n = 19, 20, 21, 22, 23. Pass = at least 4 of 5.

## Sigma laws (test via the L1 identity, which passed 23/23 exact checks; computed with sigpred.py after this
## registration, irreducibles of degree <= 20 needed)
C1: for 27 <= n <= 40, sigma(n) = 0 exactly when 8 | n (i.e. n = 32, 40). Training: zero at 8, 16, 24 only, n = 4..26.
C2: for 27 <= n <= 40 with sigma(n) != 0, every irreducible factor of sigma(n) has degree <= floor(log2 n).
C3: sigma(2p) = (t^2+t+1)^p for p = 17, 19 (n = 34, 38). Training: p = 3, 5, 7, 11, 13.
Pass for each: holds at every listed n.
