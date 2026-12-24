# Fourth-cumulant profile of the Legendre columns per class, registered (z_kappa4 fork, 24 Dec 2026)

Files: `colsums4.py` (per-group column sums, odd k <= 8 x_c, 16 prime groups: 0-7 class 1 mod 8, 8-15 class 5 mod 8),
`colsums4big.py` (300000 random odd k in [0.5, 4] x_c^2, no p^2 | k for p < 1000), `analyze4.py` (exact decomposition and
16-group prime bootstrap), `train_analysis.log` (cell [60000, 90000), N = 1330), `PREDICTION.txt` + `PREDICTION.sha`
(registered 19:55 UTC before the test cell), `test_analysis.log` (cell [300000, 400000), N = 3920). The npz files were deleted.

## Statistic (exact)
Per odd squarefree column k: S = sum_p (k/p), P = #{p : p does not divide k}. The sum over ordered 4-tuples of distinct primes
of chi_a chi_b chi_c chi_d is exactly D4 = S^4 + 3P^2 - 10P - 6(P - 2) S^2 (the weighted version with group multiplicities is
in `analyze4.py`; it is what the bootstrap uses). Reported per r-bin (r = k/x_c): V = E[(S^2 - P)/P], D4r = E[D4]/P^2,
Wick = 3V^2, R4 = D4r - Wick. R4 = 0 for independent signs and for any Gaussian field with the bin's pair covariance.
C4 = E[S^4 - 3P^2 + 2P]/P^2 (the directive's definition) is also in the logs; it equals D4r + 6(P-2)V/P + ... and is dominated by the pair term.

## Training cell [60000, 90000)
R4 is at noise level (|R4| < 0.04, s.e. 0.02-0.03) everywhere except the near field r in [0.8, 1.27) of the class p = 1 mod 8:
0.26 +- 0.07 and 0.70 +- 0.12 (class 5 mod 8: -0.006 and -0.13 +- 0.05). At the pair scale k in [0.7, 2] x_c^2 pooled: -0.037 +- 0.012.

## Registered clauses and test cell [300000, 400000) (N = 3920, 16-group bootstrap)
| clause | prediction | measured | result |
|---|---|---|---|
| A pair scale pooled | R4 negative, abs in [0.01, 0.08] | -0.0014 +- 0.0123 (bins -0.025, -0.019, +0.056) | FAIL: consistent with 0 |
| B near field 1 mod 8, r in [0.8, 1.0), [1.0, 1.27) | R4 > 0.2 in both bins | 0.490 +- 0.075, 0.508 +- 0.081 | PASS (6.5 and 6.3 s.e.) |
| B difference 1 mod 8 minus 5 mod 8 | > 0.3 | 0.525 +- 0.079, 0.544 +- 0.085 | PASS |
| C far field r in [2.54, 8.06) pooled | abs(R4) < 0.08 in every bin | 0.053, 0.019, -0.028, -0.024, 0.004 (s.e. 0.011-0.022) | PASS 5/5 |
Tally: 2 of 3 clauses (A fails toward the null: the pair-scale four-point term is zero within 0.012, Gaussian closure holds there).

## Reading (computed)
1. The connected four-point part of the Legendre columns is zero (within 1-2 % of P^2) everywhere in r from 0.1 to 8 and at the pair scale,
   for both classes, EXCEPT at k ~ p (r in 0.8-1.27) in the class p = 1 mod 8, where R4 = +0.5 P^2, six s.e., at two cells.
2. The discriminator registered in B decides the scaling: (N/p)^2 falls by a factor 2.58 from the training to the test cell, while R4 stays
   at 0.5 (training 0.26 / 0.70, test 0.49 / 0.51). So the four-point excess is NOT a per-4-tuple kernel (that would scale like (N/p)^2);
   it is a structural, per-column effect of order P^2, the same order as the Wick term would have for a pair term of order 0.4 P
   (the actual V there is 0.12-0.18, so 3V^2 = 0.05-0.1: the fourth moment is five times its Gaussian value; C4 = 1.3-1.7 vs 0.33 and 0.71 pooled).
3. The class 5 mod 8 is Gaussian in the near field (R4 = -0.035 +- 0.025): the non-Gaussianity at k ~ p sits in the class where
   chi_p(2) = +1, the same class that carries the near-field peak (9rr, 9uu, 9ww: even-character / conductor-k effects).
4. Consistent with 9oo (Gaussian closure fails at fourth order) and sharpens it: the failure is localised at k ~ p and in one class only;
   in the F_q[t] twin the connected four-point part is the n = n' self-dual term (9hh), which also needs equal sizes (9xx).
Not done: derivation of the value 0.5; the dependence on k mod 4 inside the 1 mod 8 class (would need the conductor-parity split of 9ww at fourth order).
