# gapH64: is (V') pure-norm true at finite size? (loops 534-538)

Registered 16:41:10 UTC (sha 707e1584...), runs 16:41-16:42. Exact c_hat_v(1,0) on h62's 48x48 grid, directions lambda in [0.3, 6], band slope < Y^0.18.

## Pair decomposition of the pure-norm k = (1,0) bilinear form (pairs.py)
| Y0 | H | D | diag sum|c|^2 | same-n part | same/diag | n != n' pairs | Babs | B mean over 20 R | B at R | var_w (flat window) | var_w/(diag+same) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e9 | 20 | 2050 | 40.99 | 56.33 (2950 pairs) | 1.37 | 2228 | 21.4 | +0.09 | +0.66 | 98.2 | 1.009 |
| 1e9 | 60 | 2050 | 40.99 | 56.33 | 1.37 | 0 | 0 | 0 | 0 | 97.2 | 0.999 |
| 4e9 | 20 | 3450 | 69.30 | 107.10 (5574) | 1.55 | 5514 | 62.1 | -0.18 | -2.41 | 176.9 | 1.003 |
| 4e9 | 60 | 3450 | 69.30 | 107.10 | 1.55 | 0 | 0 | 0 | 0 | 176.8 | 1.002 |

Pure-norm frequencies 2 sqrt(n) are spaced 1/sqrt(n) ~ 1/T apart: for H > T no n != n' pair lies within 1/H; only same-n (exact) resonances remain.

## Window variance of the exact hull count (varreal.py; Y uniform in [Y0, Y0 + 2 sqrt(Y0) H])
| Y0 | T | H | V mean | Var | se | Var/T^2 | (T/H) D |
|---|---|---|---|---|---|---|---|
| 1e9 | 31.6 | 20 | 1293 | 338 | 28 | 0.338 | 3241 |
| 1e9 | 31.6 | 60 | 1294 | 369 | 30 | 0.369 | 1080 |
| 1e9 | 31.6 | 200 | 1299 | 340 | 28 | 0.340 | 324 |
| 4e9 | 39.8 | 20 | 2190 | 618 | 51 | 0.389 | 6873 |
| 4e9 | 39.8 | 60 | 2190 | 607 | 50 | 0.382 | 2291 |
| 4e9 | 39.8 | 200 | 2192 | 620 | 51 | 0.391 | 687 |
| 1.6e10 | 50.2 | 20 | 3694 | 896 | 90 | 0.356 | (D not computed) |
| 1.6e10 | 50.2 | 200 | 3698 | 1006 | 101 | 0.399 | |

Exponents: Var ~ T^(2.2 +- 0.3) (2.45 and 1.88 on the two steps), H-exponent 0.00 +- 0.05 (ratios 200/20: 1.005, 1.004, 1.12).

## Clauses
C1 pass (all Var/T^2 in [0.34, 0.40]; ratios in [1.00, 1.12]). C2 FAIL: same-n part is 137 % and 155 % of the diagonal, not <= 30 %. C3 pass (|B mean| <= 0.3 % of diag; even at fixed R <= 3.5 %). C4 confirmed: section 97's +57 at (1e9, H = 20) = same-n 56.3 + n != n' 0.66.
