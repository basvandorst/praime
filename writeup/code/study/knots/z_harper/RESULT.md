# z_harper: random-multiplicative model (Harper combinatorics of the shift cores) for the column at k ~ p

Band r = k/x_c in [0.9, 1.1], odd squarefree k by k mod 8; primes p = 1 mod 4 by class p1 (1 mod 8) / p5 (5 mod 8).
Cells: A = [300000, 400000) (train), B = [450000, 600000) (fresh). Code harper.py: `model` = combinatorics of the
squarefree cores c of the shifts n = p - k only (no Legendre symbols); `exact` = Legendre symbols, 16-group prime bootstrap.
Registered: PREDICTION.txt (sha in PREDICTION.sha, 21:37 UTC) after model_B and before any Legendre symbol of cell B.

## Model M (model)
S_k = sum_c f_k(c) n_c(k), n_c = signed count of cell primes with |p - k| = c m^2 (sign (-1/k) for p < k; for the odd-core variant
the factor (2/k) is fixed per k mod 8). With f a Rademacher random multiplicative function in the cores:
E[S^2] = sum_c n_c^2,  E[S^4] = sum_g A(g)^2 with A(g) = sum_{c1 c2 ~ g mod squares} n_c1 n_c2 (ordered 4-tuples with square product).
V_M and R4_M follow the analyze4 conventions (D4 = S^4 + 3P^2 - 10P - 6(P-2)S^2, R4 = E[D4]/P^2 - 3V^2).

## Cell A: model vs exact (V, R4)
| class | model V | exact V | model R4 | exact R4 |
|---|---|---|---|---|
| k=1 mod 8, p1 | 3.52 | 1.056 (0.095) | 141 | 0.776 (0.127) |
| k=5 mod 8, p1 | 0.74 | 0.095 (0.015) | 12.6 | 0.307 (0.070) |
| k=1 mod 8, p5 | 0.75 | -0.048 (0.017) | 13.5 | 0.008 (0.055) |
| k=5 mod 8, p5 | 0.11 | 0.005 (0.015) | 0.40 | -0.143 (0.051) |
| k=1 mod 4, p1 | 2.13 | 0.576 (0.055) | 82.6 | 1.234 (0.141) |
| k=1 mod 4, p5 | 0.43 | -0.021 (0.010) | 7.2 | -0.065 (0.033) |
| k=1 mod 4, all | 2.03 | 0.356 (0.032) | 114 | 0.500 (0.072) |
| k=3 mod 4, all | 0.00 | -0.104 (0.016) | 0.42 | 0.002 (0.035) |
The pure model overshoots V by 3-6x (10a's own series over all cores) and R4 by 40-230x: the cross terms between cores
(Hardy-Littlewood correlation of the counts n_c(k) with the symbols (k/cc')) cancel almost all of the multiplicative combinatorics,
at fourth order even more than at second. Model M is not the mechanism of the moments. [computed]

What the model does get: the 2-adic class structure. For p1 primes and k = 1 mod 8 the shifts are 8j and (2/k) = +1 adds the
even and odd 2-adic types; for k = 5 mod 8 ((2/k) = -1) they subtract; for p5 primes the roles of k = 1 and 5 mod 8 swap and the
shifts 4j (j odd) have no 2-adic freedom. Model ordering (k1mod8,p1) >> (k5mod8,p1) ~ (k1mod8,p5) >> (k5mod8,p5) and k = 3 mod 4 ~ 0;
exact ordering: (k1mod8,p1) >> (k5mod8,p1) > 0 ~ (k1mod8,p5) ~ (k5mod8,p5), k = 3 mod 4 ~ 0. The model's p1/p5 symmetry
(0.74 vs 0.75) is broken in the data (0.095 vs -0.048): the heavy class is k = 1 mod 8 with p = 1 mod 8 (shifts 8j, (p/k) = (k/j)).

## Registered test at cell B
Clause A (raw model within a factor 1.5): FAIL as expected (R4 1.17 vs 88; V 0.337 vs 1.93).
Clause B (calibrated transfer, ratio exact/model from A applied to the model's B values; pass = 2 s.e. or 15 %):
| class | pred V | exact V | pred R4 | exact R4 |
|---|---|---|---|---|
| k=1 mod 4, p1 | 0.557 | 0.543 (0.048) | 1.317 | 1.171 (0.125) |
| k=1 mod 4, all | 0.338 | 0.337 (0.033) | 0.513 | 0.416 (0.064) |
| k=1 mod 8, p1 | 1.034 | 0.990 (0.087) | 0.834 | 0.749 (0.145) |
| k=5 mod 8, p1 | 0.086 | 0.095 (0.016) | 0.327 | 0.390 (0.072) |
8/8 pass (worst pull 1.5 s.e.). The overshoot factors are universal between the cells (the model and the exact values both
transfer to ~5 %), so the cancellation is a fixed fraction, not a size effect.
Clause C (class direction): R4(k1mod4,p1) = 1.171 > R4(k1mod4,p5) = -0.113 (9 s.e.); R4(k1mod8,p1) 0.749 > R4(k5mod8,p1) 0.390;
V(k1mod8,p1) 0.990 > V(k5mod8,p1) 0.095 (10 s.e.): 3/3 pass.
Refutation (R4 > 0.3 at 3 s.e. in k=5 mod 8/p5 or k=3 mod 4): not triggered (-0.176, <= 0.065).
Tally: A 0/2, B 8/8, C 3/3.

## Reading
The fourth-order excess of 9yy is confined to (k = 1 mod 8, p = 1 mod 8) with a smaller echo at (k = 5 mod 8, p = 1 mod 8); for
p = 5 mod 8 R4 is zero or slightly negative in every k class. Within the pooled R4(p1) = 0.5 of 9yy, the k = 1 mod 8 half carries
R4 = 0.78 and the k = 5 mod 8 half 0.31 (A), 0.75 / 0.39 (B). The random-multiplicative (Harper) combinatorics predicts the right
class hierarchy and transfers between cells, but its absolute moments are wrong by a universal factor 3-6 (variance) and 40-230
(fourth cumulant): the Hardy-Littlewood count-symbol correlations are not a correction to the Harper picture, they are most of it.
Labels: model (M), computed (cell A table), registered (cell B: A fail, B 8/8, C 3/3).
