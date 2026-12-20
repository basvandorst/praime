# X2 LAWS_4 (registered 2026-12-17 after LAWS_1-3 tests, before the tests below are run)

Corollary I beyond prime odd degree, and its odd-q analogue. c := d * N_irr / N_pred as in LAW B, where N_pred counts
irreducible P of degree m coprime to R (resp. D) whose law-predicted lambda(P(L)) is -1 and N_irr counts P with P(L)
irreducible. Prediction c = 2 (monodromy S_d or A_d, also wreath products S_a wr S_b for decomposable L: their d-cycle
share is 1/d, half of the predicted -1 share when the sign character is nontrivial on the coset).

## LAW H1, q = 2, even and composite d. Seed 2026121751.
30 random L for each d in {6, 8, 9, 10}: monic, l_0 = 0, l_1..l_{d-1} uniform, rejected if L' = 0. No exclusions.
Prediction lambda(P(L)) = (-1)^d eps(P) with eps fitted (modulus R^2/rad R, with s(F)) on irreducible P of degree <= 10.
m in {12, 13}. Cells with N_pred >= 100 only (additive L of degree 8 give N_pred = 0 and drop out).
H1a. 0 exceptions: no irreducible P(L) with predicted lambda = +1; predicted = actual lambda for all tested P.
H1b. Pooled c per (d, m) within 3 SE + 0.05 of 2 (SE binomial with p = 2/d, as in LAW B2).
H1c. At least 80 percent of cells satisfy |c_L - 2| <= 3.5 SE_L + 0.10 (looser than B3: composite degrees allow
     smaller monodromy groups that I cannot exclude in advance).

## LAW H2, q = 3 (Theorem 3). Seed 2026121752.
20 random L for each d in {4, 5}: monic, coefficients uniform in F_3, rejected if L' = 0, if L = (x + c)^d + e, or if
the discriminant D(t) is constant. Prediction lambda(P(L)) = (-1)^d epsilon^m (P / D) (Theorem 3), m in {7, 8}
(312 and 810 irreducible P), P coprime to D.
H2a. Predicted = actual lambda for all P (0 exceptions); no irreducible P(L) with predicted lambda = +1.
H2b. Pooled c per (d, m) within 3 SE + 0.05 of 2.
H2c. At least 80 percent of cells (N_pred >= 100) satisfy |c_L - 2| <= 3.5 SE_L + 0.10.
