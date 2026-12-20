# X2 LAWS_2 (registered 2026-12-17 after LAWS_1 tests A-E, before the test below is run)

Context: LAW A passed, and its output showed S(k) often vanishing well before the registered bound 2a + 1, i.e. the
conductor of eps is usually smaller than R^2 inf^2. This law predicts the exact onset from the local structure of eps.

Theory (THEOREM.md Steps 6-7). In the reduced form B~ the pole order n_pi at each pi | R is 0 or odd. ell's pi-part then
depends on F'/F mod pi^(n_pi) and on nothing coarser, so the minimal pi-exponent j_pi of a working modulus equals n_pi:
it is 0 or odd. The conductor of eps is f = prod pi^(n_pi + 1) (times inf^2 iff b1 != 0). E(u) = sum_{F coprime to R}
eps(F) u^deg F = L_prim(u) * prod_{pi | R, j_pi = 0} (1 - eps*(pi) u^deg pi), where L_prim has degree exactly
deg f - 1 if b1 = 0 and deg f if b1 != 0 (functional equation: the complete L-function has degree deg(conductor) - 2,
the monic sum adds the Euler factor at infinity when eps is unramified there). Hence S(k) = coefficient of u^k in E(u)
vanishes exactly from
    k* = sum_{pi: j_pi > 0} (j_pi + 1) deg pi + [b1 != 0] + sum_{pi | R: j_pi = 0} deg pi
on, and S(k* - 1) != 0.

## LAW F, q = 2. Seed 2026121731.
60 L: d uniform in {6, ..., 10}, l_0..l_{d-1} uniform, rejected if L' = 0 or a > 4.
Measurement of j_pi: for each irreducible pi | R, the least j in 0..2 mu_pi - 1 such that the law with modulus
pi^j * prod_{other pi'} pi'^(2 mu_pi' - 1) and s(F) fits all irreducible P of degree <= 10 coprime to R with 0
inconsistencies and predicts 60 test F (40 random irreducible of degree 11..13, 20 random monic of degree 11..13,
coprime to R) with 0 unpredictable and 0 mismatches. "b1 != 0" means: with modulus prod pi^(j_pi), the fit without
s(F) fails (inconsistency, unpredictable or mismatch). S(k) for k = 1..12 as in LAW A.
F1. Every measured j_pi is 0 or odd. PASS iff no even j_pi >= 2 among all (L, pi).
F2. If all j_pi = 0 and b1 = 0, L is TB (S(k) = c^k N(k), k = 1..12). Otherwise S(k) = 0 for every k with
    k* <= k <= 12, and S(k* - 1) != 0 whenever 1 <= k* - 1 <= 12. PASS iff all 60 L.
F3. j_pi = 0 for every pi all of whose critical points are tame; j_pi >= 1 for every pi with exactly one wild critical
    point above a root, of e = 2. PASS iff no exception.
