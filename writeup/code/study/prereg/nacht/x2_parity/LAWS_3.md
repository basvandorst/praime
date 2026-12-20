# X2 LAWS_3 (registered 2026-12-17 after LAW F, before the test below is run)

Purpose: the refinements of THEOREM.md and LAW F's conductor parity were tested only over F_2 (LAW D tested b1 over
F_4, F_8). This law repeats the structural claims over F_4, where critical points and critical values need not be
rational and the folding of Step 6 happens over F_4-irreducible factors (the W11 gap).

## LAW G, q = 4. Seed 2026121741.
30 L: monic, d uniform in {5, ..., 9}, l_0..l_{d-1} uniform in F_4, rejected if L' = 0 or a > 3.
Data per L: eps(P) for every monic irreducible P over F_4 of degree <= 4 coprime to R (training), and for 40 test F of
degree 5 coprime to R (30 random irreducible, 10 random monic). A fit "works" for a modulus N and a choice with/without
s(F) if the linear system over F_2 in the features (deg F mod 2, [2 bits of s(F)], 2 bits per coefficient of F'/F mod N)
has 0 inconsistencies on the training set and predicts all 40 test values correctly (0 unpredictable).
Critical data: A, its F_4-irreducible factors rho with multiplicity, e_rho from Hasse derivatives, the critical-value
factor pi_rho = the irreducible factor of Res_x(rho, L - t); M = prod pi^(2 v_pi - 1), M_wild over wild pi only.
G1. If d is odd or 4a + 2 > d: the fit with modulus M and without s(F) works.
G2. The fit with modulus M_wild and s(F) works (and without s(F) under the hypothesis of G1).
G3. For each pi | R the least j (0..2 v_pi - 1) such that modulus pi^j * prod_{other} pi'^(2 v_pi' - 1) with s(F) works
    is 0 or odd.
G4. That j is 0 for every pi all of whose critical points are tame, and >= 1 for every pi with exactly one wild
    critical point above a root, of e = 2.
PASS per clause iff 0 exceptions over the 30 L.
