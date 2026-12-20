# W10b LAWS_2 (registered 2026-12-17 after T1-T4 results, before T5-T7; new training: posthoc_c4b.txt, train5.txt, train6.txt)

Context: T4 gave C4 (modulus R^2) PASS and C4b (modulus R) FAIL (7/40 L inconsistent already in training). Exploratory
post-hoc (posthoc_c4b.txt): modulus R works for 69/69 L with R squarefree; failures only when R has a repeated root.
Theory: beta(L - alpha) has poles only at roots gamma of R, of order <= 2 mu(gamma); Tr(z^2) = Tr(z) folds even orders,
so the odd orders <= 2 mu - 1 remain, i.e. F'/F mod (t - gamma)^(2 mu - 1): modulus R^2 / rad(R).

C4c (q = 2). If R is squarefree, Phi is F_2-linear in (k mod 2, Omega(F) mod 2, s(F), F'F^(-1) mod R).
C4d (q = 2). Always (any R), Phi is F_2-linear in (k mod 2, Omega(F) mod 2, s(F), F'F^(-1) mod R^2/rad(R)).
  Test T6 (seed 20261222): 60 fresh random L over F_2 (leading 1, d uniform 9..13, rejected unless L' nonconstant);
  fit on irreducible P deg <= 7 coprime to R; test 40 random irreducible P deg 9..12 + 20 random monic F deg 9..12
  (coprime to R). C4c evaluated on the L with R squarefree only. PASS iff 0 mismatches and >= 90 percent predictable.
C5 (q = 4, C4 over F_4). L in F_4[t], L' = A^2 nonconstant (A = sqrt(L')), R = Res_x(A, L - t) in F_4[t].
  For F coprime to R: Phi(F) is F_2-linear in (k mod 2, Omega(F) mod 2, the 2 bits of s(F), the 2 bits of each
  coefficient of F'F^(-1) mod R^2). C5c: modulus R suffices when R is squarefree.
  Test T5 (seed 20261221): 20 random L over F_4, d uniform 6..8, l_d nonzero, others uniform, rejected unless L'
  nonconstant; fit on all irreducible P over F_4 of degree <= 4 coprime to R; test 20 random irreducible P of degree
  5..6 plus 10 random monic F of degree 5..6 (coprime to R) per L. PASS iff 0 mismatches and >= 90 percent predictable.
C6 (C1 at larger degree, q = 4; seed 20261223). 10 random L with d in {14, 16} (C1 shape), 8 random monic F each,
  k uniform 1..6 (deg F(L) up to 96); plus 10 random F_2-linearized L of degree 4 over F_4 (L' = a_0 nonzero), 20 random
  F each, k uniform 1..8. Prediction lambda(L)^(k+1) lambda(L + s(F)). PASS iff 0 mismatches.
