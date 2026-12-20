# CLAIM_1: the constant chi(b0) of Theorem 2 (X11, 2026-12-17)

Written before the registered test run. Setting as in x8_paper/PAPER.md: q = 2^r, L in F_q[x] monic of degree d,
L' = A^2 != 0, a = deg A, R = Res_x(A, L - t), chi = (-1)^Tr, eps(F) = lambda(F(L)) lambda(F)^d.
Measurement of chi(b0): F0 = monic(1 + t R^2) is coprime to R, F0 = 1 mod R^2, F0'/F0 = 0 mod R^2, s(F0) = 0,
deg F0 = 2a + 1 odd, so Theorem 2 gives chi(b0) = eps(F0) (also when b1 != 0, because s(F0) = 0).
Local meaning: b0 is the coefficient of (1/t)^0 in the expansion of B at infinity, and chi(b0) is the unramified part
of the sign character of Gal(Kbar/K), K = F_q((1/t)), acting on the d roots of L(X) = t.

## Claim A (odd d, proved in PROOF.md)
For odd d and every monic L of degree d: chi(b0) = (q/d) = (2/d)^r (Jacobi symbol).
So chi(b0) = +1 for r even; for r odd chi(b0) = +1 iff d = 1, 7 mod 8.

## Claim B (even d = 2m with l_{d-1} != 0, i.e. a = m - 1; conjectured from exploration, proof sketch only)
With u = l_{d-2} / l_{d-1}^2:
 m even: chi(b0) = (-1)^(r m/2)             (no dependence on the coefficients of L)
 m odd:  chi(b0) = (-1)^(r (m-1)/2) chi(u)
Equivalently chi(b0) = chi(C(m,2) + [m odd] u), C(m,2) read in F_2. Consistent with x -> x + c (u -> u + m v^2 + v).
Exploration (not part of the test): q = 2 seed 11 (40 L, d = 4..14), q = 4 seed 12 (40 L, d = 4..10), 0 exceptions.

## Claim C (control, Corollary GL of PAPER.md): a = 0 (L = G^2 + c x), d even: chi(b0) = lambda(L).

## Informational D: even d with l_{d-1} = 0 and a >= 1: no law offered; tally only.

## Registered test
Script test.py, code gfq.py (bit-plane F_q[x], lambda by squarefree + distinct-degree factorisation).
q in {2, 4, 8}; seed = 2026121700 + 10 r + c for class c in {1 = A, 2 = B, 3 = C, 4 = D}; 30 L per (q, class).
 A: d uniform in {3, 5, ..., 15}, all lower coefficients uniform in F_q.
 B: d uniform in {4, 6, ..., 14}, l_{d-1} uniform in F_q^*, other coefficients uniform.
 C: d uniform in {4, 6, ..., 14}, L = G^2 + c x, G monic of degree d/2 uniform, c uniform in F_q^*.
 D: d uniform in {4, 6, ..., 14}, l_{d-1} = 0, other coefficients uniform, L with a = 0 redrawn.
PASS: Claims A, B, C hold for all 30 L of every q (270 L). FAIL: any single exception in A, B or C.
