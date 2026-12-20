# W10b LAWS_3 (registered 2026-12-17 after T1-T7, before T8-T9; no new training data)

Motivation: the proof sketch (Swan conductor at infinity <= 1 from the Herbrand bound u_max <= (2d - 2 - 4 deg A)/d < 2,
pole order <= 2 mu at roots of R) predicts C4d for every even q and every degree, with only s(F) (no higher power sums).
C7 (q = 8). L in F_8[t], L' = A^2 nonconstant: Phi(F) is F_2-linear in (k mod 2, Omega(F) mod 2, 3 bits of s(F),
  3 bits of each coefficient of F'F^(-1) mod R^2/rad(R)).
  Test T8 (seed 20261224): 12 random L over F_8, d uniform 5..6, l_d nonzero, rejected unless L' nonconstant; fit on all
  irreducible P over F_8 of degree <= 3 coprime to R; test 15 random irreducible P of degree 4 plus 5 random monic F of
  degree 4..5 per L. PASS iff 0 mismatches and >= 90 percent predictable.
C8 (q = 2, large degree). C4d for d uniform 14..20.
  Test T9 (seed 20261225): 30 random L (leading 1, L' nonconstant), fit on irreducible P deg <= 8 coprime to R, test
  20 random irreducible P deg 9..11 + 10 random monic F deg 9..11 per L. PASS iff 0 mismatches and >= 90 percent
  predictable.
