# CHECK_1: markers 9 and 7 (X9, 2026-12-17)

Written before any computation. Field q = 2 (q = 4 only if time allows; not part of the pass rules).

## Marker 9: Euler factor at infinity in the sharp form of Corollary S

Notation: eps(F) = lambda(F(L)) lambda(F)^d for monic F coprime to R, S(k) = sum_{deg F = k, gcd(F,R)=1} eps(F),
E(u) = sum_k S(k) u^k.

Derivation. By Theorem 2, eps(F) = chi(b0)^k psi(F) with psi(F) = chi(b1 s(F) + ell(F'/F mod M)).
So E(u) = E_psi(chi(b0) u) with E_psi(u) = sum_{F monic coprime to R} psi(F) u^deg F.
When b1 = 0, psi depends only on F mod R^2 and is trivial on F_q^* (F'/F is unchanged by scalars): an even
Dirichlet character. For an even nontrivial character the sum over monic F has the trivial zero at u = 1, i.e.
E_psi(u) = (1 - u) * (complete L-function of the primitive character) * prod_{pi | R, j_pi = 0} (1 - psi(pi) u^deg pi).
Substituting u -> chi(b0) u: the Euler factor at infinity in E(u) is (1 - chi(b0) u), not (1 - u).
chi(b0) is an invariant of eps: F0 = 1 + t R^2 (a >= 1) is coprime to R, F0 = 1 mod R^2, F0'/F0 = R^2/F0 = 0 mod M,
s(F0) = 0 (R^2 has only even powers), deg F0 = 2a + 1 odd, hence eps(F0) = chi(b0). Same for F1 = 1 + t^3 R^2.
When b1 != 0 the conductor at infinity is infinity^2 and there is no Euler factor at infinity.

Predictions (q = 2, random L, d in 5..10, a >= 1, not TB, b1 = 0 i.e. 4a + 2 > d):
 P9a. chi(b0) := eps(1 + t R^2) equals eps(1 + t^3 R^2) for every L tested.
 P9b. S(k) = 0 for 2a <= k <= 12, so E is a polynomial of degree <= 2a - 1 (all L tested have 2a - 1 <= 12).
 P9c. E(chi(b0)) = 0, i.e. (1 - chi(b0) u) divides E(u), for every tested L (20 with chi(b0) = -1, 20 with +1).
 P9d. For chi(b0) = -1, E(1) != 0 for at least one L (so "(1 - u)" as written by X2 is wrong in general).
 P9e. Odd d: sum_{deg F = k, gcd(F,R)=1} lambda(F(L)) equals the u^k coefficient of Z_R(u^2)/E(u) for k <= 12.
PASS for marker 9: P9a, P9b, P9c hold for all 40 L and P9d holds. FAIL if any L violates P9a/P9b/P9c, or if
E(1) = 0 for all 20 chi(b0) = -1 L (then the factor question is undecided by this test).
Informational (no pass rule): L with b1 != 0 (d >= 4a + 2), values E(+1), E(-1).

## Marker 7: coprimality

For 40 random L over F_2 (d in 4..9, a >= 1, seed recorded), enumerate all monic F of degree 2a+1 .. 2a+3,
key = (deg F, s(F), F mod R^2) (the finest key: any function of F'/F mod R^2/rad R is a function of F mod R^2).
 P7a (control). Restricted to F coprime to R: 0 keys with two different signs, for all 40 L.
 P7b. Including F not coprime to R: keys with two different signs exist for most L (X3: 34/40).
PASS for marker 7: P7a holds for 40/40 and P7b count >= 1 (reported; consistent with X3 if roughly 25..40).
