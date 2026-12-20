# W3b: registered laws, round 3 (Liouville of composed polynomials F(L(t)) over F2)

Registered 2026-12-17 01:27 UTC. Training: sieve data n <= 22 and Berlekamp runs with seeds 11 and 12 (dt_train.py,
dt_rule.py, a dry run of l3_test.py with seed 12). Test: `python3 l3_test.py 2026` (seed 2026 never run), degrees of
F(L) up to about 200, far outside the sieve range.
Hashes: l3_test.py 92fdeb3cc478f8ab14001a03c157364b19fa95ec029e00021bf016f2c193d8ce, berl.py
2789273d04c558159cd4df8457fd5aaaf972041ee22a206248b1e6dc0817fcbd, lib.py c9b2b28a... (as before).
berl.py (factor parity by Berlekamp rank, squarefree test by gcd(f, f')) and the general Liouville routine in
l3_test.py were validated against the sieve on all 32766 monic f of degree <= 14: 0 mismatches.
Second stage for any violation: re-factor that polynomial with a separate distinct-degree factorisation before it counts.

Background. F -> F(L) is a ring map, so F -> lambda(F(L)) is completely multiplicative. If L is separable with
L' = 1 (L = A(t)^2 + t), the cover t -> L(t) is unramified at every finite place, lambda(P(L)) = (-1)^(#Frobenius
orbits on the fibre) = sign of Frobenius (deg L even), and the sign character is then an Artin-Schreier character
ramified only at infinity, i.e. a function of the top coefficients of F and of deg F.

AL (a priori, monodromy). L additive separable of degree 2^j (L = t^(2^j) + ... + t, F2 coefficients). Geometric
   monodromy = translations by V = ker L, even for j >= 2; Frobenius acts on V by a linear map A, and
   lambda(F(L)) = sgn_V(A)^(deg F) = lambda(L)^(deg F). For j >= 3, GL(j, 2) is simple, so sgn = +1:
   lambda(F(L)) = +1 for every monic F, for all 12 additive L of degree 8 and 16. (Consistent with direct computation:
   L/t has an odd number of irreducible factors for all 12.)  Test 'AL' in l3_test.py.
AL4 (mined on k <= 5, then derived as above). lambda(F(t^4+t)) = (-1)^(deg F); lambda(F(t^4+t^2+t)) = +1.
GL (mined on seeds 11, 12 and sieve data; mechanism above, the one-coefficient form is empirical). For every L with
   L' = 1 and every monic F of degree k with next coefficient F_(k-1):
      lambda(F(L)) = lambda(L)^(k + F_(k-1)) * lambda(L+1)^(F_(k-1)).
   (L = t^2+t gives AS1 of LAWS_2.) Test 'GL': 40 fresh random L = A^2 + t, deg A in 3..8, 60 random F each.
SQ (theorem, sanity). For L' = 1: F(L) squarefree iff F squarefree. Test 'SQ'.
AS2L. AS2 of LAWS_2 at degrees 30..140 (300 random F). Test 'AS2L'.

Consequence for Chowla (stated, not separately tested): on the subfamily {F(L)} of monic polynomials of degree
k deg L, lambda(F(L)) lambda(F(L) + H(L)) = (lambda(L) lambda(L+1))^(H_(k-1)) for deg H < k: correlation +-1, the
characteristic-2 failure of Chowla on every such family; for additive L of degree >= 8 the sign is +1 always.

Candidates this round: 5 (affine-fit mining over 14 L of degree 2..4, the A_n monodromy argument, the L' = 1 top
coefficient rule, a test of 1..4 top coefficients, degree-3 L (no simple rule: finite ramification, not pursued)).
Registered: AL, AL4, GL, SQ, AS2L (5).
