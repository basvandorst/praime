# W10b LAWS_1 (registered 2026-12-17, before any test run; training data: train1.txt, train2.txt, train3.txt)

Notation. q = 2^r, lambda(f) = (-1)^(Omega(f)) over F_q[t] (irreducible factors with multiplicity, any nonzero f).
F monic of degree k, s(F) = coefficient of t^(k-1) in F (sum of roots; s = 0 if k = 0). chi = (-1)^Tr_{F_q/F_2}.
Derivation (Berlekamp + norm): for P irreducible of degree m with root alpha, Omega(P(L)) = number of factors of
L - alpha over F_{q^m}; Berlekamp: that number = d + Tr_{F_{q^m}/F_2}(beta(L - alpha)) mod 2 (NOTE: exponent d, not d*m).
If beta(L - alpha) = b0 + b1 alpha (b0, b1 in F_q), Tr_{F_{q^m}/F_2} = Tr_{F_q/F_2}(m b0 + b1 s(P)).

C1 (GL_q). q in {4, 8}, L in F_q[t], deg L = d >= 2, L' = c nonzero constant (so d even). For every monic F:
    lambda(F(L)) = lambda(L)^(k+1) * lambda(L + s(F)).
  Equivalently lambda(F(L)) = chi(k b0 + b1 s(F)) with chi(b0) = lambda(L), chi(b1 a) = lambda(L) lambda(L+a).
  Test T1 (seed 20261217): q = 4: 40 random L (10 each d = 6, 8, 10, 12; l_d, l_1 uniform nonzero, l_i = 0 for odd
  i >= 3, other coefficients uniform); per L 30 random monic F, k uniform in 1..floor(60/d), coefficients uniform.
  q = 8 (seed 20261218): 20 random L (10 each d = 6, 8), 20 random monic F each, k uniform in 1..floor(40/d).
  PASS iff 0 mismatches.
C2 (character). Same L as T1: a -> lambda(L) lambda(L + a) is a homomorphism (F_q, +) -> {+-1}. PASS iff all L.
C3 (AL_q). q in {4, 8}, L = b + sum_{i=0..e} a_i t^(2^i) (F_2-linearized plus constant), a_0 a_e != 0, e >= 3:
    lambda(F(L)) = +1 for every monic F (any degree, F reducible or not).
  In particular every F_q-linearized L = b + sum a_i t^(q^i), a_0 != 0, of degree >= 16 (q = 4) or >= 64 (q = 8).
  Test T3 (seed 20261219): q = 4, e = 3: 15 L, 20 F each with k uniform 1..6; q = 4, e = 4: 15 L, 10 F each,
  k uniform 1..3 (the F_4-linearized ones of degree 16 are included by forcing a_1 = a_3 = 0 in 5 of the 15);
  q = 8, e = 3: 10 L, 10 F each, k uniform 1..5. PASS iff all +1.
  Threshold: for e = 2 (degree 4) C3 is false in general (train2: 64/600 and 80/864 cases give -1); e = 2 is governed
  by C1 alone.
C4 (nonconstant L' over F_2). q = 2, L' = A^2 with deg A >= 1 (deg L = d any, odd allowed).
  R(t) = Res_x(A(x), L(x) - t) in F_2[t] (characteristic polynomial of multiplication by L on F_2[x]/(A)).
  For F coprime to R, Phi(F) = (1 - lambda(F(L)))/2 is an F_2-linear function of
    v(F) = (k mod 2, Omega(F) mod 2, s(F), coefficient vector of F' * F^(-1) mod R^2).
  So lambda(F(L)) depends only on k mod 2, lambda(F), s(F) and F mod R^2 (through the logarithmic derivative).
  C4b: the same with F' F^(-1) mod R (instead of R^2).
  Test T4 (seed 20261220): 40 fresh random L, d uniform in 8..12, leading 1, other coefficients uniform, rejected
  unless L' is nonconstant. Per L: fit w by Gaussian elimination on all irreducible P with deg P <= 7, gcd(P, R) = 1.
  Test on 40 random irreducible P with deg 8..11 and 20 random monic F with deg 8..11 (both gcd with R = 1).
  PASS iff 0 mismatches among cases whose v lies in the span of the training vectors, and >= 90 percent of cases are
  predictable. Same protocol for C4b.
Proof status target: C1 and C3 claimed provable (C1 modulo the lemma "beta(L - alpha) is affine in alpha", C3 via
affine Frobenius on ker L); C4 structural part provable (beta rational in alpha with poles at roots of R) but the
degree-1 bound on its polynomial part (only s(F), no higher power sums) is empirical (train3: J = 1 for all 224 L).
