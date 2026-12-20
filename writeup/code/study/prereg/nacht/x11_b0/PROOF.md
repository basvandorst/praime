# PROOF of Claim A (X11, 2026-12-17)

Claim A. q = 2^r, L in F_q[x] monic of odd degree d. Then chi(b0) = (q/d) = (2/d)^r (Jacobi symbol).

Notation. K = F_q((s)), s = 1/t, the completion of F_q(t) at infinity; G_K its absolute Galois group;
rho the permutation action of Gal(F_q(t)^sep / F_q(t)) on the d roots of L(X) = t; sgn its sign.

Step 1 (the Artin-Schreier class of B is sgn). For P irreducible of degree m coprime to R, root alpha, Q = q^m,
Lemma 4.1 (Berlekamp, char 2) gives chi_Q(B(alpha)) = (-1)^(d - #factors of L(x) - alpha over F_Q), and
d - #factors is the parity of Frob_P acting on the roots of L(x) = alpha (a k-cycle has sign (-1)^(k-1)).
So the quadratic characters "AS class of B" and sgn(rho) of Gal(F_q(t)^sep/F_q(t)) agree on Frob_P for all but
finitely many P; by Chebotarev they are equal. Since B - B~ is in the image of y^2 + y, the same holds for B~.

Step 2 (localise at infinity). For odd d, Theorem 2 / Step 5 give b1 = 0, so B~ = b0 + sum_pi h_pi with every h_pi
vanishing at infinity, i.e. B~ = b0 + c with c in s F_q[[s]]. Every c in s F_q[[s]] equals y^2 + y with
y = c + c^2 + c^4 + ... (convergent), so in K/(y^2 + y) the class of B~ is that of the constant b0: the unramified
character of G_K whose value on a Frobenius lift is chi(b0). By Step 1, sgn(rho(phi)) = chi(b0) for every phi in G_K
inducing x -> x^q on the residue field (sgn is trivial on inertia, so the choice of phi does not matter).

Step 3 (the roots near infinity). Put w = 1/X. L(X) = t becomes s = w^d U(w) with U = 1/L*(w) in F_q[[w]],
L*(w) = w^d L(1/w), U(0) = 1 (L monic). As d is odd, U has a d-th root V in 1 + w F_q[[w]]; so s = pi^d with
pi = w V(w), and w = W(pi) for the compositional inverse W in pi F_q[[pi]]. The map pi -> 1/W(pi) sends the d roots
of pi^d = s (in a separable closure of K; d is odd, so pi^d - s is separable) injectively to roots of L(X) = t, hence
bijectively; it commutes with G_K because W has coefficients in F_q. So rho restricted to G_K is the action on
{zeta^i sigma : i in Z/d}, sigma^d = s, zeta a primitive d-th root of unity.

Step 4 (the permutation). g in G_K acts by g(sigma) = zeta^c(g) sigma and g(zeta) = zeta^n(g) with n(g) in (Z/d)^*,
so on indices i -> n(g) i + c(g). A translation i -> i + c is a product of gcd(c, d) cycles of odd length d/gcd(c, d),
hence even. For a Frobenius lift phi, zeta lies in the residue field, so n(phi) = q. Therefore
sgn(rho(phi)) = sign of (i -> q i on Z/d) = (q/d), by the Zolotarev-Frobenius lemma (for odd d and gcd(a, d) = 1 the
permutation x -> a x of Z/d has sign equal to the Jacobi symbol (a/d)). With Step 2: chi(b0) = (q/d) = (2/d)^r.
For inertia n = 1, so the inertia image is even, which reproves b1 = 0 for odd d (Refinement (a)). QED.

Remarks.
* Leading coefficient: for L with leading coefficient lambda, s = lambda w^d U(w) and pi^d = s / lambda; Frobenius
  then acts by i -> q i + c' with an extra translation, still even: chi(b0) = (q/d) for every L of odd degree.
* Measurement used in the tests: eps(1 + t R^2) = chi(b0 + b1 s(F0)) with s(F0) = 0 only when a >= 1. For a = 0
  (R constant) s(F0) = 1/R^2 != 0, so eps(1 + t R^2) = lambda(L + 1/R^2) measures chi(b0 + b1/R^2). This is what broke
  registered control C (see results); it does not affect A, B, D (a >= 1 there) or X9's runs (a >= 1).

# Claim B (even d = 2m, l_{d-1} != 0): what is proved and what is not
* Proved reductions. chi(b0) is unchanged under x -> x + c (F(L(x + c)) and F(L(x)) have the same factorisation
  pattern, and R, b1 = 0 are unchanged) and under x -> lambda x, t -> t / lambda^d (b0 is the s^0 coefficient at
  infinity and b1 = 0 for m >= 2). Under these, u = l_{d-2}/l_{d-1}^2 moves to u + m v^2 + v. So any law depending only on
  (l_{d-1}, l_{d-2}) must be constant for m even and a function of Tr(u) for m odd, which is the shape of Claim B.
* Not proved. That chi(b0) depends only on the top two coefficients (a Krasner-type locality at infinity: for a = m - 1
  the roots of L(X) = t pair up as {x, x'} with x' - x = l_{d-1}(1 + o(1)), and sgn on the wreath product C2 wr S_m is
  the transfer of the flip character, i.e. the trace Tr_{M/K} of the AS class of K(x)/M, M the field of one pair),
  and the values (-1)^(r m/2), (-1)^(r (m-1)/2) chi(u). These are supported by the registered test (90/90).
* Even d with l_{d-1} = 0: chi(b0) is not a function of (q, d, top coefficients) in general. For a = 0 (Corollary GL)
  chi(b0) = lambda(L), a function of all coefficients of L = G^2 + c x.
