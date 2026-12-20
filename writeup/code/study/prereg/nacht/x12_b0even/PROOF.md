# PROOF of Claim B (X12, 2026-12-17)

**Theorem (Claim B of x11_b0/CLAIM_1.md).** q = 2^r, L in F_q[x] monic of degree d = 2m, m >= 2, with l_{d-1} != 0
(so L' = A^2 with a = deg A = m - 1). Put u = l_{d-2}/l_{d-1}^2. Then
 m even: chi(b0) = (-1)^(r m/2);  m odd: chi(b0) = (-1)^(r (m-1)/2) chi(u).

Status: **proved, both parities**, with no gap that I know of. Two steps were checked numerically (Section 6).

Notation. K = F_q((s)), s = 1/t; w = 1/X; chi(z) = (-1)^{Tr_{F_q/F_2} z}; l1 = l_{d-1}, l2 = l_{d-2};
m = 2^v m' with m' odd, N = 2^{v+1}, so d = m' N.

## Step 0. chi(b0) is the sign of a Frobenius lift
Here 4a + 2 = 4m - 2 > 2m, so b1 = 0 (Refinement (a), PAPER Step 5). X11 PROOF Steps 1-2 then apply word for word:
sgn (the sign of G_K on the d roots of L(X) = t) is unramified and sgn(phi) = chi(b0) for every Frobenius lift phi.
Take phi = Art_K(s) (s is a uniformiser of K).

## Step 1. Blocks
L(1/w) = t gives s = w^d U(w), U = 1/L*(w) = 1 + l1 w + (l1^2 + l2) w^2 + O(w^3) in F_q[[w]].
Let V = U^{1/m'} in 1 + w F_q[[w]] (m' odd). In char 2, (1 + e)^{1/m'} = 1 + e + C(1/m', 2) e^2 + O(e^3) and
C(1/m', 2) = (1 - m')/(2 m'^2) has the parity of k := (m' - 1)/2. So V = 1 + c1 w + c2 w^2 + O(w^3) with
 c1 = l1 != 0,  c2 = l1^2 + l2 + k l1^2,  hence c2/c1^2 = 1 + k + u.
Put h(w) = w^N V(w). Then s = h(w)^{m'}. For every root X, h(1/X) is one of the m' roots sigma_i of sigma^{m'} = s
(sigma^{m'} - s is Eisenstein, so G_K permutes the sigma_i transitively). For fixed i, h(w) = sigma_i has exactly N
roots of positive valuation (Newton polygon); m' N = d, so the roots split into m' blocks of N, and X -> h(1/X) is
G_K-equivariant (V has coefficients in F_q). Let sigma = sigma_0, K_0 = K(sigma) = F_q((sigma)), H = G_{K_0}, the
stabiliser of block 0, and sgn_0 the sign character of H on block 0.

## Step 2. Transfer
The permutation representation of G_K on the d roots is Ind_H^G(perm rep of H on block 0). By Gallagher's formula,
det Ind_H^G rho = sgn_{G/H}^{dim rho} (det rho o Ver). Here dim rho = N is even, so sgn = sgn_0 o Ver. Transfer
corresponds to the inclusion K^* in K_0^* under the Artin map, so with Step 0
 chi(b0) = sgn(Art_K(s)) = sgn_0(Art_{K_0}(s)) = sgn_0(Art_{K_0}(sigma))^{m'} = sgn_0(Art_{K_0}(sigma)).
(The odd part m' drops out: unlike odd d, the sign of the action on blocks enters with the even exponent N.)

## Step 3. Normal form of h
Lemma N. Let h = w^N(1 + c1 w + c2 w^2 + ...) in F_q[[w]], N = 2^e, c1 != 0.
(i) If N >= 4 there is phi(w) = w + O(w^2) in F_q[[w]] with h(phi(w)) = w^N + c1 w^{N+1}.
(ii) If N = 2 there is phi with h(phi(w)) = w^2 + c1 w^3 + c2 w^4.
Proof. Suppose h_k := h o phi_k = w^N + c1 w^{N+1} (+ c2 w^4 if N = 2) + gamma w^{N+k+1} + O(w^{N+k+2}), with k >= 1
(k >= 2 if N = 2). Substitute w -> w + alpha w^{k+1}: h_k(w + z) = sum_j (D_j h_k)(w) z^j (Hasse derivatives).
j = 1: h_k' = c1 w^N + O(w^{N+1}) (d/dw of w^N and of w^{N+2} vanish), giving c1 alpha w^{N+k+1} + higher.
2 <= j < N: D_j(w^N) = C(N, j) w^{N-j} = 0 (N a power of 2), the other terms give order >= N + 1 + jk >= N + k + 2.
j = N: D_N h_k = 1 + O(w), order N(k + 1) >= N + k + 2 because (N - 1)k >= 2. j > N: order >= N + 1 + jk.
So alpha = gamma/c1 kills the w^{N+k+1} term without touching lower ones; the composed substitutions converge.
(For N = 2, k = 1 the j = N term gives alpha^2 + c1 alpha at w^4: c2 can only be moved by an AS step, which is why
u survives for m odd.) phi has F_q coefficients and is a bijection on elements of positive valuation, so roots of
h(w) = sigma correspond G_{K_0}-equivariantly to roots of the normal form. QED.

## Step 4. m even (N >= 4)
By Lemma N block 0 is the set of positive-valuation roots of P(w) = c1 w^{N+1} + w^N - sigma. P has one more root,
w = 1/c1 + O(sigma), simple mod sigma, hence in K_0 and fixed by H. So sgn_0 = sign of H on all N + 1 roots of P,
equivalently (X = 1/w, t0 = 1/sigma) on the N + 1 roots of f(X) = X^{Q+1} + t0 X + c1 t0, Q = N.
f is separable (a double root needs X^Q = t0, then f(X) = c1 t0 != 0).
Lemma P. Let f = X^{Q+1} + aX + b, Q = 2^e >= 4, separable, b != 0, over a field E, and g in Gal(E^sep/E) acting on
the algebraic closure of F_2 as x -> x^q. Then sgn(g on roots of f) = sign of x -> x^q on F_Q.
Proof. Fix a root x0. f(x0 + Z) = Z^{Q+1} + x0 Z^Q + (x0^Q + a) Z, so Y = 1/Z runs over the roots of
(x0^Q + a) Y^Q + x0 Y + 1 (x0^Q + a != 0 by separability, x0 != 0 as b != 0). This is affine-additive with kernel
c F_Q, c^{Q-1} = x0/(x0^Q + a). So the roots are M(mu), mu in P^1(F_Q), with M(mu) = x0 + 1/(Y1 + c mu), M(inf) = x0,
a Moebius map. Cross-ratios of four roots therefore lie in F_Q, and tau := M^{-1} g M satisfies
CR(tau mu_i) = g(CR(mu_i)) = CR(mu_i)^q, so tau o Frob_q^{-1} preserves cross-ratios on P^1(F_Q), hence lies in
PGL_2(F_Q) = PSL_2(F_Q), which is simple nonabelian for Q >= 4 and so acts by even permutations. Thus
sgn(g) = sign of Frob_q on P^1(F_Q) = sign of x -> x^q on F_Q (inf is fixed). QED.
Sign of x -> x^2 on F_{2^e}: it is F_2-linear; GL_e(F_2) is generated by transvections, and a transvection fixes a
hyperplane and swaps the other 2^{e-1} points in 2^{e-2} pairs: even for e >= 3. For e = 2 it swaps the two primitive
cube roots of unity: odd. So sign(x -> x^q on F_Q) = (-1)^r if Q = 4, and +1 if Q >= 8.
Apply Lemma P with E = K_0, g = Art_{K_0}(sigma) (it acts as x -> x^q on residues). Q = N = 4 iff v = 1 iff m/2 is
odd. Hence chi(b0) = (-1)^(r m/2) for m even. Note c1 and all lower coefficients drop out.

## Step 5. m odd (N = 2, m' = m, k = (m-1)/2)
Block 0 is a pair {w, w'}, roots of h(w) = sigma, h = w^2 V(w). sgn_0 = psi, the character of the quadratic extension
K_0(w)/K_0. Berlekamp: delta = w/(w + w') satisfies delta^2 + delta = beta := n/p^2, p = w + w', n = w w' (both in
sigma F_q[[sigma]], v(p) = v(n) = 1). By Schmid's formula psi(Art(sigma)) = chi(Res(beta dsigma/sigma)) = chi(beta_0),
beta_0 the constant term of beta in sigma.
Expansion. Subtracting the equations for w and w' and dividing by p (power sums s_j = w^j + w'^j):
 p + c1(p^2 + n) + c2 p^3 + c3(p^4 + n p^2 + n^2) + O(sigma^3) = 0, so p = c1 n + (c1^3 + c3) n^2 + O(n^3).
Lemma E. V(w)V(w') = 1 + (c2^2 + c1^4) n^2 + O(n^3).
Proof. V(w)V(w') = sum_i c_i^2 n^i + sum_{i<j} c_i c_j n^i s_{j-i}; to order 2 this is
1 + c1^2 n + c2^2 n^2 + c1 p + c2 p^2 + c3 n p + c1 c2 n p; insert p: the n terms cancel, c3 cancels, and
c1^2 c2 n^2 cancels, leaving 1 + (c2^2 + c1^4) n^2. QED (checked numerically, Section 6).
Since sigma^2 = n^2 V(w)V(w'), n = sigma (1 + sqrt(c2^2 + c1^4) sigma + O(sigma^2)) and p^2 = c1^2 n^2 (1 + O(n^2)), so
 beta = 1/(c1^2 n) + O(sigma) = 1/(c1^2 sigma) + (c2 + c1^2)/c1^2 + O(sigma),  beta_0 = 1 + c2/c1^2.
With Step 1, c2/c1^2 = 1 + k + u, so beta_0 = k + u and
 chi(b0) = chi(k + u) = (-1)^(r k) chi(u) = (-1)^(r (m-1)/2) chi(u).
(Cross-check via norms: psi(sigma) = psi(n) psi(sigma/n) = psi(1 + sqrt(e2) sigma + ...) = chi(beta_{-1} sqrt(e2)),
e2 = c2^2 + c1^4, beta_{-1} = 1/c1^2: same value.) QED.

The two cases together are chi(b0) = chi(C(m,2) + [m odd] u) (C(m,2) = m(m-1)/2 read in F_2: for m even its parity
is that of m/2, for m odd that of (m-1)/2), as stated by X11.

## 6. Numerical checks (CLAIM_1.md, sha256 ef759142...)
* Test E (Lemma E with c1..c7 random over F_256, seed 2026121751, 500 trials): 0 failures. PASS.
  (One earlier debugging run with seed 2026121750, 200 trials, 0 failures, before registration: exploratory only.)
* Test B2 (Claim B at d = 16, 18, 20, outside X11's d <= 14; q in {2, 4}; seeds 2026121763-68; 36 L): 36/36 match.
  PASS. chi(b0) values: d = 16 all +1; d = 20 all -1 for q = 2 and all +1 for q = 4; d = 18 mixed (7 -1, 5 +1).
  Results in results_b2.jsonl.

## 7. What is used and where care is needed
* Step 0 needs b1 = 0, true exactly because m >= 2; Step 2 needs Gallagher's determinant formula and the
  transfer/inclusion compatibility of local class field theory; Step 5 needs Schmid's formula for the
  Artin-Schreier symbol (sign conventions are irrelevant in characteristic 2).
* The proof gives slightly more: for m even, sgn_0 is unramified over K_0 (Lemma P holds for every element of G_{K_0},
  and inertia acts trivially on F_Q), and the answer is independent of every coefficient of L.
* Not covered (as in X11): even d with l_{d-1} = 0.
