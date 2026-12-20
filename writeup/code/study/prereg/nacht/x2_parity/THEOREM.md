# Composition parity in characteristic 2: statement, proof, corollaries

X2, 2026-12-17. Supersedes w10b_gl_f4/proof.txt (differences listed in section 7). Computer checks: section 6.

## 1. Setting and notation

q = 2^r. lambda(f) = (-1)^Omega(f) is the Liouville function on F_q[t] (prime factors counted with multiplicity,
lambda(c) = 1 for constants). chi(x) = (-1)^{Tr_{F_q/F_2}(x)}. For a monic F of degree k, s(F) is the coefficient of
t^{k-1} (the sum of the roots).

L in F_q[t] is monic of degree d >= 1 with L' != 0. In characteristic 2, L' is a square: L' = A^2, a := deg A
(so 2a <= d - 1, with 2a = d - 1 iff d is odd). Write L = E^2 + x A^2 (E, A unique).

  R(t) := Res_x(A(x), L(x) - t) = lc(A)^d prod_{A(c)=0} (L(c) - t),   deg R = a.

For a monic irreducible pi | R let mu_pi = v_pi(R), and put  M := R^2 / rad(R) = prod_{pi | R} pi^(2 mu_pi - 1).
A critical point is a root c of A (in an algebraic closure), of multiplicity m_c; its critical value is L(c) (a root
of R). Its ramification index is e_c = ord_{x=c}(L(x) - L(c)) = min{ j >= 1 : (D_j L)(c) != 0 } (D_j = Hasse
derivative). Since ord_c(L') = 2 m_c, either e_c = 2 m_c + 1 (odd: c is tame) or e_c is even and <= 2 m_c (c is wild).
For m_c = 1: tame iff (D_2 L)(c) = 0, and D_2 L = E'^2 + x A'^2.

Berlekamp's invariant of a separable f = prod (x - x_i) over a field of characteristic 2 is
beta(f) = sum_{i<j} x_i x_j / (x_i + x_j)^2. Put B(t) := beta(L(x) - t) in F_q(t).

## 2. Statements

THEOREM 1 (residue form). For every monic F in F_q[t] coprime to R,
    lambda(F(L)) = lambda(F)^d * chi( sum_{v} Res_v( B(t) F'(t)/F(t) dt ) ),
the sum running over the poles v of B, all of which lie in {infinity} and the zeros of R.

THEOREM 2 (character form). There are b0, b1 in F_q and an F_q-linear form ell on F_q[t]/(M) such that for every monic
F of degree k coprime to R
    lambda(F(L)) = lambda(F)^d * chi( k b0 + b1 s(F) + ell(F'/F mod M) ).
Here F'/F mod M means F' F^{-1} in F_q[t]/(M) (F is invertible mod M). Equivalently: eps(F) := lambda(F(L)) lambda(F)^d
is a character of the ray class group of F_q[t] of modulus R^2 * infinity^2 (it depends on F only through deg F, s(F)
and F mod R^2). If R is squarefree, M = R.

REFINEMENTS (all proved below).
 (a) If 4a + 2 > d, then b1 = 0. In particular b1 = 0 for every odd d.                         [W11's corollary]
 (b) If every critical point above the roots of pi is tame, the pi-component of ell vanishes: Theorem 2 holds with M
     replaced by M_wild := prod over the "wild" pi (some wild critical point above a root of pi) of pi^(2 mu_pi - 1).
 (c) If d = 4a + 2, then b1 = l_{2a+1}^(-2) != 0, where l_{2a+1} is the coefficient of x^{2a+1} = x^{d/2} in L.
 (d) If some critical value has exactly one wild critical point above it and that point has e = 2, then the
     corresponding component of ell is nonzero (eps is ramified there).

COROLLARY GL_q (L' constant, d >= 2, so d even and a = 0, R = 1, M = 1):
    lambda(F(L)) = chi(k b0 + b1 s(F)) = lambda(L)^(k+1) lambda(L + s(F)),
and a -> lambda(L) lambda(L + a) is an additive character of F_q. (F = t gives chi(b0) = lambda(L); F = t + a gives
chi(b0 + b1 a) = lambda(L + a).) For q = 2 this is W3b's GL. For d = 2 (L = x^2 + c1 x + c0, c1 != 0) Refinement (c)
gives b1 = 1/c1^2, i.e. the classical rule for F(x^2 + x) when c1 = 1.

COROLLARY AL_q (corrected threshold). Let L = b + sum_{i=0}^{e} a_i x^(2^i) with a_0 a_e != 0 (F_2-linearized plus a
constant; this includes every F_q-linearized L = b + sum a_i x^(q^i) with a_0 != 0). If e >= 3, i.e. deg L >= 8, then
lambda(F(L)) = +1 for every monic F. This holds for every even q. For F_q-linearized L the threshold is deg L >= 8 for
every q >= 8 (so x^8 + a x over F_8 already qualifies) and deg L >= 16 for q = 4; proof.txt's "degree >= 64 for q = 8"
was too conservative (W11). For e = 2 (degree 4) the statement is false in general and only GL_q applies.

COROLLARY TB (totally biased L). The following are equivalent: (i) eps(F) = c^(deg F) for all F coprime to R, some
c = +-1; (ii) b1 = 0 and ell = 0; (iii) the geometric monodromy group of L(x) - t over F_q-bar(t) lies in A_d. They hold
if every critical point is tame and 4a + 2 > d (Refinements (a), (b)), and fail if d = 4a + 2 or if the hypothesis of
(d) holds. (Example: binomials L = x^n + a x^t, gcd(n, t) = 1, t != 2 != n - t, are TB: Abhyankar-Ou-Sathaye 1994,
(2.27)-(2.28).)

COROLLARY S (exact character sums). If L is not TB, then for every k >= 2a + 1 (k >= 2a when b1 = 0)
    sum_{F monic, deg F = k, gcd(F,R) = 1} lambda(F(L)) lambda(F)^d = 0.
For d even this is sum lambda(F(L)) = 0. Sharp form: if j_pi in {0, 1, 3, 5, ...} is the pole order of the reduced
B~ at pi (= the least pi-exponent of a working modulus) and f = prod_{j_pi > 0} pi^(j_pi + 1) is the finite conductor,
the sum vanishes exactly from k* = deg f + [b1 != 0] + sum_{pi | R, j_pi = 0} deg pi on, and is nonzero at k* - 1. For d odd, sum_k u^k sum_{deg F = k} lambda(F(L)) = Z_R(u^2) / E(u), where
E(u) = sum_{F coprime to R} eps(F) u^deg F is a polynomial of degree <= 2a and Z_R(u) = prod_{P | R}(1 - u^deg P)/(1 - qu).

COROLLARY I (irreducible values). If P is irreducible of degree m, coprime to R, and P(L) is irreducible, then
eps(P) = (-1)^(d-1), i.e. the law predicts lambda(P(L)) = -1. Quantitatively: P(L) is irreducible iff Frob_P acts on the
d roots of L(x) = alpha as a d-cycle (Step 1). Let G_0 <= G <= S_d be the geometric and arithmetic monodromy groups of
L(x) - t and C_m the coset of G_0 containing the Frobenius of F_{q^m}. By Chebotarev (Weil), as m -> infinity,
  #{P : deg P = m, P(L) irreducible} / #{P : deg P = m, eps(P) = (-1)^(d-1)}  ->  #(d-cycles in C_m) / #(g in C_m with
  sgn g = (-1)^(d-1)).
Relative to the naive density 1/d this is a factor c. c = 2 whenever G_0 = G in {S_d, A_d}. For prime d and C_m = G_0,
c = d(d-1)/|N_{G_0}(C_d)| if G_0 <= A_d and 2d(d-1)/|N_{G_0}(C_d)| otherwise, which equals 2 for S_d, A_d, AGL(1,d),
C_d x| C_((d-1)/2), PSL(2,4) = A_5 (d = 5) and PSL(3,2) (d = 7), but d - 1 for cyclic G_0 (L = x^d) and for dihedral
G_0 with d = 3 mod 4 (Dickson D_7: c = 6). Registered and tested as LAW B.


## 3. Proof of Theorems 1 and 2

Step 1 (norm). Let P be monic irreducible of degree m coprime to R, alpha a root, Q = q^m. The monic irreducible
factors of P(L) in F_q[x] correspond bijectively to those of L(x) - alpha in F_Q[x] (g -> N_{F_Q(x)/F_q(x)}(g) is a
bijection, because F_q[x]/(P(L)) = F_Q[x]/(L(x) - alpha) as F_q[x]-algebras); equivalently, to the primes of F_q[x]
above (P) in F_q(x)/F_q(t), t = L(x). P coprime to R means R(alpha) != 0, i.e. L(x) - alpha is separable, so P(L) is
squarefree and Omega(P(L)) = r := number of irreducible factors of L(x) - alpha over F_Q.

Step 2 (Berlekamp 1976). For a separable f of degree n over F_Q (char 2), delta = sum_{i<j} x_i/(x_i + x_j) satisfies
delta^2 + delta = beta(f), is fixed by even and moved to delta + 1 by odd permutations of the roots; hence Frobenius is
even iff delta in F_Q iff Tr_{F_Q/F_2}(beta(f)) = 0. Frobenius has sign (-1)^(n - r). So r = n + Tr(beta(f)) mod 2.
(Berlekamp, J. Algebra 38 (1976) 315-317; restated as mu(F) = (-1)^deg F chi_2(Berl F) in Carmon, Phil. Trans. R. Soc. A
373 (2015), eq. (2.6).) With f = L(x) - alpha, n = d:
lambda(P(L)) = (-1)^d chi(Tr_{F_Q/F_q} B(alpha)) = (-1)^d chi( sum_{P(alpha')=0} B(alpha') ).
Since lambda(P)^d = (-1)^d and lambda, eps are completely multiplicative, for F = prod P^(e_P) coprime to R:
    eps(F) = chi( sum_{F(alpha)=0} B(alpha) )   (roots with multiplicity).                         (*)

Step 3 (poles of B). beta(f) = xi(f)/disc(f) with xi a polynomial in the coefficients of f (Berlekamp; Carmon (2.2)-
(2.3)). For f = L(x) - t (monic in x) and char 2: disc(f) = Res(f, f') = prod_i A(x_i)^2 = Res_x(L - t, A)^2 = R(t)^2.
So B lies in F_q[t, 1/R], with a pole of order <= 2 mu_pi at each root of pi | R.

Step 4 (B at infinity). Let K = F_q((1/t)) with v(1/t) = 1, and x_1, ..., x_d the roots of L(X) = t in a splitting
field, v extended. v(x_i) = -1/d. Fix x = x_i; the z_j = x_j - x are the roots of
g(z) = (L(x + z) - L(x))/z = sum_{j=0}^{d-1} (D_{j+1} L)(x) z^j, whose coefficients c_j satisfy v(c_j) >= -(d-1-j)/d,
v(c_0) = v(A(x)^2) = -2a/d, c_{d-1} = 1. The largest root valuation is max_j (v(c_0) - v(c_j))/j <= (d - 2 - 2a)/d
(the j = 1 term dominates because d - 1 - 2a >= 0). By transitivity of the Galois group on the roots the same bound
holds for every pair, so every summand x_i x_j/(x_i + x_j)^2 of B has valuation >= -2/d - 2(d-2-2a)/d =
-(2d - 2 - 4a)/d > -2. B lies in F_q(t), so v(B) is an integer: v(B) >= -1. Hence the polynomial part of B (its
partial-fraction part at infinity) is b0' + b1 t. If 4a + 2 > d the bound is > -1 and v(B) >= 0, so b1 = 0
(Refinement (a)). This is W6a's valuation route (W11's suggested simplification), stated with integrality of v(B) as
W11 required; it replaces proof.txt's Herbrand / Hasse-Arf conductor argument and needs no folding at infinity.
(Single summands can go below -1, e.g. -5/3 for x^6 + x; only the sum is integral.)

Step 5 (residue form; Theorem 1). The differential omega = B F'/F dt on P^1 has simple poles at the roots alpha of F
with residue (multiplicity) * B(alpha) (B is regular there because F is coprime to R), and its other poles are poles of
B. The residue theorem (signs are irrelevant in characteristic 2) turns (*) into Theorem 1.

Step 6 (reduction modulo Artin-Schreier; closes the W11 gap). Let y in F_q(t) have poles only at zeros of R and at
infinity. For F coprime to R, sum_{F(alpha)=0} (y(alpha)^2 + y(alpha)) = z^2 + z with z = sum y(alpha) in F_q, and
Tr_{F_q/F_2}(z^2 + z) = 0. So B may be replaced by any B~ with B - B~ = y^2 + y, y of this kind, without changing (*).
Folding over F_q-irreducible factors (proof.txt folded at roots gamma of R that need not lie in F_q, the gap W11
flagged): let pi | R be irreducible, F_pi = F_q[t]/(pi) (perfect). Write the principal part of B at pi as
sum_{e <= 2 mu_pi} u_e / pi^e with deg u_e < deg pi. If the highest e = 2f is even, choose w with w^2 = u_e mod pi
(deg w < deg pi) and subtract (w/pi^f)^2 + w/pi^f: this is of the allowed kind, removes the order-2f term and creates
only terms of lower order at pi and terms regular elsewhere and vanishing at infinity. Repeating (top down, for every
even order), B~ = b0 + b1 t + sum_pi h_pi with h_pi = sum_{e odd <= 2 mu_pi - 1} u_e / pi^e. (Equivalently: folding
commutes with Gal(F_q-bar/F_q), so the reduction can be done over F_q.) Then
    sum_{F(alpha)=0} B~(alpha) = k b0 + b1 s(F) + sum_pi sum_{pi(gamma)=0} Res_gamma(h_pi F'/F dt),
using the residue theorem for each h_pi (h_pi F'/F = O(t^-2) at infinity, so no residue there). Res_gamma(h_pi G dt)
depends only on G mod (t - gamma)^(2 mu_pi - 1), and the sum over the conjugate roots gamma of pi is an F_q-linear
function of G mod pi^(2 mu_pi - 1) with values in F_q. Set ell(G) := sum_pi sum_{pi(gamma)=0} Res_gamma(h_pi G dt) on
F_q[t]/(M). This is Theorem 2. (b0 is the constant term of B~ at infinity.)

Step 7 (local refinements). The Artin-Schreier extension y^2 + y = B of F_q(t) is the fixed field of the even part of
the Galois closure Omega of F_q(x)/F_q(t) (Step 2): its character is the sign character sgn of Gal(Omega/F_q(t)) acting
on the d roots. In the reduced form B~ all pole orders are odd, so the extension is unramified at a place iff B~ has no
pole there (Stichtenoth, Algebraic Function Fields and Codes, Prop. 3.7.8). Let I be an inertia group above a root
gamma of R and P its wild (2-)subgroup. The I-orbits on the roots are the points c above gamma, of sizes e_c.
 - If every c above gamma is tame, P acts trivially on every orbit, so P = 1, I is cyclic and acts as a product of
   e_c-cycles, all of odd length, hence even: sgn is unramified at gamma and h_pi = 0. This is Refinement (b).
 - If exactly one c above gamma is wild and e_c = 2, then P fixes the tame orbits pointwise and is transitive on the
   2-element orbit of c, so some sigma in P acts as a transposition: sgn is ramified at gamma, h_pi != 0. Refinement (d).
 - At infinity e = d. If d is odd the inertia is tame and generated by a d-cycle, which is even: b1 = 0 (second proof
   of Refinement (a) for odd d).

Proof of Refinement (c) (d = 4a + 2). In Step 4, D_2 L has leading term C(d,2) x^(d-2) with C(d,2) odd (d = 2 mod 4),
so v(c_1) = -(d-2)/d exactly and the first Newton segment of g has length 1 and is strictly steeper than the rest:
every root x has exactly one partner x' with v(x' - x) = (d-2-2a)/d = 2a/d, and z = x' - x = (c_0/c_1)(1 + o(1)).
With A(x) = alpha x^a (1 + o(1)), alpha^2 = l_{2a+1}, and x^d = t(1 + o(1)), the pair term is
x x'/z^2 = x^2 c_1^2/c_0^2 (1 + o(1)) = alpha^(-4) x^(2d-2-4a) (1 + o(1)) = alpha^(-4) t (1 + o(1)).
The d/2 = 2a + 1 pairs give alpha^(-4) t (1 + o(1)) since 2a + 1 is odd; every other summand has valuation > -1 (its
root difference is smaller). The set of closest pairs is Galois-stable, so B - alpha^(-4) t lies in K with valuation
> -1, hence >= 0. So b1 = alpha^(-4) = l_{2a+1}^(-2). (For d = 2 mod 4 with 4a + 2 < d the same leading terms cancel:
the leading coefficients of the roots run over the (d/2)-th roots of unity and sum_zeta zeta^(2d-2-4a) = 0; b1 is then
decided by lower-order terms.)

Proof of AL_q. Here L' = a_0 is constant, R = 1, and the roots of L(x) = alpha form a coset y + V of the F_2-space
V = ker(L - b) of dimension e. Frobenius x -> x^Q preserves the coset and acts on it by an affine F_2-linear map. AGL(e, 2)
is generated by translations (2^(e-1) transpositions) and transvections (fix a hyperplane, swap 2^(e-2) pairs); both are
even for e >= 3 (sign of linear permutations over F_2: e.g. Wu-Zhu, arXiv 2610.36727, Thm 15.67). So r = d = 0 mod 2,
lambda(P(L)) = +1 for every irreducible P, and lambda(F(L)) = +1 for every F by multiplicativity.

Proof of Corollary TB. (ii) => (i) is Theorem 2. (i) => (ii): eps is a character of the ray class group mod R^2 inf^2;
if it equals c^deg it is trivial on the degree-0 part, so b1 = 0 and ell = 0 (equidistribution as in Corollary S).
(ii) <=> (iii): eps(Frob_P) = sgn(Frob_P); by Chebotarev, sgn is trivial on G_0 iff it depends only on deg P. The
sufficient and necessary criteria are Refinements (a)-(d).

Proof of the sharp form of Corollary S. The pi-part of ell is G -> sum Res(h_pi G dt) with h_pi of exact pole order
j_pi (odd, leading coefficient nonzero), so it depends on G mod pi^(j_pi) and not on G mod pi^(j_pi - 1); since
F'/F mod pi^j depends on F mod pi^(j+1) and genuinely so for odd j, the conductor exponent of eps at pi is j_pi + 1.
For the primitive character the complete L-function has degree deg(conductor) - 2 (genus 0, functional equation, nonzero
leading coefficient); the sum over monic F equals it times (1 - u) when eps is unramified at infinity (eps is trivial on
the odd-order group F_q^*, hence even) and equals it when b1 != 0 (conductor exponent 2 at infinity). Removing the F
divisible by a pi | R with j_pi = 0 multiplies by 1 - eps(pi) u^(deg pi). So deg E = deg f - 1 + [b1 != 0] +
sum_{j_pi = 0} deg pi with nonzero leading coefficient, and S(k) is the coefficient of u^k in E(u).

Proof of Corollary S. (F mod R^2, s(F)) is equidistributed over the monic F of degree k as soon as k >= deg R^2 + 1 =
2a + 1 (k >= 2a when s(F) is not needed): the conditions are affine in the coefficients. eps is a character of the
group of these data (restricted to F coprime to R), nontrivial when L is not TB, so it sums to zero. The generating
function for d odd follows from the Euler product sum lambda(F) eps(F) u^deg F = prod_{P not | R} (1 + eps(P) u^deg P)^-1
= prod (1 - eps(P) u^deg P)/(1 - u^(2 deg P)) = Z_R(u^2)/E(u).

## 4. Odd q (Theorem 3)

THEOREM 3. q odd, eta the quadratic character of F_q, L monic of degree d with L' != 0, e = deg L',
D(t) = disc_x(L(x) - t) = (-1)^(d(d-1)/2 + de + e) lc(L')^d chi_L(t), chi_L the characteristic polynomial of
multiplication by L on F_q[x]/(L'). For F monic of degree k coprime to D:
    lambda(F(L)) = lambda(F)^d * epsilon^k * (F / D1),  epsilon = eta((-1)^(d(d-1)/2 + de) lc(L')^d),
where D1 is the product of the irreducible factors of D of odd multiplicity and (F/D1) = prod_{pi | D1} eta(Res(pi, F)) is
the Jacobi symbol. So eps(F) is a quadratic Dirichlet character mod D1 times epsilon^deg F: no dependence on s(F) and no
infinity part, unlike characteristic 2 (where the sign character is an Artin-Schreier character, wild at infinity when
d is even).
Proof. Stickelberger over F_Q: (-1)^(d - r) = eta_Q(disc(L - alpha)) = eta_Q(D(alpha)), so lambda(P(L)) =
(-1)^d eta(N(D(alpha))) = (-1)^d eta(Res(P, D)); multiply over P | F to get lambda(F)^d eta(Res(F, D)), then
Res(F, D) = (-1)^(k deg D) lc(D)^k prod_{D(beta)=0} F(beta) gives the Jacobi form. Equivalently (Kim-Koepf's route):
disc(F(L)) is a constant times disc(F)^d Res(F, D), and Stickelberger is applied to F(L) directly.

## 5. Novelty (sources in the final report)

Theorem 2's ingredients (Berlekamp's discriminant, the norm correspondence, the residue theorem, Artin-Schreier
reduction, inertia groups) are standard, and reading the parity of the number of primes above P as the sign of
Frobenius is classical. No source found states the composition law in characteristic 2 in this form (a character of
modulus R^2 inf^2; dependence on F only through deg F, lambda(F), s(F), F'/F mod R^2/rad R), nor GL_q, Refinements
(a)-(d), Corollary S, Corollary I's constant or the TB criteria. AL_q's ingredients are classical. The odd-q Theorem 3 is
Stickelberger plus the discriminant of a composition (Kim-Koepf 2010; McKay-Wang 1989) and is very likely known in
substance.

## 6. Computer checks (C over F_2: f2lib.h, f2fit.h; Python over F_4, F_8: gf.py, c5.py from W10b; over F_3, F_5: fp.py)

 - validate.txt: Liouville sums over F_2 (sum lambda = +-2^ceil(n/2), exact) and irreducible counts n <= 16;
   xcheck.txt: 40 compositions cross-checked against W10b's independent Python factor counter (0 mismatches).
 - check_T12_q2.txt (seed 2026121702; 300 random L over F_2, d = 8..13): Theorem 2 with modulus M and s(F):
   0 mismatches in 18,000 predicted test values; Refinement (a) (no s(F) for odd d or 4a + 2 > d, 269 L): 0 mismatches
   in 16,140; Refinement (b) (modulus M_wild): 0 mismatches in 18,000 (with s) and 16,140 (without). Controls:
   dropping s(F) for even d with 4a + 2 <= d fails for 11/31 L; lowering the exponent of one wild factor by 1 fails for
   172/272 L (the wild part is genuinely needed; the remaining 100 show M_wild is an upper bound, not the conductor).
 - Refinements (b), (d), (c) over F_2 for every L of degree <= 13 (and the 512 L of degree 14 with a = 3): the census
   (LAW C) found 0 exceptions; Refinement (c) and the value of b1 over F_4, F_8: LAW D.
 - Corollary S: LAW A (bound) and LAW F (sharp onset k*, conductor parity). Corollary I: LAW B (prime d), LAW H1
   (composite and even d), LAW H2 (odd q). Theorem 3: LAW E. Refinements over F_4 with non-rational critical values:
   LAW G.
 - AL_q threshold and GL_q at q = 8: check_AL_q8.txt (seed 2026121721): degree 8 (x^8 + a x + b and F_2-linearized),
   240 cases, lambda = -1 in 0; degree-4 control lambda = -1 in 48/100; GL_8 at d = 6: 0 mismatches in 90.
 - Registered results: LAW A, B, D, E, F, G, H1, H2 PASS; LAW C: C1, C2 PASS, C3 FAIL (a guessed count formula for TB L,
   not a consequence of the theorem); LAW B's first run had a harness bug (exclusions not applied) and was rerun.

## 7. Changes relative to w10b_gl_f4/proof.txt

 - Statement made precise (F monic coprime to R; F'/F mod M is F' F^{-1} in F_q[t]/(M); eps depends on F mod R^2).
 - New residue form (Theorem 1), which needs no folding at all; folding is used only to locate the modulus.
 - Folding done over F_q-irreducible factors of R (closes the gap in Step 4 of proof.txt flagged by W11).
 - The Herbrand/Hasse-Arf argument at infinity replaced by the direct valuation bound (W6a/W11), with integrality.
 - Refinement (a) (W11's corollary, plus: every odd d), (b) tame critical values drop out, (c) exact b1 for d = 4a + 2,
   (d) necessary criterion; Corollaries TB, S, I.
 - AL_q threshold corrected: degree >= 8 for every F_2-linearized L and every even q (x^8 + a x over F_8 qualifies).
