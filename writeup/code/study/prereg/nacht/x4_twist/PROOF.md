# X4: the twist polygon is a Mazur-Katz Hodge polygon (2026-12-17)

## Setting (as in W9b)
q = p^r, P in F_q[t] monic irreducible of degree d >= 2, theta = t mod P, F_Q = F_q[t]/P (Q = q^d), N = Q - 1,
G = (F_q[t]/P)^* = F_Q^* (cyclic of order N, prime to p). O = W(F_Q), omega: F_Q^* -> mu_N in O the Teichmueller
character, chi_j = omega^{-j}, k = N - j, even <=> (q-1) | j, deg = d - 2 (even) or d - 1 (odd),
L*(u, chi) = L(u, chi)/(1 - u) (even) or L(u, chi) (odd), L*_n its coefficients, v_p on O, v_q = v_p / r.
l(m) = base-q digit sum of m in [0, N] (d digits); for m not divisible by N put

    a(m) = ceil(l(m)/(q-1)) - 1 = floor(l(m)/(q-1)) - [ (q-1) | m ].

Note a(qm mod N) = a(m) (rotation of digits) and a(m) + a(N - m) = deg(m) (deg as above for chi_m).
h_i = a(p^i k mod N), i = 0..r-1 (these are W9b's a_i). Twist polygon in v_p units:

    T_p(n) = sum_{i=0}^{r-1} max(0, n - h_i),       TP = T_p / r   (in v_q units),

i.e. slopes s_m = (1/r) #{i : m > h_i}, m = 1..deg (exactly W9b LAWS_3).

## Theorem 1 (NP >= TP). For every q = p^r, every P and every j not divisible by N:
    v_p(L*_n(chi_j)) >= sum_i max(0, n - h_i)    for n = 0..deg,
so the Newton polygon of L*(u, chi_j) (v_q units) lies on or above TP, with the same endpoints.

## Proof
Step 0 (the curve). X = smooth projective model of the Carlitz cyclotomic field K(Lambda_P)/F_q(t): geometrically
connected over F_q (constant field F_q), Galois group G, sigma_a(lambda) = C_a(lambda). Over F_Q (which contains mu_N)
the extension F_Q(t)(Lambda_P)/F_Q(t) is cyclic of degree N prime to p, hence Kummer: F_Q(t)(y), y^N in F_Q(t).
Branch points: the d places t = theta^{q^i} above P (totally ramified) and infinity (inertia F_q^*, order q-1).
Inertia character at t = theta: lambda is a uniformizer and C_a(x) = a x + (higher), so sigma_a(lambda)/lambda = a mod P,
i.e. iota_0(sigma_a) = a(theta) in F_Q^*, which is omega-bar (omega mod p). The q-Frobenius of F_Q commutes with G and moves
place i to place i+1, so iota_i = iota_0^{q^i}. Choose the Kummer generator y in the iota_0-eigenspace; then
    y^N = c * prod_{i=0}^{d-1} (t - theta^{q^i})^{e_i},   e_i = q^{-i} mod N,   e_infinity = -sum e_i = -N/(q-1) mod N.
(Standard: Rosen, Number Theory in Function Fields, ch. 12 for C_a, lambda, ramification.)

Step 1 (Hodge numbers per character). For a tame cyclic cover y^N = prod (t - x_i)^{e_i} of P^1, the space of regular
differentials on which G acts (by pullback) through iota_0^{-m} (0 < m < N) has dimension
    f(m) = -1 + sum over all branch points (infinity included) of < m e_i / N >     (fractional part),
valid in any characteristic prime to N (Bouw 2001, The p-rank of ramified covers of curves, Lemma 4.3; Moonen 2010;
Li-Mantovan-Pries-Tang, arXiv 1805.06914, eq. (2.4)). Here sum_i <m q^{-i}/N> = l(m)/(q-1) (the q^{-i} m mod N are the d
digit rotations of m, which sum to l(m) N/(q-1)), and <-m/(q-1)> = <-l(m)/(q-1)> since m = l(m) mod (q-1). Hence
    f(m) = l(m)/(q-1) + <-l(m)/(q-1)> - 1 = ceil(l(m)/(q-1)) - 1 = a(m).
By Serre duality dim H^1(X, O)_{iota_0^{-m}} = f(N - m) = a(N - m), and the iota_0^{-m} part of H^1_dR(X_{F_Q}) has
dimension a(m) + a(N - m) = deg(m) (Hodge-de Rham degenerates for curves).

Step 2 (crystals, standard facts). M = H^1_cris(X / W(F_q)): free of rank 2g, sigma-semilinear F, sigma^{-1}-semilinear V,
FV = VF = p, M/pM = H^1_dR(X/F_q), and ker(F mod p) = Fil^1 = H^0(X, Omega) (Mazur 1972; Oda 1969 via the Dieudonne
module of Jac(X)[p]). Katz-Messing (1974): det(1 - u F^r | M) = numerator of Z(X/F_q, u); applied to all twists of X by
elements of G (whose q-Frobenius is g^{-1} F^r) it gives Tr(g F^{rn} | M) = Tr(g Frob^n | H^1_et) for all g, n, so the
characteristic polynomial of F^r on each chi-isotypic part equals the etale one, i.e. the Artin L-function of chi^eps for
a fixed global sign eps in {+1, -1} (the Artin L-function of a nontrivial Dirichlet character of conductor P is L*:
the Euler factor at infinity is (1 - u)^{-1} for even chi and 1 for odd chi; Rosen ch. 9, 12).

Step 3 (decomposition). Put M_O = M (x)_{Z_p} O = prod over the r embeddings tau: W(F_q) -> O of M (x)_{W,tau} O. G acts
O-linearly and |G| = N is a unit, so each factor splits into chi-eigenspaces M_{tau,chi}, chi: G -> mu_N. F (x) 1 is
O-linear, commutes with G, and maps M_{tau,chi} into M_{tau sigma^{-1}, chi}; V maps back, so for the O-linear maps
F_i: M_{tau_0 sigma^{-i}, chi} -> M_{tau_0 sigma^{-i-1}, chi} (i = 0..r-1, free O-modules of rank deg):
  (a) p M_{target} = F_i V (M_{target}) is contained in F_i(M_{source}): the elementary divisors of F_i are 1 or p;
  (b) the number of unit elementary divisors = rank of F_i mod p = deg - dim(Fil^1 part of the source).
Mod p, M_{tau,chi}/p = (H^1_dR(X/F_q) (x)_{F_q,tau} F_Q)_{chi-bar}. Base change along the s-th power of the p-Frobenius
turns a psi-eigenvector into a psi^{p^s}-eigenvector, so as i runs over 0..r-1 the Fil^1 parts have dimensions
a(m p^{s}) for the r residues s mod r (the set {a(m p^s)} only depends on s mod r because a(qx) = a(x)), where chi-bar =
iota_0^{-m}. Thus F_i has exactly h'_i = deg - a(m p^{s_i}) = a((N - m) p^{s_i}) unit elementary divisors, {s_i} = Z/r.
Phi = F_{r-1} ... F_0 is O-linear on M_{tau_0,chi} and is F^r restricted there; cycling the chain (AB vs BA, all F_i
injective) shows the characteristic polynomial does not depend on tau_0. By Step 2 det(1 - u Phi) = L*(u, chi^eps).

Step 4 (the inequality: Smith normal form + Cauchy-Binet). The coefficient of u^n in det(1 - u Phi) is
(-1)^n Tr(wedge^n Phi), and wedge^n Phi = wedge^n F_{r-1} ... wedge^n F_0 in the induced bases (Cauchy-Binet). Every
entry of wedge^n F_i is an n x n minor of F_i, hence divisible by the product of its n smallest elementary divisors,
p^{max(0, n - h'_i)}. So every entry of wedge^n Phi, and its trace, is divisible by p^{sum_i max(0, n - h'_i)}.
The right side is convex in n (sum of convex functions), so the Newton polygon (lower convex hull) lies above it.
Endpoints: v_p(det Phi) = sum_i v_p(det F_i) = sum_i (deg - h'_i) exactly, so NP and the bound share both endpoints.

Step 5 (fixing m and eps). chi = chi_j = omega^{-j} reduces to iota_0^{-j}, so m = eps' j for a global sign eps'
(product of eps and the pullback/Artin convention); then h'_i = a(p^{s_i}(N - eps' j)). The sign is global (one
convention for all characters), so one character decides it. Take q > 2, j = 1 (odd, deg = d - 1, d >= 2):
L_{d-1} = sum_{f monic, deg f = d-1} omega(f)^{N-1} == sum_{x in V} x^{-1} (mod p), V = theta^{d-1} + span(1..theta^{d-2})
= {x : Tr_{F_Q/F_q}(beta x) = 1} for some beta != 0 (an affine hyperplane missing 0). With y = beta x the sum is
beta * sum_{Tr y = 1} y^{Q-2} = -beta * sum_y y^{Q-2} (Tr(y) - 1)^{q-1} (since [Tr y = 1] = 1 - (Tr y - 1)^{q-1} and
sum_y y^{Q-2} = 0). Expanding, (Tr y)^s is a sum of monomials y^e with e of base-q digit sum s <= q - 1, so
1 <= e < 2(Q-1); sum_y y^{Q-2+e} != 0 forces e = 1 (s = 1). That term is (q-1)(-1)^{q-2} sum_y y^{Q-1} = (-1)(-1)^q(-1),
so L_{d-1} == -beta (-1)^q != 0 mod p: the leading coefficient is a unit, v_p(det Phi) = 0 for chi_1,
every h'_i = deg. Now a(p^i (N-1)) = floor((d(q-1) - p^i)/(q-1)) = d - 1 = deg for 0 <= p^i <= q - 1, while
a(p^i * 1) = 0. Hence eps' = +1 and h'_i = a(p^{s_i} k) = h_i (as a multiset). The sign is a convention of the comparison (Artin L vs
eigenspace, pullback action) and does not depend on q; for q = 2 (r = 1) Theorem 1 is also W8a/Shiomi. QED

## Corollaries (proved)
C1 (sum law, Stickelberger-free). Sum of slopes = (1/r) sum_i (deg - h_i) = (1/r) sum_i a(p^i j). Using
   sum_{i<r} l(p^i j mod N) = s_p(j) (q-1)/(p-1) this is s_p(j)/(r(p-1)) - 1 (even) and
   (s_p(j) - s_p(j mod (q-1)))/(r(p-1)) (odd): W9b LAWS_1 C1, now proved (W9b only had it modulo a root-number identity).
C2 (vertex criterion). The vertices of TP lie in {h_i} intersected with (0, deg). NP = TP  <=>  v_p(L*_x) = T_p(x) for
   every vertex x of TP. (=>: vertices of NP are attained by coefficients. <=: NP <= v_p(L*_x) = T_p(x) <= NP at each
   vertex, and between consecutive vertices TP is a chord of the convex NP, so NP <= TP there.)
C3 (r <= 2: equality = W9b counts). For r = 1, 2 the only possible vertices are min h_i and max h_i, and
   NP(min h) = 0 <=> #slope0 = min h, NP(max h) = T(max h) <=> #slope1 = deg - max h (the last slopes of TP are 1).
   With W9b Theorem A:  NP = TP  <=>  Z_P(k) != 0 and Z_P(j) != 0, where Z_P(m) = S_n(m)(theta),
   S_n(m)(t) = sum_{f monic, deg f = n} f(t)^m in F_p[t] (Carlitz-Goss power sum, n = G_q(m)). So for q = p, p^2:
   P is non-mu-ordinary at chi_j iff P divides one of two fixed power-sum polynomials. This proves LAWS_3's
   "counts attained => NP = TP" for q = 4, 9, 25 and explains why it fails for r >= 3 (q = 8, 16, 27 data): there TP has
   interior vertices (distinct middle h_i) that the slope-0/slope-1 counts do not see.
C4 (middle slopes when the counts are attained). r = 2: all middle slopes are 1/2 (W9b E4, E5 proved).
   r = 3: all middle slopes lie in [1/3, 2/3] (NP >= TP with common points at min h and max h); the observed 1/2 cases are
   exactly failures at the interior vertex.
C5 (Boeckle-Thakur's bound as a Hodge number). #slope0 <= min_i h_i = min_i floor(l(p^i k)/(q-1)) - [even] = L_BT(k) - [even]:
   BT's generic slope-zero multiplicity is the minimum of the r Hodge numbers of the Frobenius-twisted pieces.

## Literature status
- TP is the "mu-ordinary" (or "Hodge-Stickelberger"/average Hodge) polygon of the unitary PEL datum attached to the
  p-orbit of chi: average over the Frobenius orbit of the signature polygons (Moonen, Serre-Tate theory for moduli spaces
  of PEL type, Ann. ENS 2004; Li-Mantovan-Pries-Tang, Newton polygons arising from special families of cyclic covers of
  the projective line, Res. Number Theory 2019 / arXiv 1805.06914, Prop. 4.3, condition (WA) "nu >= mu-ordinary"; Bouw's
  signature formula). Newton above Hodge: Mazur 1972/73, Katz (Slope filtration of F-crystals, Asterisque 63, 1979,
  Thm 1.4.1), Rapoport-Richartz 1996 (B(G, mu)). Genericity of mu-ordinary: Wedhorn 1999, Moonen 2004 (largest EO stratum
  = mu-ordinary Newton stratum). Mu-ordinary Hasse invariants: Goldring-Nicole 2017, Koskivirta-Wedhorn 2018.
- Boeckle-Thakur JTNB 29 (2017) and Shiomi 2011/2013 treat only slope-zero multiplicities (p-rank), not the full
  polygon; the twist polygon for Carlitz cyclotomic L-functions, the Kummer signature computation f(m) = a(m) and the
  resulting Theorem 1 were not found stated anywhere (thin search, 6 queries). Theorem 1 is a direct application of
  standard theory once the signature is computed; I claim no novelty beyond that assembly.
- Elementary route (Stickelberger / Adolphson-Sperber style digit bounds) was not needed; the inequality is pure linear
  algebra (Step 4) on top of the crystalline facts of Step 2.

## Standard facts used (all cited, none reproved)
Kummer theory; Carlitz module basics (Rosen ch. 12); signature formula for tame cyclic covers (Bouw; LMPT (2.4));
Serre duality; crystalline cohomology of curves with F, V, Fil^1 = ker(F mod p) (Mazur, Oda); Katz-Messing plus twisting
(equivariant trace identity); Artin L-functions = Dirichlet L* for Carlitz characters (Rosen ch. 9, 12); Smith normal form
over a DVR and Cauchy-Binet.

## Gaps / honesty
- Step 5's mod-p evaluation of the j = 1 leading coefficient is elementary and was also confirmed by W9b's engine data
  (all slopes of chi_1 are 0 in every file, and the opposite sign would contradict NP >= TP in >= 99 percent of pairs).
- The equivariant Katz-Messing statement is used in the standard "twist by g" form; I did not re-derive the Galois
  descent of crystalline cohomology of twists.
- Equality for r >= 3 at interior vertices has only the p-adic criterion C2 (equivalently: nonvanishing of the
  mu-ordinary Hasse invariant of the chi-orbit, i.e. trace mod p of the normalized composite of wedge^x F_i). An
  explicit F_q[t] power-sum formula for it (analogue of Z_P) is OPEN.

## Density heuristic (NOT proved; registered as D1/D2 in LAWS_1)
- If q^e j == j mod N (e = e(j) = size of the q-orbit of j), chi_j = chi' o Norm_{F_Q/F_{q^e}} for a character chi' of
  F_{q^e}^*. For e = 1, chi(f) = chi0(Res(f, P)) = (P/f)_m up to sign (power-residue reciprocity), so L*(u, chi) is the
  chi0-part of the L-function of the superelliptic curve y^m = P(t), m = ord(chi0) | q - 1. These curves form a family
  over the affine space of monic degree-d polynomials, in which the non-mu-ordinary locus of the chi0-orbit is the zero
  set of a mu-ordinary Hasse invariant (Moonen; Goldring-Nicole; Koskivirta-Wedhorn), a hypersurface. Lang-Weil then
  gives failure density about (number of absolutely irreducible F_q-components)/q per independent vertex condition.
  For general e the same argument runs over F_{q^e} (P splits into e factors over F_{q^e}), giving about q^{-e}.
- For generic j (e = d) this predicts about c/Q, but the true failures are clustered on few P: for r <= 2 failure means
  P | S_n(m)(t) for a fixed power-sum polynomial S_n(m) in F_p[t] (Cor C3), whose degree-d factors are structured
  (e.g. the trace-zero P when d = p^s, Q-power-sum factorizations); observed excess over c/Q is 0.4x to 60x. No model.

## C6 (explicit mod-p criterion for norm characters; proof = standard facts, tested in LAWS_2/LAWS_3)
For j = c N/(q-1) (chi_j = chi0 o Norm, e(j) = 1) L*(u, chi_j) is, up to u -> -u, the chi0-part of the L-function of
y^(q-1) = P(t) (power-residue reciprocity). The slope-0 multiplicity of a Frobenius piece equals the stable rank of the
Cartier (= dual Hasse-Witt) composite on the matching piece of H^0(Omega); in the basis t^(a-1) dt / y^b
(1 <= a <= ceil(d b/(q-1)) - 1) the Cartier step b -> b' (p b' == b mod q-1) has entries
(coef of t^(p a' - a) in P^s)^(1/p), s = (p b' - b)/(q-1). Hence:
- q = p: NP = TP <=> det[coef of t^(p a' - a) in P(t)^c]_{a,a' <= ceil(dc/(p-1)) - 1} != 0 (mod p).
- r = 2: NP = TP <=> for b = c and b = q-1-c the r-step composite has stable rank min of the piece dimensions (Cor C3).
- r = 3: the same Cartier ranks characterize exactly "counts attained"; interior-vertex failures are invisible to them
  (they need the conjugate filtration / V^{-1}, i.e. the full F-zip), confirmed in data (l5_q8_d5, fresh_q8_d6).
This also explains the 1/q law (D1): the bad locus is a hypersurface (a determinant in the coefficients of P), Lang-Weil.
Exception seen: q = 19, d = 3 has no norm-character failure at all among irreducible P (for the quadratic character this
is forced: y^2 = P(t) supersingular over F_p means #E(F_p) = p + 1 even, so P has a root); there the bad locus lies in the
reducible P, so the 1/q heuristic (LAWS_2 M4) fails for small d.
