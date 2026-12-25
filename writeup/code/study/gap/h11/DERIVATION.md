# The near-divisor count as a point count: the variety X_G, its zeta function, and the size of its cohomology (fork gapH11, loops 269-272, 25 Dec 2026)

Setting (gap/h3, h6, h9): G monic of degree n over F_q, window size h = q^k (the class of G modulo the low part of degree < k),
J = ND_L(G) = #{C monic of degree L over F_q : deg(G mod C) < k} = #{(C, R) : deg C = L, deg R < k, C | G - R}.
The core needs k < L < n - k; by the symmetry C <-> Q = (G - R)/C, ND_L = ND_{n-L}, so L <= n/2 suffices.

## 1. The variety X_G and its dimension (proved)

Write C = x^L + c_{L-1} x^{L-1} + ... + c_0. The remainder G mod C has coefficients that are polynomials in (c_0, ..., c_{L-1})
with coefficients in F_q (long division of a fixed G by a generic monic C; no division by c's since C is monic). Hence

    X_G := { (c_0, ..., c_{L-1}) : coefficient_i (G mod C) = 0 for i = k, ..., L-1 }  in  A^L,

an affine variety over F_q cut out by L - k equations in L unknowns, and ND_L(G) = #X_G(F_q). Over an extension F_{q^r} the
same equations count the near-divisors of G over F_{q^r}, i.e. J(r) := #X_G(F_{q^r}) is the near-divisor count of the window
of size q^{rk} around G over F_{q^r} (the window base-changed). Equivalently, in the pair picture, X_G is the fibre of the
multiplication map (Q, C) -> QC over the affine subspace G + {deg < k}: the equations "coefficients k..n-1 of QC equal those
of G" determine Q from C (the top n - L of them, by division) and leave the L - k equations above on C.

Dimension: each equation cuts at most one dimension, so dim X_G >= k; the point count J(r) = q^{rk} + (lower order) in every
case below, so dim X_G = k = log_q h exactly (and the uniform-fibre theorem of gap/h3 is the statement that for L <= k or
L >= n - k the L - k equations are empty or the variety is a product with an affine space: J = q^{rk} exactly).
The window exponent k is the dimension of the variety; the core is its non-trivial cohomology.

Degrees: coefficient_i(G mod C) has degree <= n - L in the c's (each division step raises the degree by one, n - L steps),
so X_G is cut out by L - k hypersurfaces of degree <= n - L + 1 in A^L. For L = k + 1 (depth 1) a single hypersurface of
dimension k; for k = 1 a plane curve of degree <= n - 1 (its arithmetic genus is at most (n-2)(n-3)/2).

## 2. Zeta function and the error sequence (classical: Weil; Grothendieck-Lefschetz)

J(r) = sum_i (-1)^i Tr(Frob^r | H^i_c(X_G)) = q^{rk} + E(r), and E(r) = sum_j epsilon_j alpha_j^r is a finite exponential sum
whose exponents are the Frobenius eigenvalues of weight < 2k (plus eigenvalues q^k of extra k-dimensional components, which
appear as |alpha| = q^k with a root of unity). The minimal linear recurrence of E(r) (Berlekamp-Massey over Q, exact) has
order B = the number of eigenvalues with nonzero coefficient; it is determined once about 2B + 1 terms are available.
The eigenvalues are pure of integer weight w (|alpha| = q^{w/2}) when X_G is smooth and proper; for an affine, possibly
singular or reducible X_G mixed weights occur, and each eigenvalue of weight w < 2k contributes at most q^{rw/2} to the error.
For k = 1 (a curve): weight 2 = extra components (|alpha| = 2), weight 1 = H^1 of the normalisation (|alpha| = sqrt 2,
their number is 2 x genus), weight 0 = points at infinity / singular-point corrections (|alpha| = 1).

## 3. Two routes to J(r) (both implemented; they agree)

(a) lib11.py: enumerate all monic C of degree L over F_{2^r} (q^{rL} of them), reduce G mod C vectorised (log tables),
count those with the coefficients k..L-1 zero. Cost q^{rL}: r <= 11 (L = 2), 7 (L = 3), 5 (L = 4).
(b) lib_fact.py: enumerate the window (q^{rk} polynomials G + R over F_{2^r}), for each count the monic divisors of degree L
through squarefree decomposition (char 2) and distinct-degree factorisation; independent code, no tables. Cost q^{rk} poly:
r <= 13 for k = 1 (run to 11 for n >= 6), 6 for k = 2.
Agreement: every J(r) on the overlap of the two routes (all classes of n = 4, 5; subsets for n = 6-8) is identical; the
(C, Q)-enumeration check (check.py) agrees with route (a) on 60 values for r <= 3, 0 mismatches.

## 4. Results

See RESULT.md (table of B, weights, growth).
