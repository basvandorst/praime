# F_L(c) in closed form: the complexity-class Fourier transform is the near-divisor count itself (fork gapH9, loops 261-262, 25 Dec 2026, 10:46-10:49 UTC)

Setting as gap/h6: padded sequence s of length n, s_i = 0 for i < k, s_i = lambda_i for k <= i <= n-1 (k = n - m);
F_L(c) = sum over s of linear complexity exactly L (k < L <= n/2) of psi(-lambda.c - nxt(s)), lambda.c = sum_{i=k}^{n-1} s_i c_i,
nxt = s_n predicted by the minimal recurrence. G_c(x) := x^n + sum_{i=k}^{n-1} c_i x^i, the element of the class c with zero low part.

## 1. Parametrisation (classical: Massey; sequences as functionals on F_q[x]/(C))
Every sequence satisfying a monic recurrence C of degree L is s_i = ell(x^i mod C) for a unique linear functional ell on
F_q[x]/(C) (dimension L); nxt = ell(x^n mod C). The k leading zeros are ell(x^i) = 0 for i < k; since k < L the classes
x^0, ..., x^{k-1} are independent in F_q[x]/(C), so V_C := {ell : ell(x^i) = 0, i < k} has dimension L - k.

## 2. The character sum over V_C (proved)
lambda.c + nxt = sum_{i=k}^{n-1} c_i ell(x^i) + ell(x^n) = ell(G_c mod C), a linear functional of ell. Summing psi over the
linear space V_C gives |V_C| if ell -> ell(G_c mod C) vanishes on V_C, else 0; it vanishes iff G_c mod C lies in
span(x^i : i < k), i.e. iff deg(G_c mod C) < k. Hence

    A(C) := sum_{s satisfying C, k leading zeros} psi(-lambda.c - nxt) = q^{L-k} [deg(G_c mod C) < k].

## 3. Exact complexity by Moebius on the divisor lattice (proved for n >= 2L)
For length n >= 2L the minimal polynomial is unique and every annihilator of degree <= n - L_min is a multiple of it, so
"s satisfies C" = "the minimal polynomial of s divides C". With E(C) the sum over sequences of minimal polynomial exactly C,
A(C) = sum_{C' | C} E(C') and E(C) = sum_{D | C} mu(D) A(C/D). Summing over monic C of degree L:
F_L(c) = sum_{d >= 0} (sum_{deg D = d} mu(D)) N_{L-d}(c), N_j(c) := sum_{deg C = j} A(C) = q^{j-k} ND_j(c),
ND_j(c) := #{C monic of degree j : deg(G_c mod C) < k}. The Moebius sums over monic polynomials of degree d are 1, -q, 0, 0, ...
(1/zeta_A(u) = 1 - qu). Therefore

    F_L(c) = q^{L-k} [ ND_L(c) - ND_{L-1}(c) ].

(For L - 1 = k the space V_C is {0}, A(C) = 1 for all C and N_k = q^k, consistent with q^{k-k} ND_k = q^k since every
remainder modulo a degree-k polynomial has degree < k.)

Checks: closed.py, q = 2, 3, 5, n <= 9, 14 cases, every class and every L: 11406 checks, 0 mismatches. check.py (own
Berlekamp-Massey, sympy remainders, random classes): 16 cases, 0 mismatches.

## 4. What it says (derived)
ND_j(c) = #{C deg j : deg(G_c mod C) < k} is exactly the near-divisor form of the pair count D_j(c) of gap/h3 section 3
(G_c is in the class). So the closed form is F_L(c) = q^{L-k} (D_L(c) - D_{L-1}(c)), the partial-sum theorem of gap/h6
read backwards: the Fourier transform of the complexity-L class at c is the same near-divisor count. The "remainder bound"
is r = k exactly: deg(G_c mod C) < k, for every L, m, n. No smaller remainder bound appears anywhere in the derivation.

## 5. The factoring route (derived; factor_route.py)
#{C deg L : deg(G mod C) < k} = sum over the q^k polynomials R of degree < k of #{degree-L divisors of G - R}: q^k = h
factorisations in F_q[x] (polynomial time each, Berlekamp / Cantor-Zassenhaus), i.e. cost h * poly(n). The polynomials
G_c - R, deg R < k, are precisely the q^k elements of the window: the route enumerates the window and factors each element.
It is the sieve of the window, written as a divisor count. Table (factor_output.txt): ND by factoring equals ND by
enumeration of C in all 16 cases (q = 2, 3; n = 10..14); costs are milliseconds at these sizes; the count of factorisations is
h in every row, against q^L for the enumeration of C and q^m for the convolution.

## 6. Verdict
The sum F_L(c) can be evaluated without visiting the complexity class, but only by visiting the window: cost min(h, q^L, q^m)
up to poly(n), with h = q^k the window size. Self-duality is complete: pair counts, near-divisor counts, complexity-class
transforms and window factorisations are one quantity. No descent (the near-divisor count at degree L for the class of G_c
is the pair count of the same class c). Z translation: #{a : N mod a < h} = sum_{R < h} d(N - R) is the divisor-count sum
over the window, computed by factoring its h integers: the window sieve, in the weak form of divisor counting (d(N) is
equivalent to the exponent multiset, Shallit-Shamir 1985, not known equivalent to factoring).

What would have to break: a way to count the degree-L divisors of the h polynomials G_c - R jointly, without factoring each,
i.e. an exact count of #{(C, R) : deg C = L, deg R < k, C | G_c - R} with cost in log of h. In F_q[t] this is the count of
degree-L polynomials C with G_c mod C of degree < k; the map C -> G_c mod C is the reduction map, and the question is the size
of its fibre over the "small" remainders: a lattice-point count in the F_q[t] setting with no order, where the Z hull has no
analogue (gap/h3 section 5).

Labels: 1 classical; 2-3 proved (length condition n >= 2L used); 4-5 derived and checked; 6 derived.
Classical: Massey's functional representation, Moebius inversion in F_q[x], the hyperbola/near-divisor form, Berlekamp
factoring. Ours (no prior-art search): the identification F_L = q^{L-k}(ND_L - ND_{L-1}) with the remainder bound r = k,
its proof by the functional representation, and the factoring-route table.
