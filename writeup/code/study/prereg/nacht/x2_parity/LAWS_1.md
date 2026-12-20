# X2 LAWS_1 (registered 2026-12-17, before any of the tests below is run)

Notation as in THEOREM.md (to be written; same as W10b proof.txt). q = 2^r, lambda = Liouville on F_q[t],
chi = (-1)^Tr_{F_q/F_2}. L monic of degree d, L' = A^2, a = deg A, R(t) = Res_x(A(x), L(x) - t) (deg R = a).
eps(F) := lambda(F(L)) lambda(F)^d for F monic coprime to R. THEOREM: eps(F) = chi(k b0 + b1 s(F) + ell(F'/F mod R^2/rad R)).
"TB" (totally biased): eps(F) = c^deg F for all F coprime to R, some c in {+-1}.
Training data already seen: train_census_3_9.txt, train_census_10.txt, check_T12_q2.txt, smoke.txt (THEOREM checks).

## LAW A (exact vanishing of character sums), q = 2. Seed 2026121711.
40 L: d uniform in {6, 7, 8, 9}, l_0..l_{d-1} uniform, rejected if L' = 0 or a > 4.
For k = 1..12: S(k) = sum over monic F of degree k with gcd(F, R) = 1 of eps(F); N(k) = number of such F.
Derivation: (F mod R^2, s(F)) is equidistributed over monic F of degree k >= 2a + 1 (k >= 2a if only F mod R^2 matters),
and eps is a character of these data; a nontrivial character sums to 0.
A1. Every L satisfies exactly one of: (i) TB: S(k) = c^k N(k) for all k = 1..12; (ii) S(k) = 0 for all k with
    k0 <= k <= 12, where k0 = 2a + 1, and k0 = 2a when d is odd or 4a + 2 > d (then b1 = 0 by the corollary).
    PASS iff 40/40 L satisfy (i) or (ii). Exact (no tolerance).
A2. d odd, L not TB: T(k) = sum_{deg F = k, gcd(F,R)=1} lambda(F(L)) has generating function Z_R(u^2) / E(u), where
    E(u) = sum_{j <= 2a} S(j) u^j (polynomial; S(j) = 0 beyond 2a by A1) and Z_R(u) = prod_{P|R}(1 - u^deg P) / (1 - 2u).
    Predict T(k) for k = 1..12 from S(0..2a) and the factorisation degrees of R only. PASS iff exact equality for all
    such L and all k.

## LAW B (irreducibility of P(L) conditional on the law), q = 2. No randomness for d = 5, 7; seed 2026121712 for d = 11.
L: all monic L of degree 5 and 7 with l_0 = l_{d-1} = 0 (8 and 32 polynomials), plus 30 random such L of degree 11.
Excluded in advance (cyclic or dihedral monodromy, where the d-cycle density differs): L = x^d; L = x^7 + x^5 + x and
L = x^11 + x^9 + x^5 + x^3 + x (Dickson D_d(x, 1) in characteristic 2); any L equal to x^d + c is also x^d.
Prediction lambda(P(L)) per P from the law fitted on irreducible P of degree <= 10 (modulus R^2/rad R, no s(F) since d
is odd). For m in {12, 13}: N_pred = #{P irreducible of degree m, gcd(P, R) = 1, predicted lambda(P(L)) = -1},
N_irr = #{P irreducible of degree m: P(L) irreducible}. c_L = d N_irr / N_pred (cells with N_pred >= 100).
Derivation: P(L) irreducible iff Frob_P acts on the d roots of L(x) = alpha as a d-cycle; d-cycles are even (d odd) so
they lie in the predicted -1 half; for geometric monodromy A_d or S_d (and PSL(3,2), C_d x| C_(d-1)/2, AGL(1, d)) the
d-cycle share of the relevant coset is 2/d times the predicted -1 share, so c = 2 exactly in the limit (naive density 1/d).
B1. No P with predicted lambda = +1 has P(L) irreducible, and predicted lambda = actual lambda for every tested P.
    Exact. PASS iff 0 exceptions.
B2. Pooled per d and m: c_pool = d sum N_irr / sum N_pred. Prediction 2. Tolerance 3 SE + 0.05, SE = d sqrt(sum N_pred
    p(1-p)) / sum N_pred with p = 2/d (binomial), 0.05 = declared finite-m Chebotarev allowance (about 3 * 2^(-m/2)).
    PASS iff all (d, m) pools within tolerance.
B3. Per cell: |c_L - 2| <= 3.5 SE_L + 0.10 in at least 90 percent of cells with N_pred >= 100.

## LAW C (census of totally biased L), q = 2, exhaustive over monic L with l_0 = 0, d = 11, 12, 13.
TB decided exactly: eps constant on all monic F of degree 2a + 1 coprime to R (equidistribution), and eps = +1 on all
such F of degree 2a + 2 (consistency, c^(2a+2) = 1).
C1. Sufficient criterion (every critical point tame: e_c = ord_c(L - L(c)) odd, and d odd or 4a + 2 > d) => TB.
    Necessary criterion (some critical value with exactly one wild critical point above it, of e = 2) => not TB.
    PASS iff 0 exceptions to either implication at d = 11, 12, 13.
C2. d = 4a + 2 => not TB (b1 = 1/l_(2a+1)^2 != 0). Test: all 512 L of degree 14 with l_0 = 0 and a = 3
    (l_7 = 1, l_9 = l_11 = l_13 = 0). PASS iff none is TB.
C3. Count (empirical extrapolation of TB(d) = ((d+1)/2) 2^((d-3)/2), fitted on d = 3, 5, 7, 9: 2, 6, 16, 40):
    TB(11) = 96, TB(13) = 224. PASS iff exact, per degree.
C4. d = 12: no count prediction (even-degree counts 4, 12, 40, 124 at d = 4..10 have no pattern I trust); reported only.

## LAW D (value of b1 when d = 4a + 2), q = 4 and 8.
Derivation (THEOREM.md, Cor. 4): the d/2 = 2a + 1 closest-root pairs each contribute t / l_(2a+1)^2 to the leading term
of Berlekamp's B(t) = beta(L(x) - t); the count is odd, so b1 = l_(2a+1)^(-2).
Test (seed 2026121713): q = 4: 12 random monic L with d = 6, a = 1 (l_3 != 0, l_5 = 0) and 6 with d = 10, a = 2
(l_5 != 0, l_7 = l_9 = 0); q = 8: 8 random monic L with d = 6, a = 1. Fit eps on irreducible P (degree <= 3 for q = 4,
<= 2 plus 40 random of degree 3 for q = 8), features (k mod 2, bits of s(F), bits of F'/F mod R^2/rad R).
D1. The fitted s-functional equals s -> Tr(s / l_(2a+1)^2) on the F_2-basis of F_q, with 0 training inconsistencies
    and the s-coordinates determined. PASS iff all 26 L.

## LAW E (odd q analogue), q in {3, 5}. Seed 2026121714.
D(t) = disc_x(L(x) - t), D1 = product of the monic irreducible factors of D with odd multiplicity,
epsilon = eta((-1)^(d(d-1)/2 + d e) lc(L')^d), e = deg L', eta = quadratic character of F_q.
E1. For F monic with gcd(F, D) = 1: lambda(F(L)) = lambda(F)^d epsilon^(deg F) (F / D1), where (F / D1) is the Jacobi
    symbol prod_{pi | D1} eta(Res(pi, F)). Depends on F only through deg F, lambda(F) and F mod D1.
    Test: per q, 30 random monic L, d uniform in 3..9 (including multiples of p), rejected if L' = 0; 20 random monic F
    each, deg uniform 1..6, coprime to D. PASS iff 0 mismatches.
