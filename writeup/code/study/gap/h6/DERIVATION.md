# Depth-d core of the F_q[t] window parity: Fourier dual, Berlekamp-Massey form, partial-sum theorem (fork gapH6, loops 250-253)

Setting (as gap/h3): monic f of degree n over F_q, class c = (f_{n-1}, ..., f_{n-m}), window size h = q^k, k = n - m,
core pair counts D_j(c) = #{(a, b) monic, deg a = j, deg b = n - j, class(ab) = c} for k < j < m, depth d = min(j - k, m - j).
psi(x) = exp(2 pi i x / q). Lambda in F_q^m is indexed like c: lambda = (lambda_{n-1}, ..., lambda_{n-m}); the padded
sequence is s_i = lambda_i for n - m <= i <= n - 1 and s_i = 0 for 0 <= i < k (length n).

## 1. Fourier dual (proved; fourier_check.py: 10 cases q = 3, 5, n <= 9, every class, 0 failures)

D_j(c) = q^{-m} sum_lambda psi(-lambda.c) sum_{a, b} psi(lambda.top_m(ab)). Since top_m(ab)_i = sum_{r+s=i} a_r b_s,
lambda.top_m(ab) = sum_s b_s (sum_r s_{r+s} a_r) with b_{n-j} = 1. Summing the free b_s (s < n - j) gives q^{n-j} times the
indicator that a annihilates the padded sequence (sum_r s_{r+s} a_r = 0 for all s < n - j), times the leftover character
psi(sum_{r<j} s_{n-j+r} a_r). Hence

    D_j(c) = q^{k-j} sum_lambda psi(-lambda.c) S_j(lambda),   S_j(lambda) = sum_{a monic deg j annihilating s} psi(ell(a)),
    ell(a) = sum_{r<j} s_{n-j+r} a_r = -(the next term s_n that the recurrence a would produce).

(The brief's u = (a+b)/2, v = (a-b)/2 Gauss-sum route is not needed: the bilinear form summed over b is already linear in a.)

## 2. Berlekamp-Massey closed form of the dual (derived; bm_form.py + verify.py (a): 0 mismatches over all lambda in 10 cases)

Let L = L(lambda) be the linear complexity of the padded sequence and nxt its unique continuation. Then

    S_j(lambda) = q^{j-L} psi(-nxt)   if L <= j <= n - L,     S_j(lambda) = 0 otherwise.

Reason: the monic annihilators of degree j of a length-n sequence of complexity L form an affine space of dimension j - L
when L <= j <= n - L (classical), on which the predicted next term is constant (unique continuation), so the character is
constant; for j > n - L the continuation is not unique and the character sums to zero; for j < L there is no annihilator.
Nonzero lambda has L >= k + 1 (k leading zeros).

## 3. Partial-sum theorem (derived from 1-2; verify.py (b): 0 mismatches, 10 cases, every core j, every class; check.py independent)

    D_j(c) = q^k [ 1 + sum_{L=k+1}^{min(j, n-j)} q^{-L} F_L(c) ],      F_L(c) = sum_{lambda in C_L} psi(-lambda.c - nxt(lambda)),

C_L = padded sequences of complexity exactly L. F_L does not depend on j: the core vector (D_j)_j is the vector of partial sums
of (q^{k-L} F_L)_L, and F_L(c) = q^{L-k} (D_L(c) - D_{L-1}(c)) for L <= n/2 (symmetry D_j = D_{n-j}). The depth-d count carries
exactly d numbers F_{k+1}(c), ..., F_{k+d}(c) beyond the uniform value h.

## 4. Sizes and the variance law (derived; verify.py (c): sizes and Parseval exact in all 10 cases)

|C_L| = (q - 1) q^{2L-k-1} for k < L <= n/2 (the recurrence of a monic C of degree L with k zero initial values leaves q - 1
free initial values... counted with the lower-complexity exclusion; checked exactly). F_L is the Fourier transform at
(c, 1) of the indicator of the extended class {(s, nxt)} (length n + 1), so mean_c |F_L(c)|^2 = |C_L| (Parseval, exact).
The F_L for different L are orthogonal in the mean, hence

    Var_c D_j(c) = q^{2k} sum_{L=k+1}^{k+d} q^{-2L} |C_L| = d (q - 1) q^{k-1} = h (1 - 1/q) d,

the variance law of gap/h3 section 4, now derived: one quadratic unit per complexity level.

## 5. Dependence on c (computed; profile_test.py)

D_j(c) depends on every coordinate c_1..c_m, and is NOT a function of the linear-complexity profile of c (top-first or
reversed), nor of its final complexity: ambiguous groups in all 16 cases. So "Euclid on c" (Berlekamp-Massey applied to the
class itself) does not determine the count. Distinct values of D_j: depth 1: 2-8; depth 2: 9-35; depth 3: 23 (q = 3, n = 10).

## 6. Self-duality and cost (derived)

F_L(c) = sum over complexity-L sequences of a character = (by the same Fourier step read backwards) a sum over monic C of
degree L of |V_C| [c orthogonal to V_C] minus lower-complexity corrections, and c orthogonal to V_C is exactly the near-divisor
condition deg(g' mod C) < k for the extended class: the Fourier transform of a complexity class is a near-divisor count of
degree L. The pair counts, the near-divisor counts and the complexity-class Fourier transforms are one object seen three ways;
no one of them is cheaper than the others. Direct costs: |C_{k+d}| = (q - 1) q^{k+2d-1} = h q^{2d-1} (q - 1) terms for F_{k+d}
(worse than the near-divisor enumeration h q^d), q^m for the full convolution.

Euclid twin: over Z the Stern-Brocot walk is Euclid on the slopes p/a and SUMS the shell count using convexity; in F_q[t]
Euclid (Berlekamp-Massey) on the dual variable lambda only CLASSIFIES the spectrum into complexity classes, and the count is
the Fourier transform of those classes at c, which is the count itself. Same algorithm, different role: classification, not
summation. No q^{m/3}-type cost follows.

Labels: section 1 proved; 2-4 derived and checked exhaustively on the listed cases (not proved for all n); 5 computed; 6 derived.
Classical: Fourier analysis on F_q^m, linear complexity and the dimension of annihilator spaces (Massey 1969), Hankel-rank /
complexity class counts (Daykin 1960, Gustavson 1976), Parseval, Stern-Brocot. Ours (no prior-art search): the dual character
sum with the next-term twist, the partial-sum theorem, the derivation of the variance law, the profile refutation.
