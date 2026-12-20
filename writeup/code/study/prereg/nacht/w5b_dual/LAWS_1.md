# W5b dual primes: LAWS_1 (registered 2026-12-17, before any test-range computation)

Object: bit string b of length L (top bit 1), N = sum b_i 2^i, f = sum b_i t^i in F2[t], deg f = k = L-1.
Dual prime: N prime in Z and f irreducible over F2.
S = 2^(L-1) strings, P = #primes of length L, I = #irreducibles of degree k (Moebius), D = #dual primes.
R(L) = D*S/(P*I) (R = 1 means independence of the raw notions).

Local model (computed exhaustively in the same run, uses no primality / irreducibility information):
Z-rough = N odd and coprime to all odd primes q <= 127; F-rough = b0 = 1, odd weight, and f coprime to all
irreducible g of degree <= 7. SZ = sum over Z-rough N of 1/ln N; SF = #F-rough; SB = sum over strings both rough of 1/ln N.
R_loc(L) = S*SB/(SZ*SF). Per cell / per class predictions use c_Z = P/SZ, c_F = I/SF:
pred D(cell) = c_Z c_F SB(cell), pred P(cell) = c_Z SZ(cell), pred I(cell) = c_F SF(cell).
sigma_L = R/sqrt(D) (Poisson; conservative: training cells show under-dispersion, Hooley-type).

Training: L <= 28 exhaustive (train/, train2/). Test: L = 29..34.
Test computation plan (fixed now): exhaustive, no sampling.
  L = 29, 30: `dual3 fullfast L` (every candidate tested for irreducibility, every N sieved).
  L = 31..34: `dual3 primes L` (every N sieved; irreducibility tested for every prime N of odd weight;
  I from the Moebius formula; I-cell clauses only at 29, 30).
Verdicts computed by evaluate.py (sha256 below), unchanged after registration.

## Laws

A1 (conditional independence, global). For each L in 29..34: |R_meas - R_loc| <= 3 sigma_L + 0.002
   (0.002 = spread of R_loc over sieve truncations q<=31..127, deg<=5..7 at L = 27, 28).
A1agg. D-weighted mean of (R_meas/R_loc - 1) over 29..34 within +-(3/sqrt(sum D) + 0.001).
A2 (pairwise-product formula, numbers fixed now by pairdp.c with q <= 127, deg g <= 7):
   R_pair = 2 * prod_{q,g} r(q,g), r = P(q!|N, g!|f)/(P(q!|N)P(g!|f)) over strings of length L (exact DP).
   R_pair(29..34) = 2.022480, 2.063933, 2.007174, 2.041675, 2.017110, 2.027104.
   Clause: |R_meas - R_pair| <= 3 sigma_L + 0.003 for each L.
A3 (ordering, from the closed-form leading terms): R(30) > R(29), R(30) > R(31), R(32) > R(31), R(32) > R(33),
   R(34) > R(33), R(33) > R(31); and R(L) > 2 for every L in 29..34.
A4 (conditional independence given Hamming weight W, L = 29, 30): pred D_W = P_W I_W SB_W/(SZ_W SF_W);
   chi2 over cells with pred >= 20 <= n + 3 sqrt(2n).
A5 (cell-level local model, 24 pairs (q, g) listed in dual2.c, every L in 29..34): chi2 of D cells (and P cells;
   I cells at 29, 30), cells with pred >= 20, <= n + 4 sqrt(2n). Pairs include (N mod 7, f mod t^3+t+1),
   (N mod 7, f mod t^3+t^2+1) and the "same bit string" pairs (g(2), g) for every dual prime g < 110.
A6s (shared-period pairs are raw-dependent): among dual primes, the raw independence chi2 of
   (N mod q, f mod g) exceeds dof + 10 sqrt(2 dof) for (7, t^2+t+1), (31, t^4+t^3+t^2+t+1), (73, t^6+t^3+1),
   (127, t^3+t+1), (127, t^3+t^2+1) at every L in 29..34 (q | 2^m - 1 and g | t^m - 1 with m = 3, 5, 9, 7, 7).
   (A nonshared counterpart "raw-independent unless shared period" was dropped: it failed on training for
   (97, t^6+t^5+1) at L = 26, 27 and (37, t^5+t^2+1) at L = 27; lesson 2.)
A7 (cross divisibility): among primes N, #{g | f} vs c_Z * SZ(g | f) for the 38 g of degree 2..7: chi2 <= n + 4 sqrt(2n)
   and max|z| <= 4 at every L; among irreducibles (L = 29, 30) #{q | N} vs c_F SF(q | N) for the 30 q: same.
A8 (twins (M, M+2)). (i) exact: no pair with M = 1 mod 4 has both members dual (at every L in 29..34);
   (ii) L = 29, 30: #dual twin pairs with M = 3 mod 4 = TDF * TI/TIF within 3 sqrt(pred)
   (TDF = twin prime pairs with both strings F-rough, TI/TIF = rate of both-irreducible among F-rough consecutive pairs).
A9 (exact): no dual palindrome of even length (L = 30, 32, 34).
M1 (exact math, checked by DP, not data): r(3, t+1) = 1 + (sqrt3/2)^(L-2) for even L and 1 for odd L, up to 2^-(L-4);
   verified for L = 29..60 with pairdp-type DP.

Candidates considered on training: 14 (A1..A9, M1, nonshared dichotomy [dropped], palindrome ratio [too noisy,
not registered], twin-ratio constant [not registered], Stickelberger/disc-mod-8 link [no test designed]).
Registered: 10 laws, clauses as above.
