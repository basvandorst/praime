# D(x) mod 4 below x^(1/3)? (fork gapH14, loops 281-282, 25 Dec 2026, 11:01-11:03 UTC)

Notation: D(x) = sum_{n<=x} d(n), N = floor(sqrt x), S(x) = sum_{a<=N} floor(x/a), D = 2S - N^2.
So D mod 4 <-> S mod 2 (given N). All identities below checked by rec.py and check.py (0 failures).

## 1. The 2-adic recursion (proved)

Split pairs (a, b) with ab <= x by parity.
- D(x) = D_o(x) + D(x/2), D_o(y) = #{a odd, ab <= y}.
- D_o(y) = D_oo(y) + D_o(y/2), D_oo(y) = #{a, b odd, ab <= y}.
- Hence D(x) = D_oo(x) + 2 D_o(x/2) + D(x/4)   (exact; checked x <= 3000).
- D_oo(y) is symmetric in (a, b): D_oo(y) = 2 #{a < b odd, ab <= y} + #{odd squares <= y}, so
  D_oo(y) ≡ ceil(N(y)/2) (mod 2)  (the odd twin of D(y) ≡ N(y)).
- Therefore D_o(y) mod 2 = sum_k ceil(N(y/2^k)/2) mod 2: trivial, O(log y).
- D(x) mod 4 = [2 S_oo(x) + ceil(N/2) + 2 D_o(x/2) + D(x/4)] mod 4, with
  S_oo(x) = #{a < b, both odd, ab <= x} = sum_{a odd <= N} (floor((x/a + 1)/2) - (a+1)/2).
  Checked against direct D(x) mod 4 for all x <= 20000 and 200 random x <= 1e6: 0 failures.

What remains at each level is S_oo mod 2: a floor sum over odd a of floor((x + a)/(2a)), a convex
decreasing function of a, i.e. a hull object of cost x^(1/3) (Sladkey). The recursion kills only the
diagonal (the symmetric part); the a < b part keeps its full hull. Total cost of the recursion
sum_k (x/4^k)^(1/3) = x^(1/3)/(1 - 4^(-1/3)) ≈ 2.7 x^(1/3): same exponent, larger constant.
Splitting further by a mod 4, mod 8 (the 2-adic face) repeats the pattern: each class pair
(a ≡ r, b ≡ s) leaves an a < b count of the same hull type. No exponent gain. (computed/derived)

## 2. Dedekind-type reciprocity (not pursued beyond a remark)

sum_{a <= A} floor(x/a) has no known exact reciprocity in (x, A) other than the hull walk itself
(Euclid on the slopes), which is x^(1/3). Dedekind reciprocity applies to sum over a of ((ka/x)),
a different sum. Not derived further.

## 3. Numerical structure of S(x) mod 2, x <= 1e6 (tests_s.py)

- Mean 0.5014; D mod 4 frequencies 0.248, 0.250, 0.251, 0.250.
- Correlations with N mod 2, x mod 2, x mod 4, x mod 8, d(x) mod 2, d(x) mod 4, "odd part a square",
  floor(sqrt(x/2)) mod 2: all |corr| <= 0.003. Means by x mod 8 all 0.500-0.502.
- Autocorrelation: lag 1 +0.705, lag 2 +0.473, lag 4 +0.192, lag 8 +0.023, lag 16 -0.002, lags 100,
  1000 within +-0.001. Mean run length 6.78 (random: 2).
- Walk sum (-1)^S(x) up to X: -4, +14, +1012, -2860 for X = 1e3..1e6; divided by sqrt X: -0.13,
  +0.14, +3.2, -2.9, consistent with a random walk whose steps are correlated over ~7 terms
  (variance factor (1+rho)/(1-rho) ≈ 5.8, sd ≈ 2.4 sqrt X). No long-range structure found.

The short-range structure is exactly the local step (proved):
  S(x+1) - S(x) = (d(x+1) - [x+1 square]) / 2 + (2N+1)[x+1 square]... reduced mod 2:
  S flips at x+1 iff d(x+1) ≡ 2 (mod 4) (non-square) or d(x+1) ≡ 3 (mod 4) (square).
  d(n) ≡ 2 (mod 4) iff n = q^e m^2 with q prime, q not dividing m, e ≡ 1 (mod 4)
  (checked n <= 20000, 0 failures); density 0.1471 up to 1e6 = 1/6.78 = the flip rate.

## 4. Consequence for the window law (proved identity; cost unchanged)

The m = 1 term of the window parity is #{a < b : ab in (p, p+h]} mod 2 =
  #{n in W non-square : d(n) ≡ 2 mod 4} + #{n in W square : d(n) ≡ 3 mod 4}  (mod 2)
(check.py, 300 windows, 0 failures). Primes are the case e = 1, m = 1 of q^e m^2. So the leading
term of the window parity is the parity of the number of "q^e m^2 with e ≡ 1 mod 4" in the window,
a local arithmetic statement; computing it without the candidates still needs D(p+h) - D(p) mod 4,
and nothing above lowers that below the hull's x^(1/3). The x^(1/3) h^(1/6) law is unchanged.

Classical: Dirichlet hyperbola, D(x) ≡ floor(sqrt x) mod 2, d(n) mod 4 structure (elementary).
Ours (no prior-art search): the mod-4 recursion with the odd diagonal law, the window restatement,
the structure tests. Nothing here beats x^(1/3).
