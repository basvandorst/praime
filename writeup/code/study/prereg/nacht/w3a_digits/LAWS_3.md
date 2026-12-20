# W3a digits of primes in F2[t]: registered laws, round 3 (low Hamming weight)

Registered 2026-12-17 ~01:17 UTC. Training: sparse_train.txt (n = 12..33, weights 5, 7, 9, exhaustive).
No data for n >= 34 has been computed.

Code hashes (sha256):
- sparse.c aaecdb36d72a2b8d30f6b1b424288b869962cb754bd300b4ca30fd298f611ac8 (enumerates every f = t^n + ... + 1 of
  weight w; squarefree test gcd(f, f'); number of distinct factors r = n - rank(Q - I) (Berlekamp); irreducible iff
  r = 1; mu = (-1)^r. Validated: irreducible counts equal the full sieve for n = 18..28, mu sums equal the mu
  arrays for n = 18, 20, 22)
- zfit.py 17b4b7354c541ceb251bdbd94eaec29b3a95bc65491f1f348c261bb2ee380a6b
- eval_laws3.py 4b1b2b2c13b080fcdcffa386d20e28da068d46fe913ac3fc47ea1ff9214c892c
- sparse_train.txt 31ef565bafd3e6a1341034efc89a0db683720f673ae868eca4adab38eb942c23

Test: `for n in 34..40, w in 5 7 9: ./sparse n w >> sparse_test.txt` (ulimit -v 700000, nice 10), then
`python3 eval_laws3.py sparse_test.txt 34 40`.

## Definitions

For weight w (odd) and degree n: E(n,w) = N * C_B(w)/|B_n| (baseline B_n as in LAWS_1: f_0 = 1, odd weight,
squares removed), beta(n,w) = I(n,w)/E(n,w) - 1 (relative excess of irreducibles of weight w),
sigma_b = sqrt(2/E) (pair model). m(n,w) = mean of mu over the squarefree f of degree n, weight w, f_0 = 1,
sigma_m = sqrt(2/#squarefree).

## Laws

Z1 (prime bias by weight = minus Moebius mean by weight). Heuristic: by Stickelberger the sign of mu of a squarefree
f is (-1)^n times a function of disc mod 8 of its 0/1 lift; irreducibles all carry mu = -1, so if a weight class is
biased towards mu = +1 it is short of primes in proportion: P(irr | w) ~ (1 - m)/ (1/2 * 2), beta = -m to first order.
For the 21 cells n = 34..40, w = 5, 7, 9: |beta + m| > 3 sqrt(sigma_b^2 + sigma_m^2) in at most 1 cell, and the mean of
((beta + m)/sigma)^2 <= 2. Training n = 19..33 (45 cells): 0 cells beyond 3 sigma, mean square 0.52.

Z2 (period 8 in the Moebius mean of weight-5 polynomials). sign m(n,5) = +, -, (small), +, -, +, (small), - for
n = 0, 1, 2, 3, 4, 5, 6, 7 mod 8, with |m(n,5)| >= 0.08 in the six signed classes and |m(n,5)| <= 0.1 at n = 2, 6 mod 8.
Z2b: beta(n,5) has the opposite sign in the six signed classes. Training n = 19..33: all 15 hold.
Prediction for n = 34..40: m(34) small, m(35) > 0, m(36) < 0, m(37) > 0, m(38) small, m(39) < 0, m(40) > 0
(so primes of weight 5 are short at 35, 37, 40 and in excess at 36, 39).

Z3 (same period for weight 7). sign m(n,7) follows the Z2 pattern in the six signed classes (any size).
Training n = 19..33: 12/12.

Overlap note: W2b (sparse primes) studies trinomials and pentanomials individually by exponent classes mod 8
(Swan-type rules). Z1 is the digit-level link between the prime count and the Moebius mean per weight class.
