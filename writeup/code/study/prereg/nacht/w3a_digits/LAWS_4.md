# W3a digits of primes in F2[t]: registered laws, round 4 (refined weight link, long range)

Registered 2026-12-17 ~01:30 UTC, after the LAWS_3 verdicts (n = 34..40 is now training).
Training: sparse2_train.txt (n = 19..40, w = 5, 7, 9). No data for n >= 41 has been computed.

Code hashes (sha256):
- sparse2.c f426744eda8ea9deb889ec8623b45a091a2c219da217546fbb931d6534842653 (sparse.c plus a count of the weight-w
  polynomials with no irreducible factor of degree 2..4; checked by brute force at n = 20, w = 5)
- zfit2.py 6bf6d6d35f4ccce7ad59d5920cbcb9f486a6454068d707e2e4e6ba548b9f0452
- eval_laws4.py a01182081f029a2a491930e3f28e44356747542e9a99f1add672c626b4de1805
- sparse2_train.txt 1328d7ee22d6bf9d565a343046df846506603540bfed582c2a8b47392d85e2f7

Test: `./sparse2 n w` for n = 41..60, w = 5, 7 and n = 41..44, w = 9 (44 cells) into sparse2_test.txt (ulimit -v 700000,
nice 10), then `python3 eval_laws4.py sparse2_test.txt 41 60 41 44`.

## Why a round 4

LAWS_3 Z1 (beta = -m) failed: 2 of 21 cells beyond 3 sigma, mean square 4.26, and the misses were systematic:
beta(n,9) + m(n,9) = -0.004 at every n = 35..40. The weighted slope of beta on m was -0.99 (test) and -0.94 (training),
so the proportionality held; the offset is the local small-prime structure of a weight class: a sparse coefficient
string changes the chance of divisibility by t^2+t+1, the cubics and the quartics.

## Laws

W1 (refined link). lambda(n,w) = (share of weight-w polynomials with f_0 = 1 and no irreducible factor of degree 2..4)
/ prod over those 6 primes (1 - 2^-deg) - 1 (pure sieve quantity, no primes of degree n used).
Prediction beta_pred = (1 + lambda)(1 - m) - 1, with m the Moebius mean of the class as in LAWS_3.
Over the 44 test cells: |beta - beta_pred| > 3 sigma (sigma = sqrt(2/E + 2/#squarefree)) in at most 1 cell, and the
mean of ((beta - beta_pred)/sigma)^2 <= 1.5. Training n = 19..40 (66 cells): 0 cells beyond 3 sigma (worst -2.6),
mean square 0.62 (0.52 for the unrefined link at n <= 33; 1.29 at n = 34..40, which was the LAWS_3 test range).

W2 (period 8, long range). For n = 41..60: in the classes n = 0, 1, 3, 4, 5, 7 mod 8 the sign s = +, -, +, -, +, -
satisfies s m(n,5) >= 0.08, s beta(n,5) < 0, s m(n,7) > 0, s beta(n,7) < 0; in the classes 2, 6 mod 8: |m(n,5)| <= 0.1.
(65 predictions.) Training n = 19..40: no violation.
