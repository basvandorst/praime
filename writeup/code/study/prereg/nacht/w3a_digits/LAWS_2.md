# W3a digits of primes in F2[t]: registered laws, round 2

Registered 2026-12-17 01:10 UTC, after the LAWS_1 verdicts (n = 25..30 and 32 are now training data).
No data for n = 31 or n = 33 exists or has been computed.

Code hashes (sha256):
- big.c 59da6cd22d8cabfdcd85c77361cae4a9143ea606d40fb093b62f71b99414397c (bit sieve over f_0 = 1, validated
  against the byte sieve at n = 12, 13, 20, 21, 24 and against hist_test at n = 30)
- dirichlet.py 9d5724fa50f042b7b767baed3d5e7153bed9793bc32494b6c18c1285fdcf9185 (characters mod t^K)
- dirm.py e36adf04c335bf9b909d311bae6c28e40f94512422bb78ade874565c7683fe46 (characters mod squarefree M)
- pred2.py d16915b27c2cd33b08014c7a55fd0c0d58720c52e86291621f88442b52fe3d33
- eval_laws2.py aaf59d29d925c9cd385cb466e686a2309a1d3f3d0877592d19dfd332c3d98c7b
- pred_laws2.json 7ca56c930be13fa989c5fed8dfe289698e667d6d330db913f217730b952bef94 (the exact predictions)

Test commands: `ulimit -v 700000; nice -n 10 ./big 31 > big_31.txt; nice -n 10 ./big 33 > big_33.txt;
python3 eval_laws2.py pred_laws2.json big_31.txt big_33.txt`

## Exact laws (predictions computed from L-functions of polynomials of degree < 10, no prime of degree > 9 used)

X1 (low digits). For n = 31, 33 the number of irreducibles of degree n in each of the 512 classes of
(f_1, ..., f_9) equals the value in pred_laws2.json, computed from the 511 nontrivial Dirichlet characters mod t^10
(discrete log by the Artin-Hasse decomposition 1 + tF2[[t]] = prod over odd m of (1 + t^m)^(Z_2)), their
L-polynomials (degree <= 9) and Moebius inversion over the divisors of n. Exact integer equality, all classes.
Validated on n = 9..24 (0 mismatches, rounding error < 2e-12). Digits 1..3 are exactly periodic in n (all zeros
of the characters mod t^4 are sqrt 2 times roots of unity of order 4, 8, 24); digit 4 is not (irrational zeros
for all 8 characters in its support).

X2 (digit parity in residue classes of positions). For k = 3, 5, 7, 9 the parity vector
(sum of f_j over j = r mod k, r = 0..k-1) is f mod (t^k + 1). For n = 31, 33 the number of irreducibles with each
parity vector equals pred_laws2.json (characters mod t^k + 1: k = 5 contains the quartic prime t^4+t^3+t^2+t+1 of
the golden law, k = 7 the two cubics, k = 9 = (t+1)(t^2+t+1)(t^6+t^3+1)). Exact, all patterns.
Consequences already visible in the training range (identity, not tested here): for k = 3 the three allowed patterns
are equidistributed up to Moebius terms (no nontrivial zero); for k = 5 the normalised dispersion
15 n^2/2^n sum (count - N/15)^2 pulses at 5 | n (n = 10..40: 52, 33, 43, 41, 48, 49, 42 at the pulses, 16..29
otherwise): the golden law of ronde5/n_galois written in digits.

## Statistical laws

Y2 (single-digit variance law, theory version). z_i = (c_i - N/2)/sqrt(N/4) for 2 <= i <= floor(n/2), odd n.
Explicit formula + independent uniform phases of the i - 1 nontrivial zeros of the characters mod t^(i+1) that
see digit i give E z_i^2 = (i - 1)/n (independent sampling would give 1). Pooled over n = 31, 33:
sum z_i^2 / sum (i - 1)/n in [0.4, 2.2]. Training odd n = 13..29: pooled 1.098, per n 0.46..2.57.
(LAWS_1 L3 used i/n; the odd-n profile 0.077/0.191/0.447/0.373 against (i-1)/n = 0.077/0.204/0.328/0.420
favours i - 1. At even n the middle digit is extra large: see below.)

Y3 (the rigidity of LAWS_1 R1 was a small-n effect). Y3a: the R1 statistic (mid-weight chi2/dof, weights
9..n-6, cells >= 20) pooled over n = 31, 33 is >= 1.0 (training 25..30: 1.86; but 16..24: 0.54, and n = 21, 23
alone: 0.97, so this clause would fail on part of the training range: it claims the large-n regime).
Y3b: the b11 histogram chi2/dof pooled over n = 31, 33 >= 1.2 (training 1.71, 1.99).

## Post hoc observation recorded here (not tested in this round)

At even n = 2m the middle digit f_m is the constant term of f mod (t^m + 1) minus f_0, so its count is governed by the
characters mod t^m + 1. Middle-digit z: n = 20 (m = 10, t^10+1 = (t^5+1)^2 contains the quartic prime, 5 | n): +1.82;
n = 30 (m = 15, t^15+1 contains all three quartic primes, 5 | n): +3.06 (delta = +9141, 8.4 x 2^(n/2)/n); other even n
<= 32 small except n = 14 (+2.11, m = 7: the two cubics).
