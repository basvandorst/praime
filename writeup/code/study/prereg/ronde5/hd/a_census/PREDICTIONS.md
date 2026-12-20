# Agent A (a_census): registration before computing (2026-12-16)

Tests the frozen rules HD1-HD4 of ../PREREG.md on prime moduli P of degree e = 13, 14, 15, 16 over F2[t].
No L-function, zero or pair of degree >= 13 has been computed before this file was frozen.

## Characters computed

chi_j(f) = exp(2 pi i j log_g(f mod P) / N), N = 2^e - 1, g a primitive element of F2[t]/P (the smallest
integer-coded polynomial that is primitive). m = N / gcd(j, N). Classes:
* lift: m > 1 divides 2^k - 1 for a proper divisor k of e (minimal k recorded);
* minus1: not a lift, and 2^a = -1 mod m for some a;
* other: everything else.

Complex conjugation (j <-> N - j) conjugates every coefficient exactly, so the zeros are conjugated and
every pair keeps its rationality and denominator. I compute one representative per conjugate pair
(j < N/2) in every degree and report counts of representatives; character counts are exactly twice these.

* e = 13: all 630 primes, all j = 1..4095 (2,579,850 representatives = all 8190 nontrivial characters).
* e = 14 (1161 primes): every lift (m = 3: 1 rep, m = 127: 63 reps per prime), every minus1 character
  (m = 43: 21 reps, m = 129: 42 reps per prime), random sample of others.
* e = 15 (2182 primes): every lift (m = 7: 3 reps, m = 31: 15 reps per prime); no minus1 characters exist
  (2 has odd order mod every divisor of 2^15 - 1); random sample of others.
* e = 16 (4080 primes): every lift (all m | 255: 127 reps per prime); minus1 non-lift characters are exactly
  m = 257 (128 reps per prime, 522,240 in all): computed in full if time allows, otherwise at least one
  representative per (P, 257) Galois orbit (all order-257 characters on one P are Galois conjugate), reported
  as such; random sample of others.
* Random sample of "other" characters: 25,000 distinct (P, j) representatives per degree 14, 15, 16. RNG
  splitmix64, seed 20261216: prime index = r % nprimes, j = 1 + r % (N - 1), rejected unless class other,
  then j := min(j, N - j), duplicates redrawn.

## Method

Coefficients c_k = sum over r of cnt[k][r] * exp(2 pi i j'' r / L), with exact integer counts
cnt[k][r] = #{f : deg f = k, log f = r mod L}, L = lcm of the orders needed on that prime (L = N for
generic characters), angles in long double. L(u) = (1 - u) Q(u); |L(1)| is checked to be ~0; roots of Q
(degree e - 2) by Durand-Kerner + Newton polish in long double, as in n_galois/kn.c.
* Weil check: every root of Q has |u| = 1/sqrt 2 to 1e-9 (relative); failures counted.
* Spot check: for a few characters per degree, coefficients recomputed independently (chi(f) from f^(N/m)
  compared with a table of g^((N/m) r), no log table), agreement to 1e-12.
* Pairs: phi = (arg rho_j - arg rho_k)/(2 pi) mod 1, rho = 1/u. min(phi, 1 - phi) < 1e-7: double zero,
  counted separately. Otherwise continued fraction (q <= 1000, stopped when remainder < 1e-15).
* Registered test (as in PREREG): |phi - p/q| < 1e-13 in long double.
* Known false-positive rate of that test: about 6e-8 per pair. Expected chance hits: e = 13 about 8.6
  (141.9M pairs); e = 14 lifts 0.3, e = 15 lifts 0.2, e = 16 lifts 2.9, e = 16 m = 257 2.9, samples ~0.1 each.
  Therefore every pair with long-double error < 1e-10 is re-polished by Newton in __float128 from
  __float128 coefficients (same exact counts, cosq/sinq). Confirmed rational: quad error < 1e-25 with the
  same p/q. Spurious: quad error > 1e-20. Anything in between is reported as unresolved.
* Galois check: on one P all characters of one order m are Galois conjugate, so the number of confirmed
  rational pairs and their denominator multiset must be identical across a (P, m) orbit; violations counted.

## Verdicts I will state

* HD1: PASS iff zero confirmed rational pairs in degree 13. I also report the literal count of pairs
  passing the registered 1e-13 test and whether each is isolated (not repeated across its Galois orbit).
  If literal hits exist but none confirm, I report "PASS (confirmed); literal test has N chance hits".
* HD2: PASS iff no confirmed rational pair occurs for a character of class other (sample) in each of
  degrees 14, 15, 16.
* HD3: PASS iff every confirmed denominator q of a lift satisfies q | 2 m (e/k), all three degrees.
* HD4: PASS iff in each of degrees 14, 15, 16 at least 10 percent of lifted representatives have a
  confirmed rational pair.
Reported per (e, m, k, class): representatives computed, with rational pair (confirmed / literal),
denominators seen, double zeros, Weil failures. Minus1 characters: same table, no verdict beyond HD2.
