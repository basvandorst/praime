# Round HD: results (2026-12-16)

Registrations: PREREG.md (21:49:41), a_census/PREDICTIONS.md (21:53:27), c_char3/PREDICTIONS.md (21:52:56) and
PREDICTIONS_2.md (21:56:28), b_theory/PREDICTIONS.md (22:05:16). All hashes check. Note: agent A's first output
file is dated 22:05:11, five seconds before B registered; B reports never reading a_census.

## PREREG verdicts (agent A, F2, prime moduli of degree 13-16)

| rule | verdict |
|---|---|
| HD1 degree 13: no rational pair | literal FAIL (6 hits at error 4.6e-14: one coincidence repeated on 6 primes that are images under t -> t+1 and reversal); PASS after quad-precision confirmation, which was not part of the registered method |
| HD2 pairs only for lifts or -1 in <2> | PASS (0 in 25,000 random non-lifts per degree; 0 in about 600,000 "-1 in <2>" characters) |
| HD3 denominators divide 2m(e/k) | literal FAIL (one coincidence q = 747, repeated on 6 primes), PASS after quad confirmation. Also: my calibration was wrong, (12,7) has denominator 3 in the training data, and 3 does not divide 56 |
| HD4 at least 10 percent of lifts have a pair | FAIL: 0.004 / 0 / 0.095 percent in degrees 14 / 15 / 16 |

Pairs in degrees 13-16 occur only for m = 3 and m = 15 (lifts from F4, F16): (14,3) 3 of 1161 primes,
(16,3) 12 of 4080, (16,15) 120 of 4080; none for lifts from F8, F32, F256.

## Agent B's independent predictions against agent A's data

Every registered B prediction landed: degree 13 zero, degree 15 zero, (14,3) 0.26 percent in [0.2, 4],
(16,3) 0.29 in [0.1, 3], (16,5) 0 in [0, 3], (16,15) 2.94 in [1, 12], (16,17) 0 in [0, 1.5], higher lifts and
non-lifts zero, denominators inside the predicted sets, lift share 0.004 / 0 / 0.095 percent against predicted
about 0.02 / 0 / 0.15 percent. B's mechanism: for lifts of order m in {7, 15, 21} (fixed field of <2>
imaginary quadratic), a rational pair exists if and only if L has at least two Gauss-type zeros
(rho^w = zeta G / 2^c, G the subfield Gauss sum); exactly certified on every prime of degree <= 12.

## Agent C (F3, F5)

The F2 rules fail over F3 (C1, C3, C4 fail; C2 fails at e = 4). Revised law, held on F3 degree 8 and F5:
rational pairs occur only for lifts and for non-lift classes of index phi(m)/ord_m(q) = 2; "-1 in <q>" classes
are empty. A golden-law analogue exists over F3 at (4,20) (ratio zeta_5^(+-e), and zeta_3 on 6 primes).

## Combined picture

Rational zero relations are Gauss-sum phenomena: they need a quadratic imaginary field in the picture (index
2, or a lift whose subfield character's Gauss sum lives in Q(sqrt-7), Q(sqrt-15), Q(sqrt-5), Q(sqrt-11)), and
they become rare as the degree grows because two Gauss-type zeros must coincide in one L-function.
