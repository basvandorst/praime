Cycles 7 and 7b (registered 17:54:35 and 18:01:50, verdicts 18:02:46 and 18:06:13): towards the primes, u -> 2.
Both registered predictions FAILED, in the direction announced as the risk in their own registrations.
* Cycle 7 (same statistic, z0 = 151 .. 509 at 2^18, 151 and 211 at 2^20): P7 fails, 1 of 4. Only 2^20/151 (u = 2.76) is
  still clean: ratio 0.847, below all 80 translates, deficit 1.10 +- 0.12 percent of D. In the others the pinned
  sieve's density mismatch (linear energy 200 to 650 times a translate's) leaves an excess in Q_W: ratios 1.03, 1.27,
  1.54, 1.23 at 2^18 (z0 = 151, 211, 307, 509), 0.99 at 2^20/211.
* Cycle 7b (every realisation normalised to mean 2 in its own window; null35d.c, gated): P7b fails, 4 of 6.

x     z0   u     n    | W = 2: ratio  rank  L-ratio | W = 210: ratio  rank | W = 2310: ratio  z      rank  L-ratio | Q_2310/D   deficit (pct of D)   translate sd
2^18  61   3.04  100  |  0.909    1     37.9 |  0.816    0 |  0.803   -8.44    0      4.9 |  3.487     +0.685              0.081
2^18  101  2.70  100  |  0.886    0     24.1 |  0.862    0 |  0.872   -5.59    0      3.3 |  6.714     +0.859              0.154
2^18  151  2.49  100  |  0.952    6     13.6 |  0.972    9 |  0.984   -0.82   18      2.3 | 10.123     +0.166              0.203
2^18  211  2.33  100  |  1.309  100     92.6 |  1.074  100 |  1.092   +4.81  100     11.4 | 13.099     -1.205              0.251
2^18  307  2.18  100  |  2.217  100    347.9 |  1.169  100 |  1.184  +10.07  100     40.6 | 16.449     -3.033              0.301
2^18  509  2.00  100  |  1.419  100    144.1 |  1.190  100 |  1.218  +12.02  100     18.1 | 21.293     -4.645              0.386
2^20  101  3.00  60   |  1.170   60    109.0 |  0.806    0 |  0.811  -11.08    0     14.6 |  4.418     +0.833              0.075
2^20  211  2.59  60   |  1.107   60     61.8 |  0.916    0 |  0.925   -5.12    0     10.1 |  9.796     +0.734              0.143
2^20  509  2.22  60   |  2.940   60    584.2 |  1.197   60 |  1.201  +14.17   60     76.6 | 17.456     -3.511              0.248
2^20  1021 2.00  60   |  2.378   60    438.8 |  1.518   60 |  1.552  +41.04   60     61.1 | 23.469    -12.945              0.315
  (self-normalised; columns as above.) The deficit holds down to u = 2.6 (0.80, 0.87 at 2^18/61, 101; 0.81, 0.93 at
  2^20/101, 211; 0.7 to 0.9 percent of D) and is gone at 2^18/151 (0.98, rank 18 of 100); below u = 2.4 the pinned
  sieve shows an EXCESS that grows to 4.6 and 12.9 percent of D at u = 2. The cause is visible in the L-ratio: the
  linear energy of the pinned sieve is 10 to 600 times a translate's even after normalisation, because the density
  of z0-rough numbers is not flat across the window (below z0^2 they are the primes), and that smooth profile is
  not in L_W. At u = 2 the pinned set is the primes with a constant weight; Lambda's log n is what removes this
  term in X34's pipeline. So the constant-weight sieve is a clean probe of the origin effect only for u >= 2.6.
* Useful by-product: the translate-mean bilinear energy sum Q_2310^2 at u = 2 is 21.3 percent of D at 2^18 and 23.5
  at 2^20; the HL value for the primes from X34's and X29's numbers, D(1+T3+T4) + 2.845 W1, is 20.7 and 23.6.

Cycle 8 (registered 18:09:07, verdict 18:12:13): the two fingerprints of X34's residual, asked of the origin
deficit (null35e.c, gated; self-normalised; 2^18/101, 2^20/101, 2^20/151; pooled). MIXED.
    deficit in percent of the D of the cell     B1      B2      B3      B4      3 not| h   3 | h    total
    pinned sieves, origin against translates    1.33    1.14    0.90    0.50    0.87       1.06     0.84 .. 1.08
    primes, true against HL (X34)               2.00    1.79    1.22    0.60    ratio 1.63 : 1      1.39
* P8a (band profile like the primes, B4/B1 < 0.7): PASS, 0.37 against the primes' 0.30. Relative to B1 the sieve
  has 1 : 0.86 : 0.67 : 0.37 and the primes 1 : 0.90 : 0.61 : 0.30; by case 0.21, 0.47, 0.33.
* P8b (class weight like the primes, ratio 3 not| h to 3 | h in [1.2, 2.2]): FAIL, 0.82 (0.80, 0.87, 0.79 by case)
  against the primes' 1.63. The sieve's deficit is close to a plain fraction of D in each class (slightly more for
  3 | h); the primes' residual leans the other way.
