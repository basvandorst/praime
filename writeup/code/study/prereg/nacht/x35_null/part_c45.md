### Cycles 4, 5, 7, 7b, 8: the window at the origin has less bilinear energy than a typical window
The comparison is exact and needs no HL engine: one deterministic sieve (a_l = 0 for all odd l <= z0, no thinning,
constant weight), its window [1, x], against the same sieve with random residues (= random translates). Statistic:
sum_h (E - L_W)^2 with L_W built from the realisation's own residues mod the primes of W (X34's definition of the
linear part; null35c.c, gated against direct O(N^2) sums at W = 2, 210, 2310).

Cycle 5 (PRED_x35_5 registered 17:36:32, verdict 17:58:39). I had seen the deficit at W = 2 in the cycle 2 data and
suspected it of being a linear effect (at W = 2 the "bilinear" part still holds the linear modes of the characters
mod q > 2, which the origin halves), so I predicted TYPICAL at W = 210, 2310: at least six of the seven cases with
3.55 <= u <= 4.3 inside the middle 90 percent of their translates. The prediction FAILED and the registered
alternative, ORIGIN DEFICIT, holds: 7 of 7 in the lowest 5 percent at both W. P5b (registered 17:51:30 on the four
cases not yet seen: rank 0 and ratio in [0.80, 0.90] at W = 2310): PASS, 0.865, 0.872, 0.866, 0.831.

x     z0   u     n    | W = 2: ratio  rank  L-ratio | W = 210: ratio  rank | W = 2310: ratio  z      rank  L-ratio | Q_2310/D   deficit (pct of D)   translate sd
2^18  19   4.24  200  |  0.871    9      0.9 |  0.832    1 |  0.806   -2.52    0      0.9 |  0.136     +0.026              0.010
2^18  31   3.63  200  |  0.833    0      3.2 |  0.876    0 |  0.868   -3.59    0      1.1 |  0.794     +0.104              0.029
2^18  47   3.24  200  |  1.490  200     65.3 |  0.850    0 |  0.838   -5.92    0     15.9 |  2.252     +0.364              0.061
2^18  61   3.04  200  |  1.692  200     81.2 |  0.841    0 |  0.822   -7.90    0     21.6 |  3.486     +0.621              0.079
2^18  101  2.70  200  |  1.409  200     50.2 |  0.860    0 |  0.866   -6.28    0     15.7 |  6.702     +0.900              0.143
2^20  31   4.04  100  |  0.936    3     11.2 |  0.898    0 |  0.882   -4.03    0      2.6 |  0.356     +0.042              0.010
2^20  41   3.73  100  |  0.878    0      5.3 |  0.895    0 |  0.873   -4.75    0      1.7 |  0.731     +0.093              0.020
2^20  47   3.60  100  |  0.900    0      7.9 |  0.871    0 |  0.859   -6.71    0      2.5 |  1.213     +0.171              0.025
2^20  61   3.37  100  |  1.903  100    102.7 |  0.874    0 |  0.865   -7.28    0     29.4 |  2.032     +0.274              0.038
2^20  101  3.00  100  |  5.177  100    424.7 |  0.897    0 |  0.872   -8.23    0    128.0 |  4.418     +0.566              0.069
2^22  47   3.96  60   |  1.271   60     58.6 |  0.872    0 |  0.866   -8.32    0     15.1 |  0.606     +0.081              0.010
2^22  71   3.58  60   |  0.905    0     15.5 |  0.823    0 |  0.831  -11.49    0      4.7 |  1.499     +0.253              0.022
(ratio = pinned/translate mean of sum (E - L_W)^2; rank = number of translates below the pinned sieve; L-ratio =
the same ratio for the linear energy sum L_W^2; deficit = -(pinned - mean) in percent of the sieve's D.)

* At W = 2310 the origin window has 0.81 to 0.88 of the bilinear energy of an average translate in all twelve cases
  (mean 0.854) and less than every one of its 60 to 200 translates, z = -2.5 to -11.5.
* The fraction does not move with z0 (19 to 101), x (2^18 to 2^22) or u (2.7 to 4.2), and it is blind to the
  linear energy: the L-ratio runs from 0.9 to 128 while the bilinear ratio stays at 0.86.
* At W = 2 the deficit is visible only while the linear energy is near normal (ratio 0.83 to 0.94) and is buried
  under an excess (1.3 to 5.2) once the pinned sieve's density mismatch blows the linear modes up. That is the
  W-dependence X34 found for the primes: r(W = 2) = +0.06, r(W >= 210) = -0.60.
* In units of the sieve's own D the deficit grows with z0 like the bilinear energy itself: 0.03, 0.10, 0.36, 0.62,
  0.90 percent at 2^18 (z0 = 19 .. 101), 0.04 to 0.57 at 2^20, 0.08 and 0.25 at 2^22.

Cycle 4 (PRED_x35_4, registered 17:33:45, the same comparison with the W = 2 statistic on fresh z0): NOT RUN for lack
of time, and superseded by cycle 5. From the three of its seven P4a cases that cycles 2 and 5 contain: 2^22/47 fails
(ratio 1.27, above every translate), 2^20/41 and 2^22/71 pass (0.878 and 0.905, rank 0). No verdict.
