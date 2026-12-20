# PRED_x33_3: q = 5, n = 9: no drift of r_K at q = 5

Written 2026-12-18 about 13:55 UTC, after cycle 2 failed ((3,13): r_K = -3.213, my window [-3.06, -2.26]).
(5,9) has never been computed (X31 stopped at (5,8)).

Why this point: cycle 1 tested "no drift where no prime of norm 3 exists" only at n = 3, 4, 5. At q = 5 the
development data n = 4 .. 8 are r_K = +0.041, -0.852, +0.697, -0.415, +0.255 (block sd 0.47, 0.11, 0.21, 0.08,
0.13): odd n negative, even n positive, no trend; the regression leaves a drift of -0.05 +- 0.13 per ln N, so a
drift like the one at q = 3 (now -0.31 per ln N with the n = 13 point, i.e. -0.5 per unit of n at q = 5) is
excluded only at about 2.5 sd. (5,9) lengthens the lever arm.

Prediction (law A, no drift): r_K(5,9) lies with the other odd-n values: r_K in [-1.0, +0.2].
Alternative (drift as at q = 3 added to the odd-n level): r_K about -1.4 (from n = 7) to -2.1 (from the mean
level at n = 6); below -1.2 in any case.
Gates: |gateK|, |gateH| < 1e-9, T3tot = T3fft, sumA - I^2 = 0.
PASS = gates and -1.0 <= r_K <= +0.2. FAIL otherwise. Reported in addition: c_tot, lam_tw_ex, lam_diag.

Run: fqi.c (validated against the reference at (5,6) and four other points), after the long set of cycle 1 has
finished; one process, nice 10, ulimit -v 700000; estimated 15 to 20 minutes. If it has not finished at 14:50 UTC
it is stopped by its timeout and the cycle is reported NOT RUN.
