# RESULT rung E dual (loops 214-216, fork gapE2), 25 Dec 2026, 09:11-09:32 UTC

Registered: PREDICTION.txt sha 43aa0714..., 09:14:02 UTC (seen before: (11,8) at three fractions).

Model A, F_2[t], random Q, LP with F >= 0, f* = threshold fraction of coefficients (count pinned below 1 on all targets):

| (n, m) | window h | N | rho | f* | f*/rho | run |
| (10,10) | 1 | 1024 | 0.105 | 0.30 | 2.9 | reduced, no Weil box |
| (11,10) | 2 | 1024 | 0.184 | 0.40 | 2.2 | reduced, no Weil box |
| (11,9)  | 4 | 512  | 0.367 | 0.60 | 1.6 | reduced, no Weil box, 4 targets |
| (11,8)  | 8 | 256  | 0.617 | 0.80 | 1.3 | as registered (Weil box) and without: same |
Transition sharp: one grid step below f* the width is 2.5-4.4 counts, at f* it is 0.000.
Not run (LP too slow at N = 2048, and (13,10) timed out at 170 s): (13,11), (13,10), (11,11).

Deviations from the registration: Weil box dropped for N >= 512 (the boxed LP did not finish (11,9) in 600 s);
grid bisection instead of a full sweep; C5 tested on (11,8) instead of (11,9).

Clauses on the configs run: C1 4/4, C2 4/4, C3 holds on (11,10) <= (11,9) <= (11,8), C4 1/1, C5 pass (on (11,8)),
C6 20/20 (and proved: the data are the pair sums). 4 of 7 configs run.

The thresholds sit on the Donoho-Tanner weak threshold for non-negative vectors (rho_W(0.3) ~ 0.36, (0.4) ~ 0.43,
(0.6) ~ 0.6, (0.8) ~ 0.77 give rho = 0.108, 0.17, 0.36, 0.62): the prime class function behaves as a generic sparse
non-negative vector. Coefficients needed = about 1.3-2.9 times the number of non-empty classes.

Model B toy (cyc.py): low-pass data on Z/128 at 1e6, 1e6+1000, 1e9: J* = P = 8, 12, 9 exactly; with support on
2-, 3-, 7-rough integers J* = P-1, P-2, P-2..3.

check.py: Psi_11 by class vs enumeration: max diff 0; (11,8) threshold re-solved with interior point, other seed:
0/3 at f = 0.7, 3/3 at f = 0.8; C6 20/20.
