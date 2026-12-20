# X24 registered prediction R-A (pure arithmetic, no prime data, no sieving)

Registered 2026-12-18 by agent X24 before running the test. Not a test on prime counts.

## Claim
For a modulus Q let S_Q be the singular series without the primes dividing Q, u3(0,x,y) = S_Q(0,x,y) - S_Q(0,x) - S_Q(0,y) - S_Q(x,y) + 2 (the connected 3-point function, = S_{Q,0} of a 3-set), and
U_{w1,w2}(H) = sum over 0 < t1 < t2, t1 = w1, t2 = w2 (mod Q) of u3(0,t1,t2) exp(-t2/H).
Conjecture (identified numerically on Q = 1, 2, 4 before this registration): U_{0,0}(H) = A_Q log^2 H + O(log H) with
A_Q = (3/8) theta_Q^2, theta_Q = prod_{p | Q} (1 - 1/p),
equivalently R_3(h) ~ (3/8) h log^2 h for the full singular series (Q = 1); and the log^2 coefficient of every other class pair is much smaller.

## Test protocol (fixed now)
Program src/u3sum.c (unchanged) with N = 10000, fit by src/fit_u3.py (unchanged): least squares of U(H) on (log^2 H, log H, 1, 1/H) at H in {15, 20, 30, 40, 60, 80, 100, 130, 160, 200, 240, N/37}.

## PASS/FAIL rules
* R-A1: Q = 3: fitted A_{0,0} within 4 percent of 1/6 = 0.16667, i.e. in [0.1600, 0.1733].
* R-A2: Q = 5: fitted A_{0,0} within 4 percent of 0.24, i.e. in [0.2304, 0.2496].
* R-A3: Q = 6: fitted A_{0,0} within 6 percent of 1/24 = 0.041667, i.e. in [0.03917, 0.04417].
* R-A4 (secondary): for Q = 3 and Q = 5, every class pair other than (0,0) has |A| < 0.35 A_{0,0}.
The claim passes if R-A1, R-A2 and R-A3 pass.
