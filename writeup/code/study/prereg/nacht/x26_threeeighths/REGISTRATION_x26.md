# X26 registered prediction R26 (pure arithmetic, no prime data, no sieving)

Registered 2026-12-18 by agent X26, before any run with N > 10000. Not a test on prime counts.

## Object
Same as REGISTRATION_x24.md: S_Q = singular series without the primes dividing Q, u3(0,x,y) = S_Q(0,x,y) - S_Q(0,x) - S_Q(0,y) - S_Q(x,y) + 2,
U_{w1,w2}(H) = sum over 0 < t1 < t2, t1 = w1, t2 = w2 (mod Q) of u3(0,t1,t2) exp(-t2/H),
fitted as A log^2 H + B log H + C + D/H.

## Prediction (from THEORY_x26.md, frequency-space derivation, done before this registration)
* A_{0,0} = (3/8) theta_Q^2 (ordered-triple constant 9/4 theta_Q^2).
* A_{w1,w2} = 0 for every class pair other than (0,0), for every Q (odd Q included). Reason: every log^2 contribution in the derivation comes from coincidences at the origin of the (t1,t2) lattice (the three lines t1 = 0, t2 = 0, t1 = t2 and their intersection); with frequencies coprime to Q these survive in a class sum only if (0,0) lies in the class, i.e. w1 = w2 = 0.
* Consequence for d1 (X24): no change for q = 5 off the diagonal.

## Protocol (fixed now)
* Data: x24 src/u3sum (unchanged binary, sha256 below) run as `u3sum Q N` under nice -n 19, ulimit -v 500000.
* Fit: fit_x26.py (sha256 below): least squares on (log^2 H, log H, 1, 1/H) at 12 geometric H from 30 to N/37.
* Primary run: Q = 5, N = 40000 (H up to 1081). Secondary runs, if time allows, in this order: Q = 1, N = 40000; Q = 5, N = 100000 (H up to 2703).
* Disclosed before registration: the same fit script on X24's existing N = 10000 files gives Q = 5: A_00 = 0.214, max off-class |A| = 0.215 (class (3,1)); Q = 1: A = 0.363; Q = 3: A_00 = 0.167. So at H <= 270 the fit is unstable for Q = 5.

## PASS/FAIL rules
* R26-1 (primary, the R-A4 question): Q = 5, N = 40000: every class pair other than (0,0) has |A| < 0.084 (= 0.35 x 0.24, X24's R-A4 threshold with the predicted A_00).
* R26-2 (primary): Q = 5, N = 40000: max off-class |A| is smaller than at N = 10000 with the same fit design (0.215).
* R26-3 (secondary): Q = 5, N = 40000: A_00 within 6 percent of 0.24, i.e. in [0.2256, 0.2544].
* R26-4 (secondary): Q = 1, N = 40000: A within 4 percent of 0.375, i.e. in [0.3600, 0.3900].
* R26-5 (secondary): Q = 5, N = 100000: every off-class |A| < 0.084 and A_00 in [0.2256, 0.2544].

Verdict on the R-A4 question: off-class log^2 = 0 is supported if R26-1 and R26-2 pass; contradicted if R26-1 fails with the off-class values not decreasing (R26-2 fails); otherwise inconclusive.
