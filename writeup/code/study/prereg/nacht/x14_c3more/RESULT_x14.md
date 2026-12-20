# X14 result (2026-12-17 20:46 UTC)

Order checked: RULES_x14.md 18:06:30 (sha256 OK); PRED_x.json registered 18:39:00, 19:20:25, 20:12:32 (sha256 OK);
data files written 18:53:07, 19:43:43, 20:45:53. Gate sum R exact to 3e-16 at every x.

| x | kappa | c measured | M_const | M_B | M_ab | M_c0 |
|---|---|---|---|---|---|---|
| 340000000 | 0.31874 | 3.179 +- 0.391 | +0.46 s | +2.30 s | +1.48 s | +0.50 s |
| 430000000 | 0.31222 | 2.935 +- 0.408 | -0.16 s | +1.67 s | +0.86 s | -0.12 s |
| 536870912 | 0.31272 | 2.377 +- 0.402 | -1.55 s | +0.37 s | -0.48 s | -1.50 s |

PRIMARY (n = 3): chi2 M_const 2.63, M_B 8.19, M_ab 3.15, M_c0 2.53; none rejected (limit 11.34).
* M_const vs M_B: dchi2 +5.56 -> M_const WINS.
* M_const vs M_ab: dchi2 +0.53 -> UNDECIDED.
* weighted c = 2.836 +- 0.231.

JOINT (n = 7, X5 part known beforehand): chi2 M_const 7.24, M_B 11.76, M_ab 4.13, M_c0 6.78; none rejected (18.48).
* M_const vs M_B: dchi2 +4.52 -> M_const WINS.
* M_const vs M_ab: dchi2 -3.11 -> UNDECIDED (M_ab slightly lower).
* weighted c = 2.743 +- 0.136 (3 lies 1.9 sigma above; this summary has no verdict weight).

Reading: the pure decay c = B/log x (c going to 0) loses in both the blind and the joint test. A constant of order 3
survives. Between exactly 3 and a constant plus a slow 1/log x term the data do not decide; the per-x noise floor
(sigma_dev 0.0045) and the memory ceiling of the theory engine (x <= 2^29 at 1.3 GB) are the limits.
