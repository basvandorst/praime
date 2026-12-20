# PRED_x33_3b: sharper prediction for (5,9), added while the run is in progress

Written 2026-12-18 about 14:03 UTC. The (5,9) job started 13:59:57 and has printed nothing yet (val_5_9.txt has
0 bytes; fqi prints only at the end). PRED_x33_3 (window [-1.0, +0.2]) stays as registered; this is a second,
narrower statement with its own verdict.

Found on development data after the failure of cycle 2, with u = N I^2/HL4 (the Poisson variance of the pair
counts in c units): at q = 5 the ratio r_K/u alternates in sign and shrinks like 5^(-n/2):
(-1)^n 5^(n/2) r_K/u = 0.06 (n = 4, block sd 0.7), 2.04, 2.57, 2.56, 2.72 (n = 5, 6, 7, 8).
So r_K(5, n) = P (-1)^n 5^(-n/2) u with P = 2.6 +- 0.3: a term of zero type that dies out, no steady part.

Prediction P3b: with u(5,9) about 74 (= 0.91 n^2), r_K(5,9) = -2.6 x 74 / 1397.5 = -0.14;
window r_K(5,9) in [-0.35, +0.05] (P between 2.0 and 3.1, plus twice the block noise 0.1 seen at n = 7, 8).
PASS if inside, FAIL otherwise. A steady part as at q = 3 (r_K/u = -0.027) would give r_K = -2.0 - 0.14.
