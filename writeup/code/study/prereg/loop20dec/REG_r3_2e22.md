# Registration: class ratio r3 at x = 2^22 (20 Dec 2026, 22:3x UTC, before any computation at 2^22)

Pipeline: hclass3.py-style residual E_W(h) (Lambda weights, W = 2310 class conditioning, singular-series tail from 13),
r3 = v(3|h)/v(3 not| h) with v = sum over even h in the class of (E - mean_class E)^2 / sum D, D = R2(h), h <= x/2.
Observed so far (x = 2^16, 2^18, 2^20; not blind): origin r3 = 0.913, 0.870, 0.865; far windows 0.94-0.99 (24 far windows at 2^20: mean 0.941, sd 0.045);
profile k = 0, 1/8, 1/4, 1/2, 1 monotone at 2^18 (0.870, 0.889, 0.894, 0.903, 0.919) and non-decreasing at 2^20.

Predictions for x = 2^22 (windows [k x + 1, (k+1) x]):
P1. r3(origin) < 0.90.
P2. r3(origin) < r3(k) for every k in {1/8, 1/4, 1/2, 1} (four comparisons).
P3. r3(origin) is below all six far windows y0 in {2^27, 2^29, 2^31, 10^9, 3*10^9, 5*10^9} (nested windows share nothing with these).
P4. r5(origin) < 0.95 and r7(origin) < 0.97, and both below the mean of the six far windows.
Pass rule: P1, P2 (at least 3 of 4), P3 (at least 5 of 6), P4 (both) all hold -> the class fingerprint of the origin is confirmed blind at a new scale.
