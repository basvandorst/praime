# gapH22 report (fork, loops 317-318; 11:44-11:48 UTC)

Registered 4/6 (PREDICTION.txt sha 53c2b2c3 at 11:46:27 before the runs; pilot of 3 windows declared):
P1 alpha(1e12) = 0.150 in [0.13, 0.20] PASS; P2 alpha(1e14) = 0.136 PASS; P3 ratio 5.28 in [4.5, 8] PASS;
P4 ratio 5.55 not in [6, 11] FAIL (constant); P5 0/50 mismatches PASS; P6 window/two-full = 0.31, 0.29 not in [0.4, 1.2] FAIL (window cheaper by 3.3x even at theta = 1/2).
Second check (sympy primerange, 14 windows h <= 63096): 0 mismatches.

| x | theta | h | mean ops (5 p) | ops/(x^(1/3) h^(1/6)) | primes in window (first p) |
|---|---|---|---|---|---|
| 1e12 | 0.1 | 16 | 2.83e6 | 178 | 1 |
| 1e12 | 0.2 | 251 | 4.56e6 | 182 | 6 |
| 1e12 | 0.3 | 3981 | 7.65e6 | 192 | 153 |
| 1e12 | 0.4 | 63096 | 1.03e7 | 164 | 2293 |
| 1e12 | 0.5 | 1e6 | 1.49e7 | 149 | 35386 |
| 1e14 | 0.1 | 25 | 2.09e7 | 263 | 1 |
| 1e14 | 0.2 | 631 | 2.99e7 | 220 | 19 |
| 1e14 | 0.3 | 15849 | 5.29e7 | 228 | 490 |
| 1e14 | 0.4 | 398107 | 7.79e7 | 196 | 12356 |
| 1e14 | 0.5 | 1e7 | 1.16e8 | 170 | 304675 |
Two full parities (parity.c pi at p and p+h): 4.98e7 at 1e12, 4.24e8 at 1e14.
Wall time: 0.03 s per window at 1e12 (h = 1e6), 0.23 s at 1e14 (h = 1e7).
