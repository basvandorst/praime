# gapH40: the disc average of r^(-2/3) f0(P_r), our side of the Balog–Deshouillers comparison

Registered 12:28:22 UTC (PREDICTION.txt, sha 2596095d…) before any hull was computed.

f0(P_r) = vertices of conv(Z^2 ∩ {x^2+y^2 <= r^2}); exact integer arithmetic on S = 16 r^2;
f0 = 2 len(upper hull) − 2[y_max(x_max) = 0]. A first version undercounted non-integer radii by 2
(shared-endpoint assumption); the scipy check caught it; after the fix 5/5 radii agree with
scipy.spatial.ConvexHull on all column-extreme lattice points.

| R | radii | kind | mean of r^(-2/3) f0 | sd | se | hull changes between consecutive radii |
|---|---|---|---|---|---|---|
| 2000 | 801 (r = R + j/4) | real | 3.4456 | 0.140 | 0.0049 | 94.5 % |
| 5000 | 801 | real | 3.4513 | 0.117 | 0.0041 | 96.9 % |
| 10000 | 801 | real | 3.4493 | 0.097 | 0.0034 | 97.8 % |
| 10000 | 201 (r integer) | int | 3.4376 | 0.100 | 0.0070 | 94.5 % |
| 10000 | 801 (r^2 integer, step 5) | sqrt | 3.4488 | 0.093 | 0.0033 | 96.3 % |
| 20000 | 801 | real | 3.4499 | 0.079 | 0.0028 | 98.3 % |
| 50000 | 401 | real | 3.4510 | 0.059 | 0.0030 | 99.8 % |

Registered clauses: P1 (all R >= 5000 in [3.35, 3.55]) pass; P2 (sd decreasing in R) pass
(0.140, 0.117, 0.097, 0.079, 0.059; sd·R^(1/3) ≈ 2.0–2.2, i.e. fluctuations of f0 of order
sqrt(f0)); P3 (integer vs real radii within 1 % at 10000: 3.4376 vs 3.4493, 0.34 %) pass;
P4 (sqrt parametrisation within 1 %: 3.4488 vs 3.4493) pass; P5 (scipy, 0 mismatches) pass. 5/5.

No drift: weighted fit mean = a + b ln R gives b = 0.0011 ± 0.0015. Weighted mean over R >= 5000:
c_∞ = 3.4503 ± 0.0016 (standard error from the spread across radii; neighbouring radii are not
fully independent, so the true error bar is somewhat larger, say ± 0.005).
Model: 2π·0.549 = 3.449 (exact-phase); the independent-phase variant 2π·0.5395 = 3.390 is excluded
(12 standard errors below the data). This is the number to set against Balog–Deshouillers' constant.

Files: PREDICTION.txt, PREDICTION.sha, disc_avg.py, check_scipy.py, res_*.json, fit_output.txt, REPORT.md.
