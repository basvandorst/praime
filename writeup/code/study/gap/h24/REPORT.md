# gapH24 report (11:50 UTC) — optimal wheel for the x^(1/3) oracle

Registered PREDICTION.txt sha 39ed59f3 at 11:47:39 UTC, before the runs. 5/5.

| x | z | u | primes | wrong | mean gap | queries/prime | queries/gap | s_z | ops/prime | s/prime | prime fraction of candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e12 | 31 | 8.0 | 200 | 0 | 28.4 | 4.32 | 0.1517 | 0.1529 | 8.97e6 | 0.022 | 0.23 |
| 1e12 | 211 | 5.2 | 200 | 0 | 28.4 | 2.93 | 0.1030 | 0.1034 | 6.53e6 | 0.017 | 0.34 |
| 1e12 | 1000 | 4.0 | 200 | 0 | 28.4 | 2.34 | 0.0823 | 0.0810 | 5.41e6 | 0.014 | 0.43 |
| 1e12 | 10000 | 3.0 | 200 | 0 | 28.4 | 1.74 | 0.0610 | 0.0609 | 4.24e6 | 0.011 | 0.58 |
| 1e14 | 31 | 9.4 | 100 | 0 | 37.6 | 5.76 | 0.1533 | 0.1529 | 6.89e7 | 0.159 | 0.17 |
| 1e14 | 211 | 6.0 | 100 | 0 | 37.6 | 3.88 | 0.1032 | 0.1034 | 5.03e7 | 0.117 | 0.26 |
| 1e14 | 1000 | 4.7 | 100 | 0 | 37.6 | 2.92 | 0.0777 | 0.0810 | 3.99e7 | 0.092 | 0.34 |
| 1e14 | 10000 | 3.5 | 100 | 0 | 37.6 | 2.20 | 0.0585 | 0.0609 | 3.17e7 | 0.074 | 0.45 |

P1 queries/gap = s_z within 10 %: 8/8 (max deviation 4 %). P2 ops ratio z=1000/31: 0.603, 0.580 (band 0.47-0.71). P3 z=10000/31: 0.473, 0.460 (band 0.37-0.56). P4 0 wrong. P5 prime fraction 0.23 and 0.58 at 1e12 (bands 0.21-0.26, 0.50-0.65).
Second check: sympy chain reproduces both end primes; z-rough counts over the 1e12 run interval match s_z*(length) within 2 %.
