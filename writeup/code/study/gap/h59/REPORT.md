# gapH59 report (loops 507–511), 16:22 UTC

Full text: PROOF.md. Code: primes_vs_ints.py; data pvi_100000000.json, pvi_1000000000.json, run_1e8.log, run_1e9.log.

## Numerics ($\mu = 0.6925\,Y^{1/3}\cdot 0.09\ln Y$; 300 samples each)

| $Y_0$ | set | range of $Y$ | $V$ mean | $V$ sd | mean $V/\mu$ | sd $V/\mu$ | off $\pm5$ % | off $\pm10$ % |
|---|---|---|---|---|---|---|---|---|
| $10^8$ | 300 consecutive primes | $[10^8, 10^8 + 5319]$ | 535.2 | 13.6 | 1.004 | 0.026 | 5.7 % | 0 |
| $10^8$ | 300 random reals, same range | | 535.4 | 12.6 | 1.005 | 0.024 | 2.7 % | 0 |
| $10^8$ | 300 consecutive integers from $Y_0$ | $[10^8, 10^8 + 299]$ | 519.3 | 7.6 | 0.974 | 0.014 | 1.3 % | 0 |
| $10^9$ | 300 consecutive primes | $[10^9, 10^9 + 6093]$ | 1293.2 | 22.3 | 1.001 | 0.017 | 0 | 0 |
| $10^9$ | 300 random reals, same range | | 1292.0 | 21.8 | 1.000 | 0.017 | 0 | 0 |
| $10^9$ | 300 consecutive integers from $Y_0$ | $[10^9, 10^9 + 299]$ | 1246.3 | 5.6 | 0.965 | 0.004 | 0 | 0 |

Primes and reals over the same range agree in mean and sd within noise; the prime mean is on the law to $0.4$ % and $0.1$ %. The "300 consecutive integers" row is **not an average**: 300 consecutive $Y$ span one to three blocks of the Theorem-L scale $Y^{1/3}/4 = 116$ resp. $250$, so it is a frozen sample (small sd, mean $3$ % off), the same artefact as section 66's consecutive-$Y$ data; it is kept as a check of Theorem L, not of the mean.

Block constancy (integer $Y$, 150 random $Y$, $\Delta = \lfloor Y_0^{1/3}/4\rceil$): $\max|V(Y + \Delta) - V(Y)|/\bar V = 0.073$ at $10^8$ ($\Delta = 116$, sd $\Delta V = 11.7$) and $0.055$ at $10^9$ ($\Delta = 250$, sd $19.9$), falling with $Y$ as Theorem L$_{\rm hyp}$ predicts.
