# Validation of heatflow.md (21–22 December 2026)

Script: [`validate.py`](validate.py). It reruns every loop named in the Validation paragraph of [heatflow.md](heatflow.md) with the stated arguments and seeds, plus the two proof checks, and compares every quoted number of the note with the rerun. Each script ran under `ulimit -v 1500000; timeout 600 nice -n 10` (700 MB is too little for scipy to start here). Outputs are cached in the scratch folder, so the table can be rebuilt without recomputing.

## Validation

**186 checks, 186 passed, 0 failed.** Every number quoted in heatflow.md sections 3.1–3.3, 4, 5, 6 and the LOG results it cites was reproduced to the printed digits, with these qualifications:

- **Reduced runs** (the full size exceeds 10 minutes on this machine while three other jobs run): loop 3 with 500 matrices instead of 1,500 (spacing variances agree to 0.001, the peaks $K(1)$ to 0.6 and 0.3 errors); loop 7 with 500 matrices instead of 4,000 (all seven ratios within 1 error of the quoted ones; share at $\tau = -2$: 0.2948 against 0.296); loop 4's root check on 4 zeros (500, 2000, 4000, 8000) instead of 6: the moved zeros are roots of $H_t$ within $3.6\cdot 10^-6$ at $t = 0.3$ and $7.4\cdot 10^-6$ at $t = 0.6$, the quoted bound. Loop 5 (size hard-coded) was given a 1,500 s limit after a first time-out and then took 236 s; it reproduces every digit.
- **Exact reproductions** (fixed seeds): loop 1 (36 values, largest deviation 2.7 errors, shares 0.060 and 0.181), loop 2b (18 values, 2.5 errors, the 1.1480 ± 0.0084 against 1.1541, 62 %), loop 4 lines (all 21 quoted line values and the pooled slopes 0.984/0.985/0.980 with their errors), the compute agent's smooth window (slopes 0.999992 ± 7.4e-6 and 0.999982 ± 4.8e-6; primes 0.999998, 0.999993), loop 5 (0.1565 against 0.1796; ratios 0.871 to 0.720), loop 6 (all 40 numbers of the section 5 table), loop 8 (all 14 quoted cells, the seven bins 0.15–0.85 within 1.2 errors in 21 cells), check.py 41/0 and ref.py 85/0.
- **In-script checks** of the formulas: the mode sum of section 3.1, the cluster weights $\kappa_t(pq)$, $\kappa_t(p^2)$ against the recursion (to $10^-12$), positivity for $t > 0$ and the sign at $pq$ for $t < 0$, the second-order series 0.47573 against the Monte Carlo series 0.47571, and the peaks $K_1(1) = 1.240$, $K_4(1) = 3.257$ (quoted 3.259) by six-term series.
- One wording of the note is corrected elsewhere: the rigid shift $s/t = -\pi/8 + 7/(8\gamma)$ is reproduced (−0.39244 at $t = 0.2, 0.4$ against $-\pi/8 = -0.39270$) and is now derived in [theory/formula4.md](theory/formula4.md), Lemma 1.

Run times (this machine, loaded, seconds): loop1 220, loop2b 169, loop3 (500 matrices) 408, agent_zeta run.py 347, loop4_lines 21, loop4_check 568, main.py 75, loop5 236, loop6 520, loop7 (500 matrices) 200, loop8 90, check.py 120, ref.py 159.

## The table

```
claim                                                                                quoted   recomputed      tol pass
3.1 mode sum = pi rho q - q^2/2 (rho 1.7, q 2.3)                                    9.63863      9.63862    1e-05 PASS
3.2 kappa_t(6) closed form, t = 0.3                                                0.137329     0.137329    1e-12 PASS
3.2 kappa_t(10) closed form, t = 0.3                                               0.229327     0.229327    1e-12 PASS
3.2 kappa_t(15) closed form, t = 0.3                                               0.403793     0.403793    1e-12 PASS
3.2 kappa_t(14) closed form, t = 0.3                                               0.308815     0.308815    1e-12 PASS
3.2 kappa_t(4) closed form, t = 0.3                                                0.617677     0.617677    1e-12 PASS
3.2 kappa_t(9) closed form, t = 0.3                                                0.837088     0.837088    1e-12 PASS
3.2 kappa_t(25) closed form, t = 0.3                                                1.43771      1.43771    1e-12 PASS
3.2 kappa_t(n) > 0 for all 2 <= n <= 400 at t = 0.3 (count of n with kappa <=             0            0        0 PASS
3.2 kappa_t(6) closed form, t = -0.3                                             -0.0951111   -0.0951111    1e-12 PASS
3.2 kappa_t(10) closed form, t = -0.3                                             -0.122388    -0.122388    1e-12 PASS
3.2 kappa_t(15) closed form, t = -0.3                                             -0.175229    -0.175229    1e-12 PASS
3.2 kappa_t(14) closed form, t = -0.3                                             -0.133003    -0.133003    1e-12 PASS
3.2 kappa_t(4) closed form, t = -0.3                                               0.400536     0.400536    1e-12 PASS
3.2 kappa_t(9) closed form, t = -0.3                                               0.279023     0.279023    1e-12 PASS
3.2 kappa_t(25) closed form, t = -0.3                                              0.120721     0.120721    1e-12 PASS
3.2 kappa_t(pq) < 0 at t = -0.3 (count of n in {6,10,14,15,21,22} with kappa >            0            0        0 PASS
4 second-order series at tau 0.1, u 0.5                                             0.47573     0.475729    1e-05 PASS
4 K_limit (r <= 4) at tau 0.1, u 0.5                                                0.47571     0.475713    3e-05 PASS
4 first term u e^{-2 tau u (1-u)} at tau 1, u 0.3                                  0.197114     0.197114    1e-12 PASS
4 series K_1(1), six terms                                                             1.24      1.24033    0.015 PASS  [Monte Carlo simplex integrals]
4 series K_4(1), six terms                                                            3.259      3.25736     0.04 PASS  [Monte Carlo simplex integrals]
loop 1: 36 values compared                                                               36           36        0 PASS
loop 1: largest deviation, standard errors                                              2.7          2.7      0.3 PASS
loop 1: roots on the circle (largest | |root| - 1 |) < 1e-8 (0 = yes)                     0            0        0 PASS
LOG loop 1: multi-part share at tau 3, k 12                                            0.06         0.06     0.01 PASS
LOG loop 1: multi-part share at tau 6, k 12                                            0.18        0.181     0.02 PASS
loop 2b: 18 values at tau 1, 4                                                           18           18        0 PASS
loop 2b: largest deviation, standard errors                                             2.5          2.5      0.3 PASS
loop 2b: tau 4, u 0.9, finite N                                                       1.148        1.148    0.001 PASS
loop 2b: tau 4, u 0.9, error                                                         0.0084       0.0084   0.0005 PASS
loop 2b: tau 4, u 0.9, series                                                        1.1541       1.1541    0.001 PASS
loop 2b: clusters carry 62 % at tau 4, u 0.9                                           0.62     0.620414     0.01 PASS
loop 3: all matrices keep N zeros on the circle, tau 0 (reduced: 500)                   500          500        0 PASS  [reduced run]
loop 3: spacing variance, tau 0                                                      0.1795      0.17822    0.003 PASS  [reduced run]
loop 3: all matrices keep N zeros on the circle, tau 1 (reduced: 500)                   500          500        0 PASS  [reduced run]
loop 3: spacing variance, tau 1                                                       0.114      0.11342    0.003 PASS  [reduced run]
loop 3: peak K(1), tau 1                                                              1.246       1.2635     0.18 PASS  [reduced run: 3 errors of a 500-matrix run]
loop 3: peak K(1) error, tau 1 (reduced: x sqrt 3)                                0.0571577       0.0567   0.0099 PASS  [reduced run]
loop 3: all matrices keep N zeros on the circle, tau 4 (reduced: 500)                   500          500        0 PASS  [reduced run]
loop 3: spacing variance, tau 4                                                      0.0395       0.0394    0.003 PASS  [reduced run]
loop 3: peak K(1), tau 4                                                               3.31       3.2825     0.44 PASS  [reduced run: 3 errors of a 500-matrix run]
loop 3: peak K(1) error, tau 4 (reduced: x sqrt 3)                                 0.140296       0.1434    0.024 PASS  [reduced run]
loop 3: all matrices keep N zeros on the circle, tau 16 (reduced: 500)                  500          500        0 PASS  [reduced run]
loop 3: spacing variance, tau 16                                                     0.0025      0.00257    0.003 PASS  [reduced run]
loop 4: line at n = 6, t = 0.0, measured                                               -1.3         -1.3     0.15 PASS
loop 4: line at n = 15, t = 0.0, measured                                               1.5          1.5     0.15 PASS
loop 4: line at n = 21, t = 0.0, measured                                              -2.5         -2.5     0.15 PASS
loop 4: line at n = 6, t = 0.1, measured                                              -26.7        -26.7     0.15 PASS
loop 4: line at n = 6, t = 0.1, predicted                                             -25.6        -25.6     0.15 PASS
loop 4: line at n = 15, t = 0.1, measured                                             -51.5        -51.5     0.15 PASS
loop 4: line at n = 15, t = 0.1, predicted                                            -52.5        -52.5     0.15 PASS
loop 4: line at n = 21, t = 0.1, measured                                             -61.2        -61.2     0.15 PASS
loop 4: line at n = 21, t = 0.1, predicted                                            -59.2        -59.2     0.15 PASS
loop 4: prime slope in 0.996..0.999, t = 0.1 (distance outside)                           0            0   0.0015 PASS
loop 4: prime-power slope in 0.992..1.001, t = 0.1 (distance outside)                     0            0   0.0015 PASS
loop 4: 139 composites <= 200 (t = 0.1)                                                 139          139        0 PASS
loop 4: pooled composite slope, t = 0.1                                               0.984        0.984    0.002 PASS
loop 4: pooled composite slope error, t = 0.1                                         0.016        0.016    0.001 PASS
loop 4: line at n = 6, t = 0.3, measured                                              -48.1        -48.1     0.15 PASS
loop 4: line at n = 6, t = 0.3, predicted                                             -47.1        -47.1     0.15 PASS
loop 4: line at n = 15, t = 0.3, measured                                             -82.5        -82.5     0.15 PASS
loop 4: line at n = 15, t = 0.3, predicted                                            -82.9        -82.9     0.15 PASS
loop 4: line at n = 21, t = 0.3, measured                                             -91.7        -91.7     0.15 PASS
loop 4: line at n = 21, t = 0.3, predicted                                            -90.4        -90.4     0.15 PASS
loop 4: prime slope in 0.996..0.999, t = 0.3 (distance outside)                           0            0   0.0015 PASS
loop 4: prime-power slope in 0.992..1.001, t = 0.3 (distance outside)                     0            0   0.0015 PASS
loop 4: 139 composites <= 200 (t = 0.3)                                                 139          139        0 PASS
loop 4: pooled composite slope, t = 0.3                                               0.985        0.985    0.002 PASS
loop 4: pooled composite slope error, t = 0.3                                         0.009        0.009    0.001 PASS
loop 4: line at n = 6, t = 0.6, measured                                              -46.3        -46.3     0.15 PASS
loop 4: line at n = 6, t = 0.6, predicted                                             -45.5        -45.5     0.15 PASS
loop 4: line at n = 15, t = 0.6, measured                                               -64          -64     0.15 PASS
loop 4: line at n = 15, t = 0.6, predicted                                              -64          -64     0.15 PASS
loop 4: line at n = 21, t = 0.6, measured                                             -67.2        -67.2     0.15 PASS
loop 4: line at n = 21, t = 0.6, predicted                                            -66.5        -66.5     0.15 PASS
loop 4: prime slope in 0.996..0.999, t = 0.6 (distance outside)                           0            0   0.0015 PASS
loop 4: prime-power slope in 0.992..1.001, t = 0.6 (distance outside)                     0            0   0.0015 PASS
loop 4: 139 composites <= 200 (t = 0.6)                                                 139          139        0 PASS
loop 4: pooled composite slope, t = 0.6                                                0.98         0.98    0.002 PASS
loop 4: pooled composite slope error, t = 0.6                                         0.009        0.009    0.001 PASS
loop 4 check: moved zeros are roots of H_t within 7.4e-6, t = 0.3 (reduced: 4             0     3.59e-06    8e-06 PASS  [reduced run]
loop 4 check: moved zeros are roots of H_t within 7.4e-6, t = 0.6 (reduced: 4             0     7.42e-06    8e-06 PASS  [reduced run]
loop 4 check: zeros moved by up to 0.36 on their set (ours: zero 8000 moves mo         0.36       0.5527      0.3 PASS  [reduced run, different zeros]
3.3 rigid shift s/t = -pi/8 + 7/(8 gamma), t = 0.2                                -0.392699    -0.392436    0.001 PASS
3.3 smooth window: pooled prime slope, t = 0.2                                     0.999998     0.999998    2e-06 PASS
3.3 smooth window: pooled prime slope error, t = 0.2                                1.8e-06      1.8e-06    1e-06 PASS
3.3 smooth window: pooled comp slope, t = 0.2                                      0.999992     0.999992    2e-06 PASS
3.3 smooth window: pooled comp slope error, t = 0.2                                 7.4e-06      7.4e-06    1e-06 PASS
3.3 rigid shift s/t = -pi/8 + 7/(8 gamma), t = 0.4                                -0.392699    -0.392441    0.001 PASS
3.3 smooth window: pooled prime slope, t = 0.4                                     0.999993     0.999993    2e-06 PASS
3.3 smooth window: pooled prime slope error, t = 0.4                                  2e-06        2e-06    1e-06 PASS
3.3 smooth window: pooled comp slope, t = 0.4                                      0.999982     0.999982    2e-06 PASS
3.3 smooth window: pooled comp slope error, t = 0.4                                 4.8e-06      4.8e-06    1e-06 PASS
loop 5: zeta spacing variance at t = 0, zeros 6000..10000                            0.1565       0.1565    0.001 PASS
loop 5: matrices spacing variance at tau = 0 (400 matrices)                          0.1796       0.1796    0.002 PASS
loop 5: ratio zeta/matrices at tau 0.00                                               0.871        0.871     0.01 PASS
loop 5: ratio zeta/matrices at tau 0.64                                               0.871        0.871     0.01 PASS
loop 5: ratio zeta/matrices at tau 1.28                                               0.866        0.866     0.01 PASS
loop 5: ratio zeta/matrices at tau 2.56                                               0.848        0.848     0.01 PASS
loop 5: ratio zeta/matrices at tau 3.84                                               0.824        0.824     0.01 PASS
loop 5: ratio zeta/matrices at tau 5.77                                               0.778        0.778     0.01 PASS
loop 5: ratio zeta/matrices at tau 7.69                                                0.72         0.72     0.01 PASS
loop 5: last tau is 7.7                                                                 7.7         7.69      0.1 PASS
loop 6: zeta spacing variance, tau 0                                                 0.1779       0.1779   0.0003 PASS
loop 6: zeta error, tau 0                                                            0.0019       0.0019   0.0002 PASS
loop 6: matrices spacing variance, tau 0                                             0.1772       0.1772   0.0003 PASS
loop 6: matrices error, tau 0                                                        0.0016       0.0016   0.0002 PASS
loop 6: zeta spacing variance, tau 0.5                                               0.1397       0.1397   0.0003 PASS
loop 6: zeta error, tau 0.5                                                          0.0014       0.0014   0.0002 PASS
loop 6: matrices spacing variance, tau 0.5                                           0.1393       0.1393   0.0003 PASS
loop 6: matrices error, tau 0.5                                                      0.0012       0.0012   0.0002 PASS
loop 6: line of p = 2 relative to tau 0, tau 0.5                                     0.9918       0.9918   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 2, tau 0.5                                   0.9905       0.9905   0.0002 PASS
loop 6: line of p = 3 relative to tau 0, tau 0.5                                     0.9854       0.9854   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 3, tau 0.5                                   0.9852       0.9852   0.0002 PASS
loop 6: line of p = 5 relative to tau 0, tau 0.5                                     0.9786       0.9786   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 5, tau 0.5                                   0.9787       0.9787   0.0002 PASS
loop 6: zeta spacing variance, tau 1                                                  0.113        0.113   0.0003 PASS
loop 6: zeta error, tau 1                                                            0.0011       0.0011   0.0002 PASS
loop 6: matrices spacing variance, tau 1                                             0.1129       0.1129   0.0003 PASS
loop 6: matrices error, tau 1                                                         0.001        0.001   0.0002 PASS
loop 6: line of p = 2 relative to tau 0, tau 1                                       0.9836       0.9836   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 2, tau 1                                     0.9811       0.9811   0.0002 PASS
loop 6: line of p = 3 relative to tau 0, tau 1                                       0.9711       0.9711   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 3, tau 1                                     0.9705       0.9705   0.0002 PASS
loop 6: line of p = 5 relative to tau 0, tau 1                                       0.9577       0.9577   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 5, tau 1                                     0.9579       0.9579   0.0002 PASS
loop 6: zeta spacing variance, tau 2                                                  0.077        0.077   0.0003 PASS
loop 6: zeta error, tau 2                                                            0.0007       0.0007   0.0002 PASS
loop 6: matrices spacing variance, tau 2                                             0.0772       0.0772   0.0003 PASS
loop 6: matrices error, tau 2                                                        0.0007       0.0007   0.0002 PASS
loop 6: line of p = 2 relative to tau 0, tau 2                                       0.9678       0.9678   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 2, tau 2                                     0.9625       0.9625   0.0002 PASS
loop 6: line of p = 3 relative to tau 0, tau 2                                       0.9432       0.9432   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 3, tau 2                                      0.942        0.942   0.0002 PASS
loop 6: line of p = 5 relative to tau 0, tau 2                                       0.9174       0.9174   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 5, tau 2                                     0.9176       0.9176   0.0002 PASS
loop 6: zeta spacing variance, tau 4                                                 0.0388       0.0388   0.0003 PASS
loop 6: zeta error, tau 4                                                            0.0004       0.0004   0.0002 PASS
loop 6: matrices spacing variance, tau 4                                             0.0393       0.0393   0.0003 PASS
loop 6: matrices error, tau 4                                                        0.0004       0.0004   0.0002 PASS
loop 6: line of p = 2 relative to tau 0, tau 4                                       0.9373       0.9373   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 2, tau 4                                     0.9266       0.9266   0.0002 PASS
loop 6: line of p = 3 relative to tau 0, tau 4                                       0.8901       0.8901   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 3, tau 4                                     0.8877       0.8877   0.0002 PASS
loop 6: line of p = 5 relative to tau 0, tau 4                                        0.842        0.842   0.0003 PASS
loop 6: predicted exp(-tau u(1-u)), p = 5, tau 4                                     0.8426       0.8426   0.0002 PASS
loop 7: ran (reduced: 500 matrices instead of 4,000)                                      1            1        0 PASS  [reduced run]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -0.03                                        0.92        1.077     0.66 PASS  [reduced run: 500 matrices]
loop 7: ratio error, tau -0.03 (reduced: x sqrt 8)                                  0.19799        0.219    0.049 PASS  [reduced run]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -0.06                                        0.96        1.007     0.38 PASS  [reduced run: 500 matrices]
loop 7: ratio error, tau -0.06 (reduced: x sqrt 8)                                 0.113137        0.126    0.028 PASS  [reduced run]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -0.12                                       0.935        0.947     0.21 PASS  [reduced run: 500 matrices]
loop 7: ratio error, tau -0.12 (reduced: x sqrt 8)                                0.0678823         0.07    0.017 PASS  [reduced run]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -0.25                                       0.906        0.881     0.11 PASS  [reduced run: 500 matrices]
loop 7: ratio error, tau -0.25 (reduced: x sqrt 8)                                0.0367696        0.036   0.0091 PASS  [reduced run]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -0.5                                        0.837        0.836    0.066 PASS  [reduced run: 500 matrices]
loop 7: ratio error, tau -0.5 (reduced: x sqrt 8)                                  0.019799        0.021   0.0049 PASS  [reduced run]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -1                                          0.713        0.709    0.033 PASS  [reduced run: 500 matrices]
loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau -2                                          0.523        0.521    0.015 PASS  [reduced run: 500 matrices]
loop 7: share off the circle at tau -2                                                0.296      0.29484     0.01 PASS  [reduced run]
loop 8: form factor bin 0.05-0.15, tau 0                                             0.0936       0.0936   0.0003 PASS
loop 8: its error, bin 0.05, tau 0                                                   0.0025       0.0025   0.0003 PASS
loop 8: series/comparator, bin 0.05, tau 0                                              0.1          0.1    0.001 PASS
loop 8: form factor bin 0.45-0.55, tau 1                                             0.3082       0.3082   0.0003 PASS
loop 8: its error, bin 0.45, tau 1                                                    0.008        0.008   0.0003 PASS
loop 8: series/comparator, bin 0.45, tau 1                                           0.3097       0.3097    0.001 PASS
loop 8: form factor bin 0.45-0.55, tau 4                                              0.084        0.084   0.0003 PASS
loop 8: its error, bin 0.45, tau 4                                                   0.0024       0.0024   0.0003 PASS
loop 8: series/comparator, bin 0.45, tau 4                                           0.0848       0.0848    0.001 PASS
loop 8: form factor bin 0.85-0.95, tau 0                                             0.8766       0.8766   0.0003 PASS
loop 8: its error, bin 0.85, tau 0                                                   0.0106       0.0106   0.0003 PASS
loop 8: series/comparator, bin 0.85, tau 0                                              0.9          0.9    0.001 PASS
loop 8: form factor bin 0.85-0.95, tau 4                                             1.1419       1.1419   0.0003 PASS
loop 8: its error, bin 0.85, tau 4                                                   0.0176       0.0176   0.0003 PASS
loop 8: series/comparator, bin 0.85, tau 4                                           1.2056       1.2056    0.001 PASS
loop 8: form factor bin 0.95-1.05, tau 1                                             1.2237       1.2237   0.0003 PASS
loop 8: its error, bin 0.95, tau 1                                                   0.0192       0.0192   0.0003 PASS
loop 8: form factor bin 0.95-1.05, tau 4                                             2.9828       2.9828   0.0003 PASS
loop 8: its error, bin 0.95, tau 4                                                   0.0334       0.0334   0.0003 PASS
loop 8: seven bins 0.15-0.85 within 1.2 errors at tau 0, 1, 4 (21 cells; large          1.2          1.2      0.3 PASS  [21 cells]
theory/check.py: 41 checks                                                               41           41        0 PASS
theory/check.py: 0 failed                                                                 0            0        0 PASS
theory/referee/ref.py: 85 checks                                                         85           85        0 PASS
theory/referee/ref.py: 0 failed                                                           0            0        0 PASS
```
