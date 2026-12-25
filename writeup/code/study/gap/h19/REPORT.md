# gapH19: C port of the window-parity locator; next prime at 1e16, 1e18, 1e20 (11:22-11:37 UTC, 25 Dec 2026)

Files: winpar.c (copy of parity.c + modes `win p h` = PP(p,p+h] mod 2 and `next p [z]` = next prime by variant b),
compare.py (C vs Python winpar vs direct sympy), validate.py (C `next` vs gmpy2.next_prime), PREDICTION.txt (sha256
fcc14d8b..., 11:27:08 UTC, before the runs above 1e14), compare.log, val12.log, val14.log, val_big.log.

Comparison C vs Python vs direct: 50 windows each at 1e9, 1e10, 1e11, 1e12 (h <= 200) and 20 at 1e14 (h <= 100): 0 mismatches
on 220 windows (both C and Python agree with the direct count).  The C ops counter is 1.68x the Python counter on the same window
(counting convention; all C numbers below use the C counter).

Locator (variant b, z = 31), consecutive primes from nextprime(x0), checked against gmpy2.next_prime:

| x0   | primes | wrong | mean gap | queries/prime | queries/gap | ops/prime | s/prime |
|------|--------|-------|----------|---------------|-------------|-----------|---------|
| 1e10 | 200 | 0 | 24.4 | 3.73 | 0.1529 | 1.30e6  | 0.009 |
| 1e12 | 200 | 0 | 28.4 | 4.32 | 0.1521 | 8.97e6  | 0.024 |
| 1e14 | 200 | 0 | 34.8 | 5.35 | 0.1537 | 6.38e7  | 0.21 |
| 1e16 |  50 | 0 | 42.8 | 6.66 | 0.1556 | 4.47e8  | 1.43 |
| 1e18 |  20 | 0 | 45.5 | 6.85 | 0.1505 | 2.57e9  | 5.8 |
| 1e20 |   5 | 0 | 52.4 | 7.80 | 0.1489 | 1.59e10 | 34.9 |

Wheel density prod_{l<=31}(1-1/l) = 0.15285: queries/gap matches it at every scale (telescoping law, section 18).
Ops growth per factor 100: 6.9, 7.1, 7.0, 5.75, 6.2 (exponent 0.40-0.43 per prime, queries included);
per query: 1e18 3.75e8, 1e20 2.04e9, ratio 5.4 per factor 100 = exponent 0.366 per query (ideal 1/3 plus log factors;
the full-parity oracle would grow by 100^(5/12) = 6.8).

Registered predictions: P1 (1e16, 0 wrong) PASS; P2 (1e18, 0 wrong) PASS; P3 (ops 1e16 = 4.5e8 x/1.6) PASS 4.47e8;
P4 (ops 1e18 = 3.2e9 x/1.6) PASS 2.57e9; P5 (queries/prime 5.7 / 6.1 within 0.6) FAIL (6.66, 6.85: the samples' mean gaps are
16 % and 10 % above ln x, and queries follow the gap; the registered form should have been queries/gap = 0.153, which holds);
P6 (1e20, 0 wrong, ops 2.3e10 x/1.6) PASS 1.59e10.  Score 5/6.

Honest size: the oracle is exact (lattice counts), the wheel is exact, the perfect-power test is exact; no sieve over the
interval, no probable-prime test, no candidate list beyond the rough offsets.  A next prime at 1e20 costs 7.8 window-parity
queries and 35 s on one core.  Cost per prime still grows like x^0.37-0.43: polylog (rung E) is not reached.
