# gapH123: end-to-end next-prime-gap run with the accelerated hull walk (loops 815-820)

Files: `gaprun.py` (locator), `check.py` (independent checks), `accel_walk.py` (copy of h121m), `run_8_12.txt`, `run_13_15.txt`, `run_16.txt`, json.

## What runs (computed)

1. **Count.** $S(N) = \sum_{x \le \sqrt N}\lfloor N/x\rfloor$: rows $x \le z = \lfloor N^{1/3}\rfloor$ by direct floor sums ($z$ operations), the band $z < x \le A = \lfloor\sqrt N\rfloor$ by the accelerated walk of h121m (`next_vertex`, $O(\log N)$ per vertex). The lattice points under the hyperbola in a band column are exactly those strictly below the lower hull of $b^+(x) = (x, \lfloor N/x\rfloor + 1)$ (the region $xy \ge N + 1$ is convex, so its integer hull contains no point with $xy \le N$), and an edge of direction $(q, -p)$ repeated $k$ times from height $y_0$ contributes $kq(y_0 - 1) - qp\,k(k-1)/2 - k\bigl((p-1)(q-1)/2 + p\bigr)$ (sum of $\lceil y_0 - ip - jp/q\rceil - 1$ over the columns; the start column $z + 1$ is added directly). $D(N) = 2S(N) - \lfloor\sqrt N\rfloor^2$, $D_{\rm half}(N) = (D(N) - \lfloor\sqrt N\rfloor)/2$.
2. **Window parity** (GAP_25DEC.md section 32): $PP(p, p + h] \equiv \sum_{s\ \rm squarefree}[D_{\rm half}(\lfloor (p+h)/s^2\rfloor) - D_{\rm half}(\lfloor p/s^2\rfloor)] \pmod 2$. Rows: a plain loop over all $s \le \sqrt{p + h}$ (numpy, chunked) keeping the $s$ with different floors; $D_{\rm half}$ values cached across queries.
3. **Locator.** Windows $(x - 2, x]$ over odd $x > p$: the parity equals $[x$ prime power$] + [x - 1$ a power of two$]$. The first odd $x$ with odd parity and not a perfect power (integer-root test) is $p_{\rm next}$. No wheel, no divisibility test of any candidate by a prime, no sieve; with caching each query costs one new full-scale hull walk at $x$ plus the walks of the surviving small rows.

**Checks** (`check.py`, 0 mismatches): band count against the direct sum (45 values of $Y$ up to $10^8$), $D_{\rm half}$ against plain-integer counts (229 values), window parity against the prime-power count by `sympy` (300 random windows, $p \le 10^7$, $h \le 60$).

## Results: $p = $ nextprime$(10^k)$, gap verified against `sympy.nextprime`

| $p$ near | $p$ | gap | correct | queries | walks | rows | vertices | vertices per query $/\,c'p^{1/3}\ln(A/z)$ | ops per vertex | weighted ops | Theorem D bound per window | seconds |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^{8}$ | 100000007 | 30 | yes | 15 | 36 | 30 | 25240 | 1.70 | 190 | 4.81e+06 | 1.2e+12 | 0.2 |
| $10^{9}$ | 1000000007 | 2 | yes | 1 | 12 | 8 | 11487 | 4.80 | 197 | 2.26e+06 | 4.1e+12 | 0.1 |
| $10^{10}$ | 10000000019 | 14 | yes | 7 | 17 | 13 | 75289 | 1.88 | 208 | 1.57e+07 | 1.4e+13 | 0.4 |
| $10^{11}$ | 100000000003 | 16 | yes | 8 | 21 | 16 | 197523 | 1.82 | 216 | 4.26e+07 | 4.7e+13 | 1.1 |
| $10^{12}$ | 1000000000039 | 22 | yes | 11 | 26 | 21 | 617363 | 1.76 | 224 | 1.38e+08 | 1.5e+14 | 3.9 |
| $10^{13}$ | 10000000000037 | 14 | yes | 7 | 24 | 16 | 1012072 | 1.94 | 231 | 2.33e+08 | 4.8e+14 | 7.9 |
| $10^{14}$ | 100000000000031 | 36 | yes | 18 | 46 | 37 | 5219369 | 1.68 | 239 | 1.25e+09 | 1.5e+15 | 41.3 |
| $10^{15}$ | 1000000000000037 | 54 | yes | 27 | 67 | 56 | 17721947 | 1.65 | 247 | 4.37e+09 | 4.5e+15 | 153.4 |
| $10^{16}$ | 10000000000000061 | 8 | yes | 4 | 10 | 7 | 7304516 | 1.99 | 255 | 1.86e+09 | 1.3e+16 | 47.9 |

All nine gaps correct. Vertices visited per query are $1.65$–$1.99$ times $c'p^{1/3}\ln(A/z)$; the Corollary G prediction with cached endpoints is $F(2)\,V_{\rm band}/\mu \approx 1.78 \times (1.03$–$1.06) = 1.83$–$1.88$ (section 104: $F(h) = 2.189h^{1/6} - 0.680$; one endpoint per query is new), consistent within the per-prime spread (few queries each). Operations per vertex grow as $2.35\log_2 p + 132$ (h121m fit; measured $190$–$255$). The Theorem D bound (section 149, with $h = 2$) is $10^5$–$10^6$ times the measured vertices per window: it counts the full hull with the published constant $8.205$ and all rows, and is an every-prime guarantee, not an estimate. Total cost of a gap: about $(g/2)\cdot 1.8\cdot c'\,p^{1/3}\ln(A/z)\cdot(2.35\log_2 p + 132)$ operations; at $p \approx 10^{16}$: $1.9\cdot 10^9$ weighted operations for a gap of $8$, $4.4\cdot 10^9$ at $10^{15}$ for a gap of $54$.

## Labels and honesty

- Label: **computed** (nine primes, each one run). The algorithm is Theorem D's every-prime $p^{1/3 + o(1)}$ walk (section 149, $O(\log)$ step now our own code, section 155), not the almost-every exact constant.
- Candidate tests: the hull walk and the floor sums never touch a candidate. The row loop computes $\lfloor x/s^2\rfloor \ne \lfloor (x-2)/s^2\rfloor$ for all $s \le \sqrt x$, which is equivalent to "$s^2$ divides $x$ or $x - 1$": it is a square-divisor test of the window's integers, costing $\sqrt x$ trivial operations per query (the bookkeeping cost, $3\cdot 10^7$ at $10^{15}$, dominates nothing above but is of exponent $1/2$). It can never certify primality (a prime has no square divisor; the information is the Möbius tower's, not a factor of the candidate), and the C locator (h82 `winpar.c`) obtains the same rows without per-candidate arithmetic by $T$-differences, two hull walks on $y = Y/r^2$ at cost $x^{1/4}$ (section 104). The perfect-power exclusion of a flagged $x$ is an integer-root test, as in the C locator. The power-of-two term for $x - 1$ is a bit test.
- Not done: the $T$-difference rows in Python; a warm start of the walk (h121m: needs the ancestor stack); timing beyond $10^{16}$ (a $10^{18}$ gap would take about an hour per $25$ units of gap in pure Python).
