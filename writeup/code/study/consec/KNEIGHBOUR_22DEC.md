# Round 183: the k-th neighbour per last-digit pair, cell by cell

**In short.** Round 85 tested the last-digit table of the $k$-th next prime summed over the distance; round 176 tested the full distance distribution per pair for $k = 1$. Here the full conditional distance distribution $P(p_{n+k} - p_n = D \mid \text{digits } a \to b)$ for $k = 2$ and $k = 3$, pre-registered ([round183.txt](../../../data/study/preregister/round183.txt)), against round 81's generating-function law per class (nothing fitted) and the pair-blind null. At $10^9$ (4.8 million pairs, $D \le 240$) and $10^{12}$ (72.4 million, $D \le 320$): 63 of the 64 pair tests pass, total $\chi^2$ at its expectation ($-0.5\sigma$, $+0.3\sigma$, $-0.9\sigma$, $-1.9\sigma$ for $k = 2, 3$ at the two scales), largest cell $\lvert z \rvert$ 3.60; the pair-blind null fails on all 64 (719 to 7581 standard deviations). The one failure: the pair $7 \to 3$ at $k = 2$, $10^{12}$, $\chi^2$ 58.7 on 31 degrees of freedom ($3.5\sigma$; the rule allows 54.6), with no cell beyond $\lvert z \rvert = 3.48$; the same pair had the largest $\chi^2$ of round 176 at $10^9$ (41.0 on 23). One such value in 64 correlated tests is not a refutation, but $7 \to 3$ is the pair to watch. Status: computed.

## Results

Code [r183.py](../r183.py) → [r183_1e9.json](../../../data/study/r183_1e9.json), [r183_1e12.json](../../../data/study/r183_1e12.json); check [r183_check.py](../r183_check.py). The law is r85.py's $T[k]$ before the sum over $D$: the coefficient of $z^{k-1}$ in the order-2 generating function $G_c(z)$ of the number of primes between $p$ and $p + D$, per class $c$ mod 30030, summed over the classes with last digit $a$; cells with expected count below 5 are merged into the next cell (registered).

| window | $k$ | pairs | H1: total $\chi^2$ / df | H1 pairs passing | H1 largest $\lvert z \rvert$ | H0: total $\chi^2$ / df | H0 pairs passing |
|---|---|---|---|---|---|---|---|
| $10^9$ | 2 | 4,814,860 | 336.9 / 349 ($-0.5\sigma$) | 16 / 16 | 3.28 | 24,923 / 351 | 0 / 16 |
| $10^9$ | 3 | 4,814,260 | 363.2 / 355 ($+0.3\sigma$) | 16 / 16 | 3.60 | 19,618 / 359 | 0 / 16 |
| $10^{12}$ | 2 | 72,378,988 | 461.3 / 490 ($-0.9\sigma$) | 15 / 16 | 3.48 | 237,798 / 490 | 0 / 16 |
| $10^{12}$ | 3 | 72,364,528 | 424.2 / 483 ($-1.9\sigma$) | 16 / 16 | 3.09 | 142,944 / 487 | 0 / 16 |

Readings: R1 passes in 63 of 64 pair tests (the exception above); R2 (H0 rejected if at least four pairs fail at each scale) holds with all 16 failing at every lag and scale.

With round 176 ($k = 1$) this completes the picture of the cross-loop cadence: the distance from a prime in one loop to its first, second and third successor, split by the successor's loop, is given cell by cell by the Hardy–Littlewood generating function, at two scales, 1,792 cells in all today, one pair test at $3.5\sigma$.

## Validation

[r183_check.py](../r183_check.py): (1) the $(a, D)$ cells of the 2nd and 3rd neighbour in a $5\cdot10^6$ sub-window recounted with `sympy.primerange`, equal to the sieve count cell for cell (335 and 366 cells at $10^9$); (2) all 64 $\chi^2$ values per scale recomputed in plain Python with the same merging, difference below $10^{-11}$; (3) the $k = 1$ coefficient of the generating function at $D = 30$ equals round 176's law table to $10^{-16}$ (same construction).
