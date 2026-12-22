# Round 178: the memory of a loop

**In short.** Within one last-digit loop (round 177), one gap carries information about the next. Derived before the count: at leading order the loop's information constant is the primes' constant of round 56 without the prime 5's term, $I_{\text{loop},\infty} = I_\infty - I_5 = 0.26965 - 0.01410 = 0.25555$ bits, the same for all four loops. Pre-registered ([round178.txt](../../../data/study/preregister/round178.txt)). At $10^9$ and $10^{12}$ every reading passes: the four loops agree to 0.0016 and 0.0004 bits, each is within 0.005 and 0.0023 bits of the discrete leading-order law at the loop's density, and each lies below the primes' value in the same window. A loop remembers less than the primes, by the prime 5's share, as derived. One expectation written into the registration as a remark was wrong: the approach to the limit is not four times closer for the loop; the right scale is the density per grid step, on which the loop is coarser than the primes (8.3 against 10.4 at $10^9$), and the discrete law, which knows the grid, has it right. Status: computed; the limit is a derivation within the Hardy–Littlewood model.

## Derivation

Round 56: to leading order the joint law of two consecutive gaps is proportional to $\mathfrak S(\{0, g_1, g_1 + g_2\}) e^{-(g_1 + g_2)/\lambda}$ and each marginal to $\mathfrak S(\{0, g\}) e^{-g/\lambda}$. The exponentials cancel in the log-ratio and the average factorises over the primes $q$: $I_\infty = \sum_{q \ge 3} I_q$ with

$$I_q = \frac{q-1}{q^2}\, f_A \ln\frac{1 - 1/q}{1 - 2/q} + \frac{(q-1)(q-2)}{q^2}\, f_B \ln\frac{(1 - 3/q)(1 - 1/q)}{(1 - 2/q)^2}, \qquad f_A = \frac{1 - 2/q}{(1 - 1/q)^3}, \; f_B = \frac{1 - 3/q}{(1 - 1/q)^3}.$$

For the loop, $D_1, D_2$ are multiples of 10. At $q = 2$ and $q = 5$ all three points of the pattern $\{0, D_1, D_1 + D_2\}$ lie in one class, so the local factors are constants and contribute nothing. For $q \ge 3$, $q \ne 5$, the residues $D/10 \bmod q$ are uniform exactly as the primes' gaps $g \bmod q$ are, so the local term is $I_q$ unchanged. Hence $I_{\text{loop},\infty} = I_\infty - I_5$, with $I_5 = 0.009772$ nats $= 0.014098$ bits ($f_A = 0.6/0.512$, $f_B = 0.4/0.512$), and the value does not depend on the loop. Direct enumeration of the local averages mod 5 gives the same $I_5$ to $10^{-12}$ ([r178_check.py](../r178_check.py)).

The finite-$\lambda$ comparator is round 68's discrete leading-order law at the loop's density: weights $\mathfrak S(\{0, D_1, D_1 + D_2\}) e^{-(D_1 + D_2)/(4\lambda)}$ on the grid of multiples of 10, $D_1 + D_2 \le 120\lambda$, plug-in information.

## Results

Code [r178.py](../r178.py) → [r178_1e9.json](../../../data/study/r178_1e9.json), [r178_1e12.json](../../../data/study/r178_1e12.json). Estimator: plug-in mutual information with the Miller–Madow correction, no truncation of the gaps.

| window | $\lambda$ | loop gap pairs (each) | $I$ data, loops 1, 3, 7, 9 (bits) | discrete law | $I_{\text{loop},\infty}$ | spread (R2) | primes' $I$ in the window | primes' law |
|---|---|---|---|---|---|---|---|---|
| $[10^9, 1.1\cdot10^9)$ | 20.77 | 1.20 million | 0.30620, 0.30737, 0.30713, 0.30779 | 0.30279 | 0.25555 | 0.0016 | 0.31532 | 0.31148 |
| $[10^{12}, 1.002\cdot10^{12})$ | 27.63 | 18.1 million | 0.29404, 0.29443, 0.29422, 0.29434 | 0.29217 | 0.25555 | 0.0004 | 0.30461 | 0.30245 |

- **R1** (each loop within 0.006 bits of the discrete law): passes; differences $+0.0034$ to $+0.0050$ at $10^9$ and $+0.0019$ to $+0.0023$ at $10^{12}$. The primes' own remainder over their discrete law in the same windows is $+0.0038$ and $+0.0022$, so the loops carry the same small positive remainder as the primes do (round 70 left its origin open).
- **R2** (four loops equal): passes, spread 0.0016 and 0.0004 bits.
- **R3** (loops below the primes): passes at both scales, by 0.008 to 0.011 bits.
- Reported without a rule: $4\lambda\,(I_{\text{loop}} - I_{\text{loop},\infty}) = 4.21$ to 4.34 at $10^9$ and 4.25 to 4.30 at $10^{12}$, against $\lambda\,(I_{\text{primes}} - I_\infty) = 0.949$ and 0.966. The registration's remark that the loop should sit about four times closer to its limit was wrong: in units of its own grid step the loop's density is $4\lambda/10 = 8.3$ (at $10^9$) against the primes' $\lambda/2 = 10.4$, so the loop is the coarser sequence and its finite-size excess is larger, 0.047 against 0.046 bits at $10^9$. The discrete law carries the grid and predicts this; only the remark's scaling intuition was off.

## Standard error of the "four loops agree" statement (added after the referee)

[r178_se.py](../r178_se.py) → [r178_se.json](../../../data/study/r178_se.json): the window $[10^{12}, 1.002\cdot10^{12})$ in 20 blocks of $10^8$. Block standard deviations of a loop's information 0.0004 to 0.0006 bits, so the standard error of each loop's mean is 0.00008 to 0.00014 bits; the spread of the four means over the blocks is 0.00040 bits against about 0.00025 expected for four equal loops; the six paired $t$ values between loops are $-2.19, -1.36, -2.24, +1.33, +0.52, -0.59$ (loop 1 is the lowest). Nothing beyond $2.3\sigma$ in six correlated comparisons, so the loops are equal to the precision of 72 million gap pairs, about 0.0002 bits; the registered bound of 0.002 bits was ten times looser than the noise. (The per-block means sit 0.001 bits above the full-window values because the Miller–Madow residual bias is larger at 900,000 pairs; it is the same for every loop and cancels in the comparison.)

## What it says

The primes' memory between consecutive gaps is a sum over primes of local residue terms, 0.25 bits of it from the prime 3 alone (round 56). Reading one loop, the prime 5 drops out of the sum because every member of the loop is in the same class mod 5, and nothing else changes: the loop is the primes with one prime less in the bookkeeping. Measured, the four loops agree with each other and with that account at two scales. Together with rounds 176 and 177: the loops have cadences of their own, pairwise different and individually identical, and their memory is the primes' memory minus the share of the modulus. All of it is Hardy–Littlewood.

## Validation

[r178_check.py](../r178_check.py): (1) $I_5$ and $I_3$ by direct enumeration of the local averages (0.014098 and 0.25000 bits) against the closed formula; (2) the loop-1 information in $[10^9, 10^9 + 2\cdot10^7)$ recomputed from `sympy.primerange` with a plain-Python estimator, equal to r178's numpy estimator to $10^{-9}$ bits on the same 241,167 pairs; (3) the singular series of 300 grid triples in plain Python against theory2's vectorised code, largest relative difference $10^{-7}$.
