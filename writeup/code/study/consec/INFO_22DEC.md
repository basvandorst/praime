# Round 180: the +0.002 bits over the discrete information law is the interior conditioning

**In short.** Rounds 56, 68 and 70 left open why the information one prime gap carries about the next approaches its limit $I_\infty = 0.26965$ bits so slowly: the data lie 0.0036 ($10^9$) and 0.0020 ($10^{12}$) bits above the discrete leading-order law, and rounds 178–179 found the same excess in every loop. Candidate, registered before the computation ([round180.txt](../../../data/study/preregister/round180.txt)): the excess is the interior conditioning that the leading-order law replaces by a plain exponential. Result: the joint law of two consecutive gaps from round 47's conditioned expansion reproduces the information to 0.0004 bits at order 2 for the primes ($+0.00042$ at $10^9$, $+0.00001$ at $10^{12}$) and for the mod-10 loop ($-0.00000$, $-0.00025$), with the law's total mass 1.0000 and nothing fitted; order 1, the registered form, removes half the excess (R1 fails at $10^9$ by 0.0002 to 0.0004, passes at $10^{12}$; R2 passes everywhere), and the registration named order 2 as the follow-up. Round 70's open point closes: the slow approach is a derived finite-$\lambda$ term, the class-resolved avoidance of the interior, not a new effect. Status: computed (the law is a conjecture-based construction; the information is exact counting). A bug in the first loop run is recorded below.

## What was computed

For even $g_1, g_2$ with $g_1 + g_2 \le G$ ($G = 240$ at $10^9$, 320 at $10^{12}$; the share of pairs beyond is $3 \cdot 10^{-5}$), the joint law

$$P(g_1, g_2) \propto \rho_0^2\, \mathfrak S_{>13}(\{0, g_1, g_1 + g_2\})\; \mathbb E_c\Big[\mathbf 1(c,\, c + g_1,\, c + g_1 + g_2 \text{ rough}) \prod_{i \text{ rough interior}} (1 - \rho_0 s_i)\Big]$$

at order 1 (independent rough interior points), and at order 2 with the exponentiated Bahadur pair term of round 47, the 5,760 classes $c$ modulo 30030 averaged exactly, $\rho_0 = 1/(\lambda \prod_{q \le 13}(1 - 1/q))$, $\lambda = \ln$ of the window middle. The mutual information of this table is compared with the data's information on the pairs with $g_1 + g_2 \le G$ and with the discrete leading-order law $\mathfrak S(\{0, g_1, g_1 + g_2\})\, e^{-(g_1 + g_2)/\lambda}$ on the same grid, so the three numbers share the truncation. For the mod-10 loop (loop 1): grid of multiples of 10, $G$ four times larger, only interior points on the grid compete, the same $\rho_0$ (the loop's lower density is the grid's, not a smaller $\rho_0$).

Code [r180.py](../r180.py) → [r180_1e9_o1.json](../../../data/study/r180_1e9_o1.json), [r180_1e9_o2.json](../../../data/study/r180_1e9_o2.json), [r180_1e12_o1.json](../../../data/study/r180_1e12_o1.json), [r180_1e12_o2.json](../../../data/study/r180_1e12_o2.json); check [r180_check.py](../r180_check.py).

| sequence, window | pairs | $I$ data | discrete law | data $-$ discrete | conditioned, order 1 | data $-$ order 1 | conditioned, order 2 | data $-$ order 2 | mass of the order-2 law |
|---|---|---|---|---|---|---|---|---|---|
| primes, $10^9$ | 4,814,860 | 0.31529 | 0.31164 | $+0.00364$ | 0.31338 | $+0.00191$ | 0.31487 | $+0.00042$ | 1.0000 |
| primes, $10^{12}$ | 72,378,988 | 0.30462 | 0.30260 | $+0.00202$ | 0.30363 | $+0.00098$ | 0.30460 | $+0.00001$ | 0.9999 |
| loop 1 mod 10, $10^9$ | 1,203,585 | 0.30618 | 0.30295 | $+0.00323$ | 0.30448 | $+0.00170$ | 0.30618 | $-0.00000$ | 1.0000 |
| loop 1 mod 10, $10^{12}$ | 18,095,434 | 0.29401 | 0.29232 | $+0.00169$ | 0.29317 | $+0.00084$ | 0.29426 | $-0.00025$ | 0.9999 |

Readings as registered (order 1): R1 ($\lvert$data $-$ law$\rvert \le 0.0015$) fails at $10^9$ for both sequences ($+0.0019$, $+0.0017$) and passes at $10^{12}$ ($+0.0010$, $+0.0008$); R2 (conditioning adds information) passes in all four cases; R3 (the loop) as R1. The registration's second outcome row applies: right direction, order 1 not enough, order 2 the next step. At order 2, the registered follow-up, the four differences are $+0.0004$, $+0.0000$, $-0.0000$, $-0.0003$ bits, of the order of the estimator's residual bias, measured afterwards on these pairs by ten full shuffles (true value 0): +0.00032 bits for the primes and +0.00068 for the loop at $10^9$ (standard deviations 0.00002 and 0.00005), about 15 times less at $10^{12}$; corrected, the four differences are $+0.0001$, $+0.0000$, $-0.0007$, $-0.0003$ bits, within the block-to-block noise of a loop's value at these sizes (0.0005 bits at $10^9$, from r178_se.py's block scatter scaled to 1.2 million pairs).

The mass column is a check that costs nothing: the order-2 joint law sums to 1.0000 over the grid without any normalisation (order 1 sums to 1.046, the independent-points approximation overestimating the survival of long gaps by 4.6 %).

## What it means

The leading-order law of round 56 keeps the singular series of the three points $\{0, g_1, g_1 + g_2\}$ and takes the emptiness of the interior as $e^{-(g_1+g_2)/\lambda}$, a function of the sum only. The emptiness is in fact class-resolved: which interior offsets are rough depends on the pattern's residues modulo the small primes, so the avoidance depends on $(g_1, g_2)$ beyond the singular series. That dependence is information, of order $\ln\lambda/\lambda$ as round 70 measured (the discrete law carries the grid but not the class-resolved interior), and with it the data are matched to the last decimal that the estimator supports. Within the Hardy–Littlewood model there is nothing left in the gap-to-gap information at these scales. The loop result is the same statement with the loop's grid, as the loop principle ([LOOPS_22DEC.md](LOOPS_22DEC.md)) says.

Not derived here: the closed form of the finite-$\lambda$ term (round 70's $(0.43 + 0.142 \ln\lambda)/\lambda$ fit); the conditioned law gives it numerically at each $\lambda$.

## Bug record

The first loop runs passed $4\lambda$ to the conditioned expansion as if a loop member were prime with a quarter of the chance. That gave a joint law of mass 0.80 and 0.39 bits of information, against 0.31 measured. The chance that a rough point is prime is $\rho_0$ for every sequence; the loop's density comes from its grid. Fixed at 07:40 UTC before any write-up; the pre-fix json files were deleted and the comment is in r180.py. The primes' numbers were not affected.

## Validation

[r180_check.py](../r180_check.py): (1) the truncated information of the primes in $[10^9, 10^9 + 2\cdot10^7)$ recomputed from `sympy.primerange` with a plain-Python estimator, equal to r180's to $10^{-9}$ bits (964,772 pairs); (2) the order-2 weights of six small patterns against the exact inclusion–exclusion over the 5,760 classes, equal to $10^{-6}$ relative; (3) the mass of the order-2 law, 1.0000 and 0.9999 at the two scales, printed by r180 itself.
