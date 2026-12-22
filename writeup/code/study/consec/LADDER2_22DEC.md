# Round 181: the second memory constant of the loops

**In short.** Round 58's constant $J_\infty = I(g_{n+1}; g_{n-1} \mid g_n) \to 0.15093$ bits, what the gap before last adds, is a sum of local terms over odd primes ($J_3 = 0.12500$, $J_5 = 0.01946$, $J_7 = 0.00458$ bits). By the loop principle ([LOOPS_22DEC.md](LOOPS_22DEC.md)) the loop of a class modulo $q$ keeps $J_\infty$ minus the terms of the primes dividing $q$: 0.14635 (mod 7), 0.13147 (mod 10), 0.02593 (mod 3), 0.00647 bits (mod 30), written down before the count ([round181.txt](../../../data/study/preregister/round181.txt)). Measured in all 20 classes at $10^9$ and $10^{12}$ with round 69's conditional-shuffle control for the estimator's bias: every class within 0.0014 bits of the discrete leading-order law at the loop's density (within 0.001 at $10^{12}$), the classes of one modulus equal to 0.0004 bits at $10^{12}$, and the ladder's order holds at both scales. One amendment to the registration, made before any $10^{12}$ run: the bias control, which the registration had forgotten although round 69 had shown it to be essential (the raw estimator is 0.008 to 0.023 bits high at $10^9$). Status: computed; the limits are a derivation within the Hardy–Littlewood model.

## The ladder

| sequence | limit | $J$ at $10^9$ (bias-corrected, mean over classes) | discrete law at $10^9$ | $J$ at $10^{12}$ | discrete law at $10^{12}$ | classes | spread at $10^{12}$ | raw bias at $10^9$ / $10^{12}$ |
|---|---|---|---|---|---|---|---|---|
| all primes | 0.15093 | 0.16918 | 0.16777 | 0.1651 (round 69, $10^{10}$ wide) | 0.1638 | 1 | – | 0.0080 / 0.0005 |
| modulus 7 | 0.14635 | 0.16518 | 0.16483 | 0.16136 | 0.16058 | 6 | 0.00041 | 0.0225 / 0.0056 |
| modulus 10 | 0.13147 | 0.14723 | 0.14691 | 0.14420 | 0.14363 | 4 | 0.00017 | 0.0137 / 0.0034 |
| modulus 3 | 0.02593 | 0.02577 | 0.02539 | 0.02551 | 0.02533 | 2 | 0.00004 | 0.0073 / 0.0018 |
| modulus 30 | 0.00647 | 0.00622 | 0.00564 | 0.00566 | 0.00538 | 8 | 0.00008 | 0.0127 / 0.0032 |

Code [r181.py](../r181.py) → [r181_q{1,3,7,10,30}_1e9.json](../../../data/study/r181_q3_1e9.json), [r181_q{3,7,10,30}_1e12.json](../../../data/study/r181_q3_1e12.json); check [r181_check.py](../r181_check.py). The primes' row at $10^{12}$ is round 69's pre-registered value (the $2\cdot10^9$ window's 72 million triples did not fit the memory cap; round 69 used the same estimator and control on $[10^{12}, 10^{12} + 10^{10})$). Windows $[10^9, 1.1\cdot10^9)$ and $[10^{12}, 1.002\cdot10^{12})$; estimator: plug-in conditional information with Miller–Madow on each entropy, no truncation; bias: the mean of two conditional shuffles ($g_{n+1}$ permuted among the triples with the same $g_n$, which keeps both pair tables and makes the true value 0), subtracted; discrete law: round 58's $\mathfrak S(\{0, a, a+b, a+b+c\})\, e^{-(a+b+c)/(\varphi(q)\lambda)}$ on multiples of $\mathrm{lcm}(2, q)$, $a + b + c \le 20\varphi(q)\lambda$.

- **R1** (each class within 0.006 bits of the discrete law): passes in all 20 classes at both scales; after the bias correction the differences are $+0.0014$ (primes) and $-0.0005$ to $+0.0010$ (loops) at $10^9$, $+0.0002$ to $+0.0010$ at $10^{12}$. Without the correction every class fails (raw excess 0.008 to 0.023 bits at $10^9$).
- **R2** (classes of one modulus equal): passes; spreads 0.0003 to 0.0012 bits at $10^9$, 0.00004 to 0.0004 at $10^{12}$.
- **R3** (order primes $>$ mod 7 $>$ mod 10 $>$ mod 3 $>$ mod 30): holds at both scales.

As in rounds 178–179 the finite-size excess over the limit is set by the grid: modulus 7 at $10^{12}$ (0.161) sits above the primes (0.165 only because the primes' value is at a slightly smaller $\lambda$ per step), and for modulus 3 and 30 the discrete law lies below the limit. The small positive remainder over the discrete law ($+0.0002$ to $+0.001$ at $10^{12}$) is of the size round 180 derived for the first constant as the interior conditioning; it was not recomputed for $J$.

## What it says

With the first constant (rounds 178–179) and now the second, the two closed memory constants of the gap sequence behave under restriction to a residue class exactly as the loop principle says: strike the local terms of the modulus and nothing else changes. The gap before last tells a class modulo 3 about 0.026 bits where it tells the primes 0.151; of the primes' second constant, 83 % is the prime 3.

## Validation

[r181_check.py](../r181_check.py): (1) $J_3, J_5, J_7$ by direct enumeration of round 58's formula over all residue triples (no closed form), equal to r58_theory.json to $10^{-12}$, and the ladder's limits recomputed and equal to the stored ones; (2) the raw $J$ of modulus 10, class 1, in $[10^9, 10^9 + 2\cdot10^7)$ recounted from `sympy.primerange` with a plain-Python estimator, equal to the numpy estimator to $10^{-9}$ bits (241,166 triples); (3) the conditional shuffle leaves both pair tables unchanged (asserted) and gives 0.050 bits on that sub-window where the truth is 0, which is the bias the control removes at full size (0.014 bits for modulus 10 at $10^9$, 0.003 at $10^{12}$).
