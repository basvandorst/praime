# One universal cross profile predicts the two-dimensional self-dual map at a new scale: registered, 4/4 pass with power

Scratch of the fork (no git). Files: `lattice.py` (lattice column sums with 16 prime groups), `analyze.py` (profile, prediction, measurement, group bootstrap),
`train.npz`/`train.log` (training lattice), `sanity21161.npz` (old-scale sanity cell), `PREDICTION.txt` (registered 17:22:10 UTC, before any Legendre symbol of a test prime at $M = 400000$),
`predictions_M400000.log`, `test400000.npz`/`test.log` (test lattice, 19481 primes), `verdict_M400000.log`.

## Construction

Sixth-octave lattice: cells $x_i = x_0 2^{i/6}$ of primes $p \equiv 1 \pmod 4$, $k$-bins $n = \lfloor 6\log_2(k/x_0)\rfloor$ for odd squarefree $k$. Cross profile
$$F(a, b) = \frac{E_k[S_iS_j - \delta_{ij}P_i]}{\sqrt{N_iN_j}}, \qquad a = n - i,\ b = n - j,$$
pooled over all training cell pairs and $k$-bins with the same offsets. Hypothesis H: $F$ depends only on $(a, b)$ (universality in modulus over prime size, the 9jj law for pairs of cells). Exact identity used: for cells $A, B$ the 9cc pair term is $\sum_k w(k)\,[S^A_kS^B_k - \delta_{AB}P^A_k]$, so a test cell is a union of lattice cells and its prediction is $A_{\rm pred} = \mathrm{Den}^{-1}\sum_n w_n\sum_{i \in A, j \in B}\sqrt{N_iN_j}\,F(n - i, n - j)$ using only the prime counts of the test cells, the window and the training profile; $f = (A - \mathrm{kern})/W^2$ in the 9cc kernel units (plateau $-1$, random columns $+1.00$, kernel law $0$).

Training: 10 cells on $[10^5, 3.17\cdot10^5)$ (8886 primes), $k \le 3\cdot10^6$. Sanity at the old scale, $M = 21161$, cell $[0.4, 0.713)M$: predicted $+1.446 \pm 0.079$, measured $+1.491 \pm 0.546$ (9cc's $[0.4, 0.7)$ cell: $1.76 \pm 0.34$).

## Registered test at $M = 400000$ (lattice $x_0 = 0.2M$)

| cell | $N$ | predicted $f$ | measured $f$ | pull |
|---|---|---|---|---|
| $[0.4, 0.713)^2$ | 5067 | $+1.596 \pm 0.103$ | $+1.533 \pm 0.152$ | $-0.34$ |
| $[0.713, 1.008)^2$ | 4620 | $+0.284 \pm 0.185$ | $+0.328 \pm 0.293$ | $+0.13$ |
| $[0.4, 0.713) \times [1.008, 1.425)$ | 5067, 6376 | $-0.760 \pm 0.188$ | $-0.820 \pm 0.147$ | $-0.25$ |
| $[0.2, 0.4)^2$ | 3418 | $+0.787 \pm 0.067$ | $+0.740 \pm 0.130$ | $-0.32$ |

Clause (1), each within 2 combined s.e.: **pass, 4/4** (largest pull 0.34). Clause (2), sign pattern $(+, +, -, +)$: **pass**. Refutation ($> 4$ s.e.): not triggered. Power: the predictions are far from both reference values (random columns $+1.00$, kernel law $0$) in three cells; the off-diagonal cell ($-0.76$ predicted, $-0.82$ measured, s.e. $0.15$) excludes both alternatives by more than $5$ s.e., the $[0.4, 0.713)^2$ cell excludes them by more than $3.5$ s.e. The 9cc pattern at $M = 21161$ (diagonal $+1.76$, next diagonal cell $-0.28 \pm 0.53$, off-diagonal $-0.85$, $[0.2, 0.4)^2$ $+0.69$) is reproduced at a scale 19 times larger from a profile trained at a third scale.

Errors: group bootstrap (16 random prime groups per cell, 200 resamples, resample baseline $\sum_g m_g^2 P_g$) on both the training profile and the measurement; the four pulls are all below $0.35$, which suggests the bootstrap errors are somewhat conservative. Unmapped offsets (test cell pairs 10 lattice steps apart, beyond the 9-step training span) carry $6\,\%$ of the weight of the off-diagonal cell and were set to the random-column value.

## Reading

The two-dimensional self-dual map of 9cc is one function $F(a, b)$ of the two modulus-to-prime ratios, measured once at $10^5$ and transferable to $2\cdot10^4$ and $4\cdot10^5$. In particular the map does not depend on $M$ except through the window, which settles the $M$-dependence question of 9cc (constant versus $1/\ln M$ was not separable there): within these errors the profile is scale-free over a factor $20$ in $M$.

Labels: identity proved; universality H registered and passed (4/4 with power); the sanity cell computed. Side note (out of scope): the training profile's diagonal $F(a, a)$ is the 9jj $V(r)$; its off-diagonal $F(a, b)$, $a \ne b$, is a new object (cross-cell column covariance) that was not examined bin by bin here.
