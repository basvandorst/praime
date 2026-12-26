# h189: source of the model-vs-hull discrepancy reported by h188 (loops 1156–1160, 26 Dec 2026, 08:48 UTC)

Files: `mismatch.py` (from-scratch true hull over the band $z = Y^{0.36} < x \le A$ and over the band extended by $3R(A)$ beyond $A$; per-$x$ model indicator $1[\{Y/x\} \ge a_x]$ with per-$x$ $W$; classification of every mismatch on the top block $(A/2, A]$; `mismatch.json`, `mismatch.log`), `wtest.py` (h188's single-$W$ model against the per-$x$ model and the true counts at five $Y$; `wtest.json`, `wtest.log`), `divtest.log`, `tie.log` (the mismatch lists with distance to the nearest divisor of $Y$ in the block).

## 1. Definitions used (from h129, h133, h139, read)

Point set $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$; strict lower hull (monotone chain, cross product $\le 0$ pops, so collinear points are not vertices); $\alpha = \{Y/x\}$; the model of h133 is the strict-vertex test at $k = 0$ of the lower hull of $\{(k, \lfloor\alpha - k\beta' + k^2\gamma\rfloor) : |k| \le W\}$, $W = 1.5R + 3$, $R = 2x^{3/2}/\sqrt Y$, i.e. the SECOND-order Taylor heights; h139's Theorem 1 turns it into $1[\alpha \ge a(\beta')]$, $a = 1 - \min_{k \le W}(k^2\gamma + \|k\beta'\|)$; Lemma D says the minimiser has $k \le 1.145\gamma^{-1/3}$. h133's `step1.py` skips every $x$ within $W$ of a band end. The identity $(1 - a) + \psi(u) - \psi(u - a) = 1[u \ge a]$ for $u \in [0, 1)$ is exact (checked in the brief and numerically: the three-term sum equals the one-interval count at every $x$, `wtest.json`: `one_interval_perx` $=$ `model_perxW`).

## 2. Finding 1: the $+10$ per block is an artefact of h188's code (computed, proved by inspection)

h188's `fam.py`, function `Vblock`, takes ONE $W = \lfloor 1.145\,\gamma_{\max}^{-1/3}\rfloor + 2$ from the largest $\gamma$ of the block (the smallest $x$) and applies it to every $x$. On the top block $W$ should run from $20$ to $38$ ($Y \approx 10^9$); with $W = 20$ the minimiser is truncated for the upper part of the block, $m_W$ is too large, $a$ too small, and the model declares extra vertices. Measured (`wtest.json`):

| $Y$ | single-$W$ model | per-$x$-$W$ model | true (band) | true (extended) | differing $x$ | share in the upper half of the block | max $k_{\min}$ at them |
|---|---|---|---|---|---|---|---|
| $10^9$ | $482$ | $464$ | $467$ | $466$ | $18$ | $0.94$ | $27$ |
| $10^9 + 7$ | $484$ | $466$ | $467$ | $466$ | $18$ | $0.94$ | $27$ |
| $1\,008\,000\,000$ | $467$ | $461$ | $473$ | $472$ | $6$ | $1.00$ | $23$ |
| $2\cdot10^9$ | $610$ | $590$ | $593$ | $592$ | $20$ | $1.00$ | $33$ |
| $1\,000\,291\,600$ | $478$ | $463$ | $472$ | $471$ | $15$ | $1.00$ | $26$ |

The single-$W$ excess is $+6$ to $+20$ per block, all at $x$ whose true minimiser exceeds $20$: this is h188's "$+10$ (sd $3$)". With the per-$x$ $W$ the model is BELOW the true count by $1$–$12$. Lemma D holds: per-$x$ $W$ by Lemma D ($20$–$38$) and h133's $W = 1.5R + 3$ ($191$–$536$) give the same minimiser and the same indicator at every $x$ of every block tested (`kmin_differs_D_vs_H` $= 0$).

## 3. Finding 2: the divisor deficit is real and is a tie (computed; mechanism derived)

Every remaining mismatch (all with model $= 0$, true $= 1$) has $\alpha = a$ to $4$–$6$ decimals and lies at distance exactly $k_{\min}$ from a divisor $d$ of $Y$ in the block (`tie.log`, `divtest.log`): $x = d \pm k$ with $k$ the deciding offset. Mechanism: the competitor of $b^+(x)$ in the vertex test is $b^+(d)$, and at a divisor $Y/d$ is an integer, so $b^+(d)$ lies exactly on a lattice line one unit above the curve; the second-order Taylor height $\lfloor\alpha - k\beta' + k^2\gamma\rfloor$ at $k = \pm(d - x)$ is $\lfloor n + (\text{cubic term})\rfloor$ and the floor falls on the wrong side when the dropped cubic term $-k^3\delta$ is negative; the exact local hull (h133's `strict_vertex` with exact heights, `local_exact` in `mismatch.json`) agrees with the global truth at every one of these $x$, and the second-order local hull (`local_taylor2`) agrees with the model. So the discrepancy is between the continuous parametrisation and the integers, not between local and global, and not a convention. Count: $0.4$–$0.5$ per divisor of $Y$ in the block (Y $= 1\,008\,000\,000$: $28$ divisors, $-11$; $1\,000\,291\,600$: $13$ divisors, $-9$; $10^9$: $4$ divisors, $-2$; $2\cdot10^9$: $5$, $-2$; $10^9 + 7$: $0$, $0$), matching h188's regression slope $-0.48$ per divisor. The divisor itself is never a model vertex ($\alpha = 0 < a$) and never a true vertex in these blocks (`divisor_true_ext_vertex` $= 0$).

Convention check: the strict monotone chain is the one of h129 ("collinear points are not vertices"); h188's `hullV` uses the same pop condition. No convention difference.

## 4. Finding 3: the band end (computed)

The true hull over the band and the true hull over the band extended by $3R(A)$ beyond $A$ differ by exactly one vertex per block, within $R(A)$ of $A$ (`band_vs_ext_differ_within_RA` $= 1$ at all three $Y$): the endpoint $A$ is a vertex of the band hull and the last interior vertex before it is cut. The model, which assumes points on both sides, matches the extended hull there except for one tie at a divisor ($x = 31\,501$, $Y = 1\,008\,000\,000$, also within $R(A)$). So the band-end effect is $O(1)$ per block, not $O(Y^{1/12})$.

## 5. Consequences (derived)

(a) $V_{\rm block} - \sum_x\Phi(\alpha_x, \beta'_x; \gamma_x) = \theta\,d_{\rm block}(Y) + O(1)$ with $0 \le \theta \le 1$ (measured $0.4$–$0.5$), where $d_{\rm block}(Y)$ is the number of divisors of $Y$ in the block; over the band this is $O(d(Y)) = O(Y^{\varepsilon})$, far below $\mu$ and below any error term in Theorems K, R, S. The three-term form is exact for the model sum (identity of Section 1) and the model sum differs from the true count only at ties created by divisors and at the band endpoint.

(b) Labels: sections 206 and 215 ("three-term form, proved, checked to $10^{-12}$") are right for the model sum; add "$V - \sum\Phi = O(d(Y))$ by divisor ties, $O(1)$ at the band end" where $V$ itself is meant. h133's "0 mismatches" claim was for the second-order Taylor model against the exact local hull OUTSIDE divisors' neighbourhoods at the sampled $x$; at $Y = 10^9$ `step1.py` found $1$–$2$ mismatches per octave, which are these ties.

(c) h188's conclusions stand after the correction in the direction they already drew from the true count: no structured family refutes the every-$Y$ constant; the model count must use a per-$x$ $W$ (or h133's $W = 1.5R + 3$); the "$+10$ unexplained constant" is withdrawn, and the "$-0.48$ per divisor" is the Taylor tie, $O(d(Y))$.

Labels: Finding 1 computed and proved by code inspection; Finding 2 computed with the mechanism derived (the sign rule of the cubic term not proved, the count $\theta \in [0, 1]$ per divisor is a bound by construction: at most two $x$ per divisor and sign, one per side with the deciding $k$); Finding 3 computed; consequences derived.
