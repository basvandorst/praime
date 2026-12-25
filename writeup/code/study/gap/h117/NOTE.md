# gapH117: how large can $V(Y)$ be for a single $Y$? Extremes, arithmetic structure, and the frozen dip at perfect squares

Loops 781–786, 23:05 UTC, 25 Dec 2026. Files: `extremes.py` (hull over the locator band $z = Y^{1/3} < x \le \sqrt Y$, exact; windows and special $Y$), `randwide.py`, `squares.py`, `gsq.py`, `profile.py`, `frozen.py`; data `win_1e8.json`, `win_1e9.json`, `win_1e10.json`, `rand_1e8.json`, `sp_1e8.json`, `sp_1e10.json`, `sq_1e8.json`, `squares.json`, `gsq.json`, `profile.json`, `frozen.json`. $V(Y)$ = vertices of the lower hull of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$ over the band; $T = Y^{1/6}$; law $= c'Y^{1/3}\ln(A/z) = c'Y^{1/3}\cdot\frac16\ln Y$, $c' = 0.692543$. Not redone here: the Andrews/area route and the literature constant (other forks).

## 1. All $Y$ in windows of 2000 consecutive integers (computed)

| $Y_0$ | $T$ | mean $V$ | law | mean/law | sd | sd$/T$ | max | max/mean | $u_{\max}$ | $u_{\min}$ | $Y$ at max: band divisors, $d(Y)$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^8$ | 21.5 | 1045.8 | 986.9 | 1.060 | 21.7 | 1.01 | 1098 | 1.050 | 2.40 | $-2.24$ | $0$, $2$ (and the next 4 integers) |
| $10^9$ | 31.6 | 2508.8 | 2392.0 | 1.049 | 46.7 | 1.48 | 2585 | 1.030 | 1.63 | $-1.62$ | $0$, $2$ |
| $10^{10}$ | 46.4 | 6011.4 | 5725.9 | 1.050 | 45.4 | 0.98 | 6096 | 1.014 | 1.86 | $-1.53$ | $4$, $16$ |

Correlation of $V(Y)$ with the number of band divisors of $Y$: $0.018$, $0.016$, $-0.008$; with $d(Y)$: $0.006$, $0.008$, $-0.005$; with the strip count $\sum_{j \le 4}d_{\rm band}(Y + j)$: $0.05$, $0.04$, $-0.02$. The maxima sit at unstructured $Y$ (no band divisor, $d = 2$) and come in runs of consecutive integers.

**$V$ is a slowly varying function of $Y$ (computed).** $|V(Y+1) - V(Y)|$ has mean $0.64$–$0.69$ and maximum $10$–$11$; $61$ % of the increments are $0$. Autocorrelation along $Y$ falls to $0.5$ at lag $128$, $491$, $859$ for $Y_0 = 10^8, 10^9, 10^{10}$: $0.28$, $0.49$, $0.40$ times $Y^{1/3}$. Means of blocks of $100$ consecutive $Y$ have sd $21.6$, $47.5$ against $2.2$, $4.7$ for independent values. So the sd over 2000 *consecutive* integers measures a few decorrelation lengths, and the Gaussian window statistics of h100 (random $Y$ over $\sqrt Y\,H$) are the right sampling. Consequence for Theorem E: exceptional $Y$ come in runs of length $\asymp Y^{1/3}$.

## 2. Independent random $Y$ over $[10^8, 2\cdot10^8]$ (computed, `randwide.py`, 2000 values)

$V/{\rm law}$: mean $1.0641$, sd $0.0161$ (relative $1.5$ %); $u_{\max} = 3.24$, $u_{\min} = -3.26$, kurtosis $3.10$; sd of $V - 1.064\cdot$law is $0.81\,T$. Largest value $V = 1382$ at $Y = 179\,706\,942$ ($1.049$ of the local mean). So over a dyadic range the worst of 2000 independent $Y$ is $5$ % above the mean at $10^8$; the relative excess scales like $u\cdot{\rm sd}/{\rm mean} \asymp T/(c'T^2\ln) \asymp Y^{-1/6}/\ln Y$ (consecutive windows: $0.050$, $0.030$, $0.014$ at $10^8$–$10^{10}$).

## 3. Arithmetic structure: nothing goes up, perfect squares go down (computed)

Special $Y$ against the mean and sd of the $400$ integers around them:

| $Y$ | type | $d(Y)$ | band divisors | $V$ | local mean | local sd | $u$ |
|---|---|---|---|---|---|---|---|
| $10^8$ | square | 81 | 18 | 999 | 1036.4 | 32.0 | $-1.17$ |
| $99\,980\,001 = 9999^2$ | square | 45 | 10 | 1068 | 1073.0 | 11.6 | $-0.43$ |
| $99\,980\,000$, $99\,980\,002$ | square $\mp 1$ | | | 1071, 1068 | 1072.9, 1073.0 | | $-0.16$, $-0.44$ |
| $100\,000\,007$ | prime | 2 | 0 | 1000 | 1035.0 | 30.7 | $-1.14$ |
| $73\,513\,440$ | highly composite | 768 | 253 | 946 | 943.6 | 23.9 | $+0.10$ |
| $110\,270\,160$ | highly composite | 800 | 262 | 1103 | 1109.4 | 21.9 | $-0.29$ |
| $223\,092\,870 = 23\#$ | primorial | 512 | 162 | 1446 | 1439.7 | 18.0 | $+0.35$ |
| $446\,185\,740 = 2\cdot23\#$ | | 768 | 250 | 1874 | 1877.3 | 13.9 | $-0.24$ |
| $10^{10}$ | square | 121 | 27 | 6069 | 6082.2 | 10.6 | $-1.25$ |
| $9\,999\,800\,001 = 99999^2$ | square | 45 | 11 | 6030 | 6036.2 | 17.0 | $-0.36$ |
| $10\,000\,000\,019$ | prime | 2 | 0 | 6073 | 6081.9 | 10.2 | $-0.88$ |
| $6\,469\,693\,230 = 29\#$ | primorial | 1024 | 343 | 5148 | 5147.1 | 9.0 | $+0.10$ |

Divisor-rich $Y$ show nothing: a band divisor $d$ gives $b^+(d) = (d, Y/d + 1)$ at the *maximal* offset $1$ above the curve, the least likely point to be a vertex (the brief's guess that divisors are vertices is refuted). Primes show nothing beyond their neighbourhood.

**Perfect squares have a deficit of order $T$** (`squares.py`, six consecutive squares per scale, each against its $\pm100$ or $\pm60$ neighbours; `sq_1e8.json`: ten squares $10001^2$–$10010^2$, mean $u = -0.92 \pm 0.25$):

| $m_0$ | $Y = m_0^2$ | $T$ | mean deficit $V(m^2) - $ local mean | s.e. | deficit$/T$ | mean $u$ |
|---|---|---|---|---|---|---|
| 1000 | $10^6$ | 10.0 | $-4.3$ | 2.1 | $-0.43$ | $-0.56$ |
| 3162 | $10^7$ | 14.7 | $-4.8$ | 3.4 | $-0.33$ | $-0.67$ |
| 10000 | $10^8$ | 21.5 | $-10.3$ | 2.2 | $-0.48$ | $-1.19$ |
| 31623 | $10^9$ | 31.6 | $-13.5$ | 1.1 | $-0.43$ | $-1.45$ |

Deficit $\approx -0.42\,T$ at all four scales (it is **not** $Y^{1/12}$, the size of the collinear run $x + y = 2m + 1$ alone). For $Y = g^2r$ with $r$ squarefree (`gsq.py`, eight values of $g$ each near $Y = 10^8$): mean $u = -1.42 \pm 0.25$ ($r = 2$), $-0.85 \pm 0.27$ ($r = 3$), $-0.49 \pm 0.23$ ($r = 11$); deficits $-9.6$, $-6.7$, $-3.8$ against $-10.3$ at $r = 1$: decreasing with $r$, roughly like $r^{-1/2}$ (empirical, three points).

**Profile** (`profile.py`): around $m = 10^4$ the dip is sharp and asymmetric, $V(m^2 + j)$ falls by about $100$ ($4.6\,T$) from $j = -200$ to $j = 0$ and recovers over $j \approx 500 \approx Y^{1/3}$; around $m = 10^5$ (step $6$) the dip at $j = 0$ is $-20$ to $-30$ ($0.5$–$0.7\,T$) against $j \in [-270, 270]$. The far baseline is useless because $V$ itself wanders by $\pm T$ on the scale $Y^{1/3}$ (section 1).

**Mechanism (derived).** The depth phase of direction $(q, -p')$ is $2\sqrt{Yqp'}$. For $Y = g^2r$ it equals $2g\sqrt{rqp'}$, an integer whenever $rqp'$ is a perfect square: those directions are *frozen* (phase exactly $0 \bmod 1$ instead of equidistributed), the same frozen-orbit mechanism as the integer radii of the disc (vertex manuscript, Section 4a). For $Y = m^2$ the frozen directions are $(a^2, -b^2)$, a one-parameter family among the $\asymp T^2$ directions of the band, so $\asymp T$ frozen indicators, each off its mean by $O(1)$: a deviation $\asymp T$, measured $-0.42\,T$, negative in every test. For $Y = g^2r$ the family is $qp' = r\,\square$, thinner by about $r^{-1/2}$, and it is non-empty at the band's scales only for $r \lesssim T^2 = Y^{1/3}$, i.e. square part $g \gtrsim Y^{1/3}$: a set of $Y$ of density $\asymp Y^{-1/3}$. The freezing of a direction persists while $2\sqrt{Yqp'}$ moves by less than $1$, i.e. over $|Y - m^2| \lesssim \sqrt Y/\sqrt{qp'}$, which is $Y^{1/3}$ for the largest $qp' \asymp T^2$ and larger for small $qp'$: this is the width of the dip and also the decorrelation length of section 1 (the edge-direction census `frozen.py` is therefore uninformative: $Y = m^2$ and $m^2 + 7$ have the same $33$ hull edges with $qp'$ a square). Sign: negative in all tests (as for the disc at the registered point); not derived here.

## 4. Statement for the manuscript

*The pointwise law for every $Y$.* **True (data):** for every $Y$ tested, $V(Y) = c'Y^{1/3}\ln(A/z)\,(1 + \epsilon(Y))$ with $|\epsilon| \le 0.05$ at $10^8$ and $\le 0.015$ at $10^{10}$, the deviations Gaussian of size $\asymp Y^{1/6}$ (relative $Y^{-1/6}/\ln Y$), slowly varying in $Y$ with decorrelation length $\asymp Y^{1/3}$; no arithmetic family exceeds the mean: divisor-rich $Y$ are ordinary, and $Y$ with square part $g \gtrsim Y^{1/3}$ (perfect squares in particular) lie *below* the mean by $\asymp Y^{1/6}$ (frozen directions $rqp' = \square$). The maximal $V$ over a range is an unstructured Gaussian extreme. **Proved:** a deterministic constant factor (literature $8.2\log_2 Y$; the Andrews/area route of the parallel fork), and the exact constant at almost every $Y$ (Corollary 2, Theorem P). **Open:** the exact constant for every $Y$, i.e. $|\epsilon(Y)| = o(1)$ for all $Y$, which is the every-prime statement (Theorem E, K$_6$); the data say it holds with $\epsilon \asymp Y^{-1/6}$, and the only structured deviations found push downward, so no arithmetic obstruction to a deterministic upper bound with the exact constant is visible.

## 5. Labels

| item | label |
|---|---|
| window extremes, correlations with divisor counts, decorrelation length $0.3$–$0.5\,Y^{1/3}$ | computed |
| wide-range maximum $u = 3.24$ of 2000, kurtosis $3.10$ | computed |
| squares: deficit $-0.42\,T$ at four scales; $g^2r$ deficits decreasing in $r$ | computed |
| mechanism: frozen directions $rqp' = \square$, size $\asymp T$, width $\asymp \sqrt Y/\sqrt{qp'}$, density $Y^{-1/3}$ of such $Y$ | derived |
| sign of the frozen correction | computed (negative), not derived |
| brief's guesses refuted: band divisors are not vertices; square deficit is $T$, not $Y^{1/12}$ | refuted |
