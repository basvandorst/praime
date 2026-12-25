# gapH61: the pure-norm half of (V'_hyp): Weyl differencing, what it proves, and the exact open lemma (loops 516–521, fork)

Setting (h53 §3, h57 §1): pure-norm cells are windows of $n = qp'$ of length $L = \sqrt n/(k_1H)$, $N := n \asymp T^2 = Y^{1/3}$, $L \in [N^{1/3}, N^{1/2}]$ (for $H \in [T^{1/3}, 1]$... $H \to \infty$ gives $L \le N^{1/2}/H$),
$$A_c = \sum_{n \in c} a_n\, e(g(n)), \qquad g(n) = 2k_1R\sqrt n,\quad R = \sqrt Y \asymp N^{3/2}, \qquad a_n = \sum_{qp' = n,\ \text{prim., band}} c(\lambda_n, s_{q,p'}; k_1),\ |a_n| \le a'(n) \le d(n).$$
Target (V$'$): $\sum_c |A_c|^2 \ll L^{1-\delta}\sum_n |a_n|^2$.

## 1. Weyl differencing, and the right object (derived)

Per cell, $|A_c|^2 = \sum_{j}|b_j|^2 + 2\,\mathrm{Re}\sum_{h \ge 1}\sum_j b_j\overline{b_{j+h}}\,e(g(n_0 + j) - g(n_0 + j + h))$, $b_j = a_{n_0 + j}$. Taylor inside the cell gives the brief's form $e(-\alpha h + \beta(2jh + h^2))$, $\beta = k_1R/(4n_0^{3/2}) = k_1/(2\lambda_{n_0}) \asymp 1$: a **short-interval** shifted convolution of length $L \ll N^{1/2}$ with a **linear** twist $e(2\beta_c h\,j)$. That object is harder than it needs to be: shifted divisor convolutions in intervals of length $N^{1/2}$ around $N$ are out of reach even untwisted.

Replace the sharp cells by a smooth partition of unity in frequency (the cluster lemma of h53 §2 works verbatim with overlapping smooth cells of length $\asymp 1/H$; Montgomery–Vaughan only needs the cell centres $1/H$-spaced). Then, with $W = w \ast w$ the autocorrelation of the cell weight,
$$\sum_c |A_c|^2 \;=\; \sum_{h} W(h/L)\;\mathcal S(h), \qquad \mathcal S(h) = \sum_{n \asymp N} a_n\,\overline{a_{n+h}}\; e\bigl(g(n) - g(n+h)\bigr), \tag{1}$$
a shifted convolution over the **whole dyadic range** $n \asymp N$ with the **smooth** phase $f_h(n) = g(n) - g(n+h) = -2k_1Rh/(\sqrt n + \sqrt{n+h})$:
$$f_h'(n) = 2\beta(n)\,h \asymp h, \qquad f_h''(n) \asymp h/N, \qquad \beta(n) = \frac{k_1R}{4n^{3/2}} \asymp 1 .$$
Locally $e(f_h(n)) \approx e(\gamma n)$ with $\gamma = 2\beta(n)h$, but $\gamma$ sweeps through $\asymp h$ full turns mod 1 as $n$ runs over the dyadic range. The diagonal $h = 0$ gives $\sum|a_n|^2 \asymp N$. **(V$'$) for the pure-norm cells is equivalent to**
$$\sum_{1 \le h \le L} |\mathcal S(h)| \;\ll\; L^{1-\delta}\,N . \tag{2}$$
Trivially $|\mathcal S(h)| \le \sum|a_na_{n+h}| \asymp N$; (2) asks for a power saving in $\mathcal S(h)$ on average over $h \le L$. Since $L \le N^{1/2}$, any bound $|\mathcal S(h)| \ll N^{1-\delta''}$ uniform in $h \le L$ gives (2) with $\delta = 2\delta''$.

## 2. The plain and main-term parts: proved by van der Corput

Write $a_n\overline{a_{n+h}} = M_h(n) + r_h(n)$ with $M_h$ the smooth main term of the shifted convolution (density$^2$ times the singular series of the band-restricted divisor problem, slowly varying in $n$; $M_h \ll N^{\varepsilon}$) and $r_h$ the fluctuation.

**Lemma A (proved).** For $1 \le h \le L \le N^{1/2}$ and any smooth $M$ with $M^{(j)} \ll N^{\varepsilon - j}$: $\sum_{n \asymp N} M(n)\,e(f_h(n))\,w(n/N) \ll N^{\varepsilon}\bigl((hN)^{1/2} + (N/h)^{1/2}\bigr)$.
Proof: second-derivative test with $\lambda_2 \asymp h/N$: $N\lambda_2^{1/2} + \lambda_2^{-1/2}$; partial summation absorbs $M$. $\square$

Hence the main-term part of (2) is $\sum_{h \le L}((hN)^{1/2} + (N/h)^{1/2}) \ll L^{3/2}N^{1/2} + N^{1/2}L^{1/2} \ll L^{1-\delta}N$ for every $\delta < 1/2 - \frac{\log L}{2\log N}\cdot$, in particular for all $\delta \le 1/4$ when $L \le N^{1/2}$: **the plain-weight case ($a' \equiv 1$) of (V$'$) is proved outright, with room $(L/N)^{1/2} \le N^{-1/4}$.** Numerically (`decomp.py`, plain weights, $N \approx 1800$–$2850$, $L = 30, 100$): $\max_h |\mathcal S_{\rm plain}(h)|/\sqrt{hN} = 0.68$–$0.78$, exactly the van der Corput scale.

**Part (C) of the brief (resonant $h$) is void in this formulation**: the "resonances" $\|2\beta_ch\| < 1/L$ of the per-cell picture are the stationary points $f_h'(n) \in \mathbb Z$ of the long sum; Lemma A counts them ($\asymp h$ stationary points of amplitude $(N/h)^{1/2}$ each: $(hN)^{1/2}$). No Diophantine case distinction on $\beta_c$ is needed.

**Part (B) (major arcs)** is likewise absorbed: the main term of the shifted convolution is $M_h(n)$ and Lemma A bounds its twisted sum for every $h$ at once.

## 3. The fluctuating part: the exact open lemma (gap)

**Lemma SC$^{\ast}$ (needed, not proved).** For $1 \le h \le L \le N^{1/2}$,
$$\sum_{n \asymp N} r_h(n)\,e(f_h(n))\,w(n/N) \ll N^{1 - \delta''}, \qquad r_h(n) = a'(n)a'(n+h) - M_h(n),$$
with the smooth phase $f_h$ of §1 ($f_h' \asymp h$, $f_h'' \asymp h/N$), uniformly in $h$ (or on average over $h \le L$).

Why nothing in print covers it (recalled; confidence in brackets):
- Duke–Friedlander–Iwaniec, *A quadratic divisor problem* (1994) [high on the shape, medium on exponents]: weights $f(m, n)$ with $f^{(i,j)} \ll P^{i+j}X^{-i}Y^{-j}$, error $\ll P^{5/4}(X + Y)^{1/4}(XY)^{1/4 + \varepsilon}$; with $X = Y = N$ nontrivial only for $P \ll N^{1/5}$. Our weight $e(f_h(n))$ has $P \asymp hN \ge N$: far outside.
- Motohashi 1994, Jutila 1996 (spectral) [high on existence, medium on the dependence]: the error is a spectral sum against the Mellin-type transform of the weight; for $e(f_h)w$ the transform localises at spectral parameter $t \asymp f_h'(n)\,n \asymp hN$ and the resulting bound is $\gg N^{1/2}(hN)^{1/2}N^{\varepsilon} \ge N^{1 + \varepsilon}$: trivial. The oscillation is at the critical scale for the spectral method as well.
- Elementary (hyperbola) route: opening $a'(n) = \sum_{q_1p_1 = n}$, $a'(n+h) = \sum_{q_2p_2}$ with $q_i \le \sqrt{2N}$ leaves inner sums over $p_1$ in a progression mod $q_2'$ with phase second derivative $\asymp q_1^2q_2'^2h/N$, which exceeds $1$ as soon as $q_1q_2' > (N/h)^{1/2}$: van der Corput fails there, and the small-$q$ range alone is a vanishing proportion of the terms. Not a route.
- The per-cell (short-interval, linear-twist) formulation of h53/h57 is strictly harder than Lemma SC$^{\ast}$ and should be retired.

Scale analysis (why it is critical): the undifferenced sum $S(\theta) = \sum_{n \asymp N}a'(n)e(g(n) + \theta n)$ has $g'' \asymp 1$, self-dual under Poisson/Voronoi (the dual length is again $\asymp N$), and $\sum_c|A_c|^2 \approx L\int_{|\theta| \lesssim 1/L}|S(\theta)|^2d\theta$. The target (2) is equivalent to $|S(\theta)|^2 \ll L^{1-\delta}N$ on average over $|\theta| \le 1/L$, i.e. $|S| \ll N^{3/4}L^{(1-\delta)/2}$ on average. Pointwise, the best exponent pairs give $|S(\theta)| \ll N^{0.812}$ (Huxley's pair) for the plain sum, and $N^{5/6}$ from $(1/6, 2/3)$: a pointwise bound would need $N^{3/4 - }$, beyond exponent-pair technology. **The averaging over $\theta$ (equivalently over the shift $h$) is therefore essential, and that is what Lemma A exploits for the smooth part; for the arithmetic fluctuation the same averaging has to be used inside a shifted-convolution estimate.** Equivalently: Lemma SC$^{\ast}$ is a mean-square statement for divisor-weighted exponential sums at the critical scale over short $\theta$-windows, a cousin of the fourth-moment-type estimates for $\sum d(n)e(X\sqrt n)$. I do not know a theorem that gives it.

## 4. The $s$-dependent part

$a_n = \sum_{qp' = n}\bigl(\bar c(\lambda_n) + \tilde c(\lambda_n, s_{q,p'})\bigr)$. In (1) the $\bar c\bar c$ part is §2–§3 with weights $a'(n)a'(n+h)\bar c(\lambda_n)\bar c(\lambda_{n+h})$ (smooth factors, harmless). The cross and $\tilde c\tilde c$ parts are shifted convolutions over the quadric pair $(q_1p_1, q_2p_2) = (n, n+h)$ weighted by $\tilde c(s_{q_1,p_1})$, $\tilde c(s_{q_2,p_2})$, $s = \overline{p'}/q$. Their main term vanishes iff the roots $\overline{p_1}/q_1$ (resp. the pair) are equidistributed along the quadric at fixed $h$: for fixed $(q_1, q_2)$ the condition $q_2p_2 - q_1p_1 = h$ makes $p_1$ run over a progression mod $q_2'$, and $\overline{p_1}\bmod q_1$ over a progression's inverses: an incomplete Kloosterman sum over $p_1$ in an interval of length $N/(q_1q_2')$ modulo $q_1$, with saving by Weil iff $N/(q_1q_2') \ge q_1^{1/2 + \varepsilon}$, i.e. $q_1^{3/2}q_2' \le N^{1 - \varepsilon}$. Since $q_i \le \sqrt{2N}$, this fails for the largest $q$'s (a positive proportion of the pairs with $q_1q_2 \asymp N$). So even the **main term** of the $\tilde c$-part is not controlled by Weil alone (needs the delta/spectral treatment of Kloosterman fractions on the quadric), and its fluctuating part is Lemma SC$^{\ast}$ with Kloosterman weights. Status: **open**, as h53/h57 said; the obstruction is now located (large $q_1, q_2$).

Numerically the $\tilde c$-part is invisible: h57's proxy weights $a'(n)\bar c(\lambda_n)$ already give the full square-root cancellation (table below), and section 75 found the true variance at the independence level up to the Farey factor, so the $s$-dependent part does not spoil (2) in the data.

## 5. Numerics (`decomp.py`, $k_1 = 1$, weights $a'(n)\bar c(\lambda_n;1)$, $n$ from $\lambda = 0.3$ to $6$)

| $Y_0$ | $N$ | $L$ | cells | sharp: total / diag | resonant-$h$ part | rest | long form: $\sum_{h \le L}\lvert\mathcal S(h)\rvert$ / diag | mean $\lvert\mathcal S(h)\rvert/\sqrt N$ | plain: $\max\lvert\mathcal S\rvert/\sqrt{hN}$ |
|---|---|---|---|---|---|---|---|---|---|
| $10^9$ | 1799 | 30 | 59 | 0.965 | $-0.99$ | $-2.4$ | 0.66 | 0.052 | 0.68 |
| $10^9$ | 1799 | 100 | 17 | 0.672 | $-0.51$ | $-31$ | 2.6 | 0.059 | 0.68 |
| $1.37\cdot10^9$ | 1998 | 30 | 66 | 1.093 | $1.7$ | $8.5$ | 0.63 | 0.054 | 0.78 |
| $1.37\cdot10^9$ | 1998 | 100 | 19 | 1.563 | $3.0$ | $59$ | 2.5 | 0.061 | 0.78 |
| $4\cdot10^9$ | 2854 | 30 | 95 | 0.952 | $-2.6$ | $-5.8$ | 0.55 | 0.062 | 0.68 |
| $4\cdot10^9$ | 2854 | 100 | 28 | 1.279 | $3.9$ | $45$ | 2.1 | 0.069 | 0.68 |

(diag $= \sum|a_n|^2 = 96, 110, 175$.) Reading: the resonant-$h$ part is at most 3 % of the diagonal (part (C) is void, as §2 says); the off-diagonal is dominated by non-resonant $h$ at the few-cell level and is noise ($L = 100$ rows have 17–28 cells); in the long form every $|\mathcal S(h)|$ is $\approx 0.06\sqrt N$, i.e. $\sqrt N\cdot\text{mean}|a|^2$, full square-root cancellation, and $\sum_{h \le L}|\mathcal S(h)|$ is $0.6$–$2.6$ times the diagonal against the trivial $L$ times: the data satisfy (2) with $\delta \to 1$. The plain-weight column confirms Lemma A's scale.

## Status table

| item | label |
|---|---|
| (1): sharp cells $\to$ long shifted convolution with smooth phase $f_h$, $f_h' \asymp h$, $f_h'' \asymp h/N$ | derived (smooth cells; cluster lemma unchanged) |
| per-cell short-interval linear-twist formulation (h53 §3, h57 §2) | superseded: strictly harder object |
| (2) $\Leftrightarrow$ pure-norm (V$'$) | derived |
| Lemma A: main-term / plain-weight part | proved (van der Corput); room $(L/N)^{1/2}$ |
| parts (B), (C) of the brief | void in the long form (absorbed in Lemma A) |
| Lemma SC$^{\ast}$: fluctuating part | gap; not covered by DFI ($P \asymp hN$), spectral methods (critical scale) or the hyperbola method |
| $\tilde c$-part | open; obstruction located at $q_1^{3/2}q_2' > N^{1-\varepsilon}$ |
| pure-norm half of (V$'_{\rm hyp}$) | **reduced to Lemma SC$^{\ast}$**; not proved |
| square-root cancellation in the data; plain scale $(hN)^{1/2}$ | computed |
