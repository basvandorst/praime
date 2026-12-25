# gapH53: statement (V) for the disc, cluster form, what is proved and the exact obstruction (loops 478–483, fork)

Setting: disc, $t = |v| = \sqrt n$, $\tau_v = 0$, $E_v(r) = F_v(G \bmod 1, s_vG \bmod 1)$ with $G = rt$ (h49 Lemma 1), $F_v(x, y) = \sum_k \hat c_v(k)\,e(k_1x + k_2y)$, so
$$E_v(r) = \sum_{k \in \mathbb Z^2} \hat c_v(k)\, e(r\,\xi_{v,k}), \qquad \xi_{v,k} = t(k_1 + k_2s_v) = \frac{k_1 n + k_2 N_v}{\sqrt n}.$$
$\hat c_v(k) \ll (1 + |k|)^{-3/2}$ (indicator of a region of $\mathbb T^2$ bounded by finitely many curved arcs, h42), $\sum_k |\hat c_v(k)|^2 \le 1$, and the $L^2$-tail beyond $|k| > Q$ is $\ll Q^{-1}$ (finite perimeter).

## 1. Exact second moment over a smooth window (proved)

Let $w_R(r) = H^{-1}\phi((r - R)/H)$ with $\phi \ge 0$, $\int\phi = 1$, $\hat\phi$ supported in $[-1, 1]$. With $S(r) = \sum_v (E_v(r) - \hat c_v(0))$,
$$\int |S(r)|^2 w_R(r)\,dr = \sum_{(v,k) \ne (w,l),\ k, l \ne 0} \hat c_v(k)\overline{\hat c_w(l)}\;\hat\phi\bigl(H(\xi_{v,k} - \xi_{w,l})\bigr)\; e\bigl(R(\xi_{v,k} - \xi_{w,l})\bigr) \;+\; \sum_{v, k \ne 0} |\hat c_v(k)|^2 .$$
The diagonal is $\le D \asymp T^2$. The off-diagonal form $B_R$ runs over **near-resonant pairs** $|\xi_{v,k} - \xi_{w,l}| \le 1/H$ and carries the phase $e(R(\xi - \xi'))$, in which $R(\xi - \xi')$ ranges over $[-R/H, R/H]$, $R/H \gg 1$.

**Correction to the brief.** The brief dropped this phase and located the cancellation in the phases of $\hat c_v(k)$ through $s_v$. That cannot be the mechanism: $\hat c_v(k_1, 0) = c(\lambda_v, s_v; k_1) := \int_0^1 e(-k_1\varphi)\,P_{s_v}(\lambda_v, \varphi)\,d\varphi$ (the $y$-shift drops out), and its mean over $s$,
$\bar c(\lambda; k_1) = \int_0^1 e(-k_1\varphi)\,P(\text{edge} \mid \lambda, \varphi)\,d\varphi$, is **not zero**: $P(\text{edge}\mid\varphi)$ runs from $0$ to $1$ as $\varphi$ runs over $[0, 1)$ (`cbar.py`: $|\bar c(\lambda; 1)| = 0.118, 0.198, 0.190, 0.123, 0.047$ at $\lambda = 0.5, 1, 2, 3, 5$; the same code reproduces $P_{\rm edge} = 1 - \lambda/4$ to $4\cdot10^{-4}$ for $\lambda \le 2$). Without the $R$-phase the near-norm pair sum would be $\asymp |\bar c|^2 T^3/H$, not $o(T^3/H)$. So the reciprocity-plus-Weil argument over near-norm pairs, as proposed, does not address (V); the cancellation is in $e(R(\xi - \xi'))$.

Same-norm exact resonances ($\xi = \xi'$, $|v| = |w|$, $v \ne w$): phase $1$, contribution $\le \sum_{n \le 4T^2} r_2^{\ast}(n)^2 \ll T^2\log T = o(T^3/H)$: harmless (proved).

## 2. Cluster form (proved) and the reduction to short sums

Cut the frequency line into cells $c$ of length $1/H$. For $\xi$ in cell $c$ with centre $\xi_c$, $e((r - R)\xi) = e((r - R)\xi_c)\,e((r - R)(\xi - \xi_c))$ with $|(r - R)(\xi - \xi_c)| \le 1$ on the support of $w_R$, and expanding the last factor in its Taylor series each term is a large-sieve sum over the cell centres (spacing $1/H$, window length $H$). Hence (Montgomery–Vaughan, constants absorbed)
$$\int |S|^2 w_R \;\ll\; \sum_m \frac{1}{m!}\sum_c |A_c^{(m)}|^2, \qquad A_c^{(m)} = \sum_{(v,k):\ \xi_{v,k} \in c} \hat c_v(k)\,(H(\xi_{v,k} - \xi_c))^m\, e(R\,\xi_{v,k}),$$
and $(V) \Longleftarrow (V')$: $\sum_c |A_c^{(m)}|^2 = o(T^3/H)$ for $m = 0, 1, \dots$ (the $m \ge 1$ terms are the $m = 0$ term with bounded modified weights). Trivially $|A_c| \le \sum_{\xi \in c}|\hat c|$ and $\sum_c |A_c|^2 \le \max_c \#c \cdot \sum |\hat c|^2 \asymp (T/H)\,T^2 = T^3/H$: **the trivial bound is exactly the threshold of (V); no logarithm** (the Montgomery–Vaughan log of section 80 came from weighting single frequencies by their local gaps; cells remove it). Any saving $\sum_c |A_c|^2 \le (T/H)^{1-\delta}\,T^2$ proves (V). This is the honest content: (V) is the statement that the sum of $\sim T/H$ terms in a frequency cell has a power saving on average over cells.

## 3. The pure-norm cells ($k_2 = l_2 = 0$)

For $k = (k_1, 0)$, $\xi = k_1\sqrt n$, and a cell is a window of $n$ of length $L = 2T/(k_1H) \ge T^{2/3}$:
$$A_c = \sum_{n \in [n_0, n_0 + L)} a_n\, e(k_1 R\sqrt n), \qquad a_n = \sum_{|v|^2 = n\ \text{primitive}} c(\lambda_n, s_v; k_1), \quad |a_n| \le r_2^{\ast}(n).$$
Taylor at $n_0$: $k_1R\sqrt{n_0 + j} = k_1R\sqrt{n_0} + \alpha j - \beta j^2 + O(T/(k_1^2H^3))$ with $\alpha = k_1R/(2t_0)$ and
$$\beta = \frac{k_1 R}{8 t_0^3} = \frac{k_1}{8\lambda_{n_0}} \asymp 1 .$$
So $A_c$ is a **weighted Gauss sum of length $L$ with a quadratic coefficient of order one**, the critical scale of section 80 in its $L^2$-over-cells form; the cubic term is $\le 1$ for $H \ge T^{1/3}$ and harmless below. What a proof needs: $|A_c| \ll L^{1-\delta}$ for all cells outside a set of relative measure $\ll L^{-\delta'}$ (bad cells are where $\beta$ is within $L^{-2+\varepsilon}$ of a rational with denominator $\le L^{\varepsilon}$; since $n_0 \mapsto \beta$ is smooth and monotone, they are a $\ll L^{-1+3\varepsilon}$ fraction of the cells and may be bounded trivially).

Weyl differencing: $|A_c|^2 \le L\sum_{|h| < L}\bigl|\sum_j a_{n_0+j}\overline{a_{n_0+j+h}}\,e(2\beta hj + O(h^2\beta))\bigr|$. Decompose $c = \bar c(\lambda) + \tilde c(\lambda, s)$ ($\tilde c$ of mean zero in $s$). The $\bar c$-part has weights $r_2^{\ast}(n)\bar c(\lambda_n)$ and needs

**Lemma SC (not proved by us).** Uniformly for $1 \le |h| < L$ and $\gamma \in \mathbb R$: $\sum_{j \le L} r_2^{\ast}(j + n_0)\,r_2^{\ast}(j + n_0 + h)\,e(\gamma j) = \mathfrak S(h)\,\sum_j e(\gamma j) + O(L^{1-\delta})$ (main term $\ll \min(L, 1/\|\gamma\|)$).

Since $r_2(n) = 4\sum_{d \mid n}\chi_4(d)$ this is the binary additive divisor problem for $d_{\chi_4}$ with an additive twist, equivalently the count of $(\alpha, \beta) \in \mathbb Z[i]^2$ on the $(2,2)$-quadric $N(\alpha) - N(\beta) = h$ with weight $e(\gamma N(\beta))$. Recalled, medium confidence: the untwisted version with power saving uniform in $h$ is classical (Motohashi for $d(n)d(n+h)$; Kloosterman/spectral methods for coefficients of theta series), and the twisted version is within the delta method's range when $\gamma$ is on a major arc; the minor-arc case needs an argument. The $\tilde c$-part needs in addition the equidistribution of the roots $s_v$ along the same shifted convolution (section 72's reciprocity turns it into Kloosterman fractions, but now inside a shifted convolution with the quadratic twist). Status of the pure-norm part of (V): **reduced to Lemma SC (and its $\tilde c$-twin); not proved.**

Numerically there is nothing to fear (`cell_sums.py`, weights $r_2^{\ast}(n)\bar c(\lambda_n)$, $k_1 = 1$, $R = uT^3$, $u \in \{1, 1.37, 1.9\}$, cells $L = 2T/H$):

| $T$ | $H = T^{1/3}$: $L$, $\sum_c|A_c|^2 / \sum|a_n|^2$ | $H = T^{1/2}$: $L$, ratio |
|---|---|---|
| 50 | 27, $0.90$–$0.98$ | 14, $0.98$–$1.01$ |
| 100 | 43, $1.00$–$1.02$ | 20, $0.97$–$0.99$ |
| 200 | 68, $0.98$–$1.01$ | 28, $0.99$–$1.01$ |
| 400 | 108, $0.98$–$1.00$ | 40, $0.98$–$1.00$ |

Ratio $1$ means full square-root cancellation inside every cell on average (phases random); the ratio to the trivial bound is $1/L$. So for the pure-norm part the truth is $\sum_c|A_c|^2 \asymp T^2$, i.e. $\mathrm{Var} \asymp T^2$ regardless of $H$, as section 75 found for long windows. $B_R = \sum_c|A_c|^2 - \sum|a_n|^2$ is at noise level: $|B_R| \le 0.1\sum|a_n|^2 \ll T^2 \ll \sqrt{T^3/H}$.

## 4. The mixed cells ($k_2 \ne 0$) and Hypothesis M

For $k_2 \ne 0$, $R\,\xi_{v,k} = k_1R\sqrt n + k_2 R N_v/\sqrt n$, so the cell sums are
$$A_c = \sum_{v \in c} \hat c_v(k)\; e\bigl(a|v| + b\,N_v/|v|\bigr), \qquad (a, b) = (k_1R,\ k_2R),$$
the shape of section 79's $W(a, b)$, but with multipliers $a, b \asymp R = T^3$ instead of fixed $(a, b)$, and restricted to a cell. Call the needed statement $M_R$: $\sum_c |A_c|^2 = o(T^3/H)$ for these cells. It is not Hypothesis M (fixed multipliers, integer radii); the two problems share the sum's shape, not its range. $e(bN_v/|v|) = e(k_2 N_v\{R/\sqrt n\})$ couples the root $N_v \in [0, n)$ to the fractional part of $R/\sqrt n$; no reciprocity applies because the multiplier $R/\sqrt n$ is not an integer.

Duke–Friedlander–Iwaniec, *Bilinear forms with Kloosterman fractions* (1997; recalled, medium confidence on the exponents): $\sum_{m \sim M}\sum_{n \sim N}\alpha_m\beta_n e(a\bar m/n) \ll \|\alpha\|\|\beta\|\,(|a| + MN)^{3/8}(M + N)^{11/48 + \varepsilon}$, nontrivial only when $|a| \ll (MN)^{1 + c}$ with $M, N$ not too unbalanced. Our multipliers are $\asymp T^3$ against $MN \asymp T^2$ and the phase is not a Kloosterman fraction; DFI does not cover $M_R$ (nor Hypothesis M of section 79, whose fractions have numerators $\asymp bT$ with $M, N \asymp T$: there $(|a| + MN)^{3/8}(M+N)^{11/48} \asymp T^{3/4 + 11/48} = T^{0.98} < T$: a saving of $T^{0.02}$ only if the sum could be put in bilinear form, which the $\sqrt n$ weight prevents).

## 5. Conditional theorem and status

**Theorem (conditional).** Assume (V'): for every fixed $k \ne 0$, $\sum_c |A_c^{(m)}(k)|^2 \le (T/H)^{1-\delta}T^2$ for some $H = H(R) \to \infty$, $H = o(R^{1/3})$. Then for **every** real $r$, $f_0(\mathrm{disc}_r) = (4I/\pi)\,r^{2/3}(1 + o(1))$, $4I/\pi = 3.45368$. Proof: section 2 gives (V), Theorem L (section 80) and the mean theorem (sections 70, 72) give the rest.

| statement | status |
|---|---|
| window second moment $=$ near-resonant bilinear form with phase $e(R(\xi - \xi'))$ | proved (identity) |
| brief's mechanism ($\hat c$ phases cancel) | refuted: $\bar c(\lambda; k_1) \ne 0$ |
| same-norm exact resonances $o(T^3/H)$ | proved |
| cluster large sieve: (V) $\Leftarrow$ (V'), no logarithm | proved |
| pure-norm cells: weighted Gauss sums, $\beta = k_1/(8\lambda)$ | derived |
| pure-norm part of (V) | reduced to Lemma SC (twisted shifted convolution of $r_2^{\ast}$); open |
| mixed cells: $M_R$ | open; not Hypothesis M; not covered by DFI |
| cell sums have square-root cancellation | computed, $T \le 400$ |
| pointwise disc theorem | conditional on (V') |

Assessment: the pointwise disc theorem is now two sharply posed exponential-sum statements over frequency cells, each with trivial bound exactly at threshold and square-root cancellation in the data. The pure-norm one is a twisted binary additive divisor problem for $r_2$ at the critical quadratic scale: accessible to known methods with real work; the mixed one has no method we know.
