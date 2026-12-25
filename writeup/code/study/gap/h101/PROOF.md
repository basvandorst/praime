# gapH101: the mixed cells $M_R^{\rm hyp}$ in Kronecker form; lockstep lemma; the pure chain is SC$^{\ast\ast}$, the mixed chain is a different quadric (loops 694–699, fork)

Scope: the mixed-cell half ($M_R^{\rm hyp}$) of the variance bound (V$'_{\rm hyp}$) for the hyperbola hull (GAP_25DEC.md sections 86, 97, 99, 100; LOCATOR_THEOREMS section 7). Files here: `count_pairs.py` (+ `count_pairs_1000000000.json`, `count_pairs_1000000000000.json`), `probe_exact.py`, `probe2.py`, `mixed_families.py` (+ json), `rf_model.py` (+ json), `lockstep_real.py` (+ `lockstep_1000000000_20.json`, `lockstep_10000000000_20.json`). All runs under `ulimit -v 1500000`, `timeout`, `nice`, one core; longest run 80 s (hulls at $Y = 10^{10}$).

## 0. Notation and the window

Directions $v = (q, p')$ primitive, slope $\sigma_v = p'/q \in [1, Y^{0.18})$, $n_v = qp'$, $h_v = 2\sqrt{n_v}$, $G_v(r) = rh_v = 2\sqrt{Yn_v}$ with $r = \sqrt Y$, $\lambda_v = 2n_v^{3/2}/R$, $\bar p' = p'^{-1} \bmod q$, $s_v = \bar p'/q$, $T = Y^{1/6}$. Direction set as in h62/h64: $\lambda \in [0.3, 6]$. Edge indicator $E_v(r) = F_v(\{G_v\}, \{\lfloor G_v\rfloor s_v\})$, Fourier modes $k = (k_1, k_2)$ with frequencies $\xi_{v,k} = h_v(k_1 + k_2s_v)$ (smooth form, sections 86/97).

The window is $r \in [R, R + H]$, $H \to \infty$, $H = o(T)$: this is the regime of Theorem L$_{\rm hyp}$ (section 80: $H = o(R^{1/3}) = o(T)$), and (V) asks $\mathrm{Var} = o(R/H) = o(T^3/H)$; the cluster large sieve (section 86) reduces it to (V$'$): $\sum_c|A_c|^2 \le (T/H)^{1 - \delta}D$ with cells of length $1/H$. In $Y$-units the window is $[Y, Y + 2RH]$, of length between $Y^{1/2}$ and $Y^{2/3}$. **Two different $\theta$'s** (correction to the brief): Theorem P's $\theta > 7/12$ is the length $Y^\theta$ of the interval over which "almost every prime" is averaged (Huxley supplies the primes); the variance window's $Y$-length exponent lies in $(1/2, 2/3)$ and is unrelated to $7/12$. There is no "$\theta \in (7/12, 2/3)$ gap": every window admitted by Theorem L has a non-empty resonant band (Proposition 6).

## 1. Kronecker form of all frequencies (proved)

**Lemma 1.** For every mode $k$,
$$\xi_{v,k} = 2\sqrt{n_v}\,(k_1 + k_2\bar p'/q) = \frac{2m_{v,k}}{\sqrt{n_v}} = 2a_{v,k}\sqrt{\sigma_v}, \qquad m_{v,k} = k_1n_v + k_2p'\bar p' \in \mathbb Z,\quad a_{v,k} = k_1q + k_2\bar p' \in \mathbb Z.$$
*Proof.* $\sqrt{n}\,\bar p'/q = \sqrt{qp'}\,\bar p'/q = \bar p'\sqrt{p'/q} = p'\bar p'/\sqrt{qp'}$. $\square$ Checked to $10^{-13}$ on all 27 182 directions at $Y = 10^{12}$ for $k = (1,0), (0,1), (1,1), (2,-1)$ (`count_pairs.py`).

So every frequency is twice an integer times the square root of a slope; the pure modes are $a = k_1q$ ($m = k_1n$), the mixed ones have $a \not\equiv 0 \pmod q$. The phase at the window's start is $R\,\xi_{v,k} = a_{v,k}G_v/q = m_{v,k}G_v/n_v$: the floor-coupled Kloosterman phase of section 97 in one line.

**Lemma 2 (resonance integer).** For two modes $(v, k)$, $(w, l)$ with $a = a_{v,k}$, $a' = a_{w,l}$,
$$\xi_{v,k} - \xi_{w,l} = \frac{2M}{q_vq_w\,(a\sqrt{\sigma_v} + a'\sqrt{\sigma_w})}, \qquad M = a^2p'_vq_w - a'^2p'_wq_v \in \mathbb Z.$$
*Proof.* $a^2\sigma_v - a'^2\sigma_w = M/(q_vq_w)$; divide by $a\sqrt{\sigma_v} + a'\sqrt{\sigma_w}$. $\square$ (Identity exact in floating point on 194 326 pairs.)

Consequences. (i) Exact resonance $\iff M = 0 \iff a^2\sigma_v = a'^2\sigma_w$; then $n_vn_w$ is a square. (ii) Near-resonance $|\Delta\xi| < 1/H$ $\iff$ $|M| < q_vq_w(a\sqrt{\sigma_v} + a'\sqrt{\sigma_w})/(2H)$. The right side is $\asymp T^2\cdot\sqrt{n}/H \asymp T^3/H$ for typical pairs, so $M$ ranges over $\asymp T^3/H$ integers: **there is no dichotomy at the window scale**, unlike the integer-radius problem of sections 127–128 (where the relevant quantity was a quadratic form in the mode and the gap $\ge 1/(\ldots\sqrt n)$ matched the scale). The minimal non-zero spacing is $|\Delta\xi| \ge 2/(q_vq_w(a\sqrt{\sigma_v} + a'\sqrt{\sigma_w})) \gg T^{-5}$, far below $1/H$. Measured: median $|M|$ over near-resonant $k = (0,1)$ pairs at $Y = 10^{12}$ is 157 at $H = 20$ and 31 at $H = 100$.

**Lemma 3 (same $n$; proved).** Two distinct modes at the same $n$ have $|\Delta\xi| = 2|m - m'|/\sqrt n \ge 2/\sqrt{n_{\max}} = 2\,(3R)^{-1/3} = 2\cdot 3^{-1/3}T^{-1}$. Hence for $H < 3^{1/3}T/2 = 0.72\,T$, in particular throughout Theorem L's regime, the only same-$n$ resonance is the exact pure one $m = m' = k_1n$ (section 99's same-$n$ term). Measured minimal same-$n$ spacing of mixed modes: $8\times$ and $16\times$ the bound at $Y = 10^9, 10^{12}$; mixed same-$n$ pairs within $1/H$: 0 for every $H \ge 5$.

**Lemma 4 (exact resonances are harmless; proved).** $M = 0$ forces $n_v, n_w$ into one squarefree class $\kappa$: $n_v = \kappa u^2$, $n_w = \kappa u'^2$. Ordered pairs of distinct $n$ in one class number $\sum_\kappa (\#\{u: \kappa u^2 \in [n_{\rm lo}, n_{\rm hi}]\})^2 \ll T^2\log T$ (30 664 at $Y = 10^{12}$, against 18 000 values of $n$); with the bounded number of band factorisations and of modes per direction, the exactly resonant mode pairs number $\ll D\log T$, below the (V) threshold $(T/H)D$ for $H \ll T/\log T$. Their phases are $1$; they contribute at most their weight. $\square$

## 2. The lockstep lemma (proved; verified on real hulls)

**Lemma 5.** For modes with $\Delta\xi = \xi_{v,k} - \xi_{w,l}$,
$$\frac1H\int_R^{R+H}e(r\Delta\xi)\,dr = e(R\Delta\xi)\,e(H\Delta\xi/2)\,\frac{\sin(\pi H\Delta\xi)}{\pi H\Delta\xi},$$
so the window covariance of $E_v, E_w$ is $\sum_{k,l}\hat c_v(k)\overline{\hat c_w(l)}\,e(R\Delta\xi_{kl})K(H\Delta\xi_{kl})$ with $K$ the window kernel: only pairs of modes with $|\Delta\xi| \lesssim 1/H$ contribute, and each contributes its weight times a phase fixed by the window's position. For a near-resonant **pure** pair ($k = l = (1, 0)$, all other mode pairs non-resonant) this reads
$$\mathrm{Cov}_{[R,R+H]}(E_v, E_w) = \frac1H\int_R^{R+H}\Bigl[\int_0^1 f_v(\varphi)\,f_w(\varphi + r\Delta h)\,d\varphi - P_vP_w\Bigr]dr + o(1), \qquad f_v(\varphi) = \int_0^1F_v(\varphi, \theta)\,d\theta,$$
the lagged cross-correlation of the $\theta$-averaged indicators at the lag $\{r\Delta h\}$, $\Delta h = h_w - h_v$, which sweeps less than one period over the window ($H|\Delta h| < 1$). *Proof.* The pair $(\{G_v\}, \{G_w\})$ moves on the line of direction $(h_v, h_w)$; with $|\Delta h| < 1/H$ it stays within $o(1)$ of the line $\{G_w\} - \{G_v\} = {\rm const}$ while $\{G_v\}$ equidistributes ($Hh_v \asymp HT \to \infty$); the shift phases $\{\lfloor G_v\rfloor s_v\}$, $\{\lfloor G_w\rfloor s_w\}$ are jointly uniform and independent of the depth phases by Lemma 3 and the non-resonance of the mixed mode pairs (generic pair). $\square$

**Test on real hulls** (`lockstep_real.py`; exact integer hulls of $\{(a, \lfloor r^2/a\rfloor + 1)\}$ on a grid of $r$ in $[R, R + 20]$; near-resonant pure pairs with $\lambda \in [0.5, 3]$, slope $< 20$, $n_v \ne n_w$; prediction from the model indicator with the direction's own $\lambda_v, s_v$):

| $Y_0$ | $T$ | grid | pairs | regression slope (lag $+c$ / $-c$) | correlation | rms Cov | rms residual | marginals $P$: slope, corr |
|---|---|---|---|---|---|---|---|---|
| $10^9$ | 31.6 | 1200 | 300 | 1.023 / 1.029 | 0.947 / 0.953 | 0.020 | 0.006 | 1.003, 0.989 |
| $10^{10}$ | 46.4 | 1500 | 300 | 0.996 / 0.999 | 0.974 / 0.980 | 0.024 | 0.005 | 1.0007, 0.9986 |

The lockstep lemma holds pair by pair on real hulls (slope $1.00 \pm 0.01$, correlation $0.98$); the residual $0.005$ is the sampling noise of 1500 correlated samples. The cross-correlation is nearly even in the lag, so the sign convention is invisible.

**The autocorrelation $R_f$** (`rf_model.py`, $s$ uniform, $96^2$ grid): $R_f(c) = \int f(\varphi)f(\varphi + c)\,d\varphi - P^2$ for two directions sharing $\lambda$:

| $\lambda$ | $P$ | $R_f(0) = \mathrm{Var}_\varphi f$ | $P(1 - P)$ | $R_f$ at lags $0, 1/8, \ldots, 7/8$ | mean $\lvert R_f\rvert$ |
|---|---|---|---|---|---|
| 0.5 | 0.875 | 0.068 | 0.110 | 0.068, 0.008, $-0.016$, $-0.016$, $-0.016$, $-0.016$, $-0.016$, 0.008 | 0.020 |
| 1 | 0.750 | 0.103 | 0.188 | 0.103, 0.049, $-0.016$, $-0.053$, $-0.063$, $-0.053$, $-0.016$, 0.049 | 0.050 |
| 2 | 0.500 | 0.083 | 0.250 | 0.083, 0.050, $-0.009$, $-0.051$, $-0.064$, $-0.051$, $-0.009$, 0.050 | 0.046 |
| 3 | 0.304 | 0.031 | 0.212 | 0.031, 0.021, $-0.001$, $-0.021$, $-0.029$, $-0.021$, $-0.001$, 0.021 | 0.019 |
| 5 | 0.137 | 0.005 | 0.118 | 0.005, 0.003, 0, $-0.003$, $-0.004$, $-0.003$, 0, 0.003 | 0.003 |

The depth phase carries 33–62 % of the indicator variance (the rest is the shift phase); $R_f$ has mean zero over the lag and a single sign change, so a near-resonant pair contributes $\pm 0.02$–$0.1$ with a sign set by $\{R\Delta h\}$: the brief's picture is right, and it is the pure-norm cell problem (Proposition 6).

## 3. The pure chain is SC$^{\ast\ast}$ (proved identification; the unconditional range is empty)

**Proposition 6.** Group the near-resonant pure pairs by $d = n_v - n_w$. With $a_n = \sum_{qp' = n,\ {\rm band}}\hat c_v(k_1, 0)$ the pair sum is
$$\sum_{0 < |d| < \sqrt n/(k_1H)}\ \sum_n a_n\overline{a_{n+d}}\;e\bigl(2k_1R(\sqrt n - \sqrt{n + d})\bigr)\,K\bigl(2k_1H(\sqrt n - \sqrt{n+d})\bigr),$$
which is section 94's $\sum_hW(h/L)S(h)$ with $h = d$ and $L = \sqrt n/(k_1H) \asymp T/H$: **the brief's chain (resonant pairs indexed by an integer shift, a geometric-series-in-$d$ heuristic, van der Corput in $d$, the divisor weights) is the pure-norm problem, and its sharp form is SC$^{\ast\ast}$** (section 100), with two corrections to the brief: the phase in $d$ is $-2nd/\lambda_n + d^2/(2\lambda_n) + O(d^3/(\lambda n))$, so the $d$-sum is a quadratic Weyl sum with coefficient $\beta = 1/(2\lambda) \asymp 1$ (section 86's $\beta$), not a geometric series; and the "pairs per $d$" weight $\sum_na_n\overline{a_{n+d}}$ is the band-restricted binary divisor correlation, whose smooth part is handled by Lemma A (section 94; $\ll (dN)^{1/2} + (N/d)^{1/2}$ per $d$) and whose arithmetic fluctuation is SC$^{\ast}$. Nothing new is gained on the pure side; the identification is exact.

**No unconditional range.** The resonant band $|d| < \sqrt n/(k_1H)$ is empty only when $H > \sqrt{n_{\max}}/k_1 = 3^{1/3}T/k_1 \approx 1.44\,T$ for $k_1 = 1$, i.e. $H$-length in $Y$-units $> 2.9\,Y^{2/3}$: exactly where Theorem L$_{\rm hyp}$ fails ($H = o(T)$ is needed). The brief's "Theorem M: for $H_Y \ge Y^{2/3 + \varepsilon}$ the cells contribute $o(T^2)$" is true (pure pairs within $1/H$: 0 at $H = 60 > T = 31.6$, $Y = 10^9$, in h64 and here; only the exact same-$n$ term remains and gives $\mathrm{Var} \asymp T^2$, section 99) but **vacuous for the pointwise theorem**: there is no window admitted by Theorem L in which the pure resonant band is empty. Every window of the every-$Y$ statement needs SC$^{\ast\ast}$ or a different mechanism.

Counts (`count_pairs.py`, $Y = 10^{12}$, $T = 100$, $D = 27\,182$, $\overline{\text{band divisors}} = 1.51$; ordered pairs, $n \ne n'$, $k_1 = 1$):

| $H$ (in $r$) | $H$ in $Y$-units | $T/H$ | threshold $(T/H)D$ | pure pairs | ratio | brief's $Y^{1 - \theta}$ |
|---|---|---|---|---|---|---|
| 0.5 | $Y^{0.5}$ | 200 | $5.4\cdot10^6$ | $1.72\cdot10^7$ | 3.16 | $10^6$ |
| 5 | $10\,Y^{0.5}$ | 20 | $5.4\cdot10^5$ | $1.65\cdot10^6$ | 3.03 | |
| 20 | $Y^{0.608}$ | 5 | $1.36\cdot10^5$ | $3.6\cdot10^5$ | 2.65 | |
| 50 | $Y^{0.642}$ | 2 | $5.4\cdot10^4$ | $1.1\cdot10^5$ | 2.03 | |
| 100 | $Y^{0.667}$ | 1 | $2.7\cdot10^4$ | $3.8\cdot10^4$ | 1.40 | |

The pure near-resonant pair count is $1.4$–$3.2$ times $(T/H)D$ (the factor is the squared band-divisor density times the $\lambda$-range); the brief's $Y^{1 - \theta}$ is low by the factor 17 at $H_Y = Y^{1/2}$ because it dropped these constants. Same-$n$ exact pairs: 66 918 ordered, $H$-independent.

## 4. The mixed cells: structure, refutation of the count form, the sharp statement

**4.1 The mixed frequency set is clustered, not Poisson.** For $k = (0, 1)$, $\xi_v = 2\bar p'\sqrt{\sigma_v}$. Ordered pairs within $\varepsilon$ among the 27 182 frequencies at $Y = 10^{12}$ (`probe2.py`; range 283, uniform-Poisson prediction $D^2\cdot2\varepsilon/283$):

| $\varepsilon$ | $10^{-5}$ | $10^{-4}$ | $3\cdot10^{-4}$ | $10^{-3}$ | $3\cdot10^{-3}$ | $10^{-2}$ | $3\cdot10^{-2}$ | $0.1$ | $1$ |
|---|---|---|---|---|---|---|---|---|---|
| pairs | 0 | 2286 | 9790 | 38 752 | 110 772 | 225 850 | 297 240 | 665 064 | $6.47\cdot10^6$ |
| ratio to Poisson | 0 | 4.4 | 6.3 | 7.4 | 7.1 | 4.3 | 1.9 | 1.27 | 1.24 |

No exact coincidences (the 27 182 values of $m^2/n$ are distinct); above scale $0.1$ the ratio is the density factor $1.24$ (section 97's "2.0–2.2" at $Y = 10^9$); between $10^{-4}$ and $10^{-2}$ the set is $4$–$7$ times denser in pairs than Poisson. The close pairs have nearly equal shifts ($66$ % with $|s_v - s_w| < 0.01$, against 2 % for random pairs), sit at small $s$ (first $s$-bin over-represented $7.3\times$), and have $|n_v - n_w|$ large (median 1340): they are not the lockstep pairs of the pure problem.

**4.2 Where the clusters come from: Farey-close slopes with equal inverses (proved).** By Lemma 2 with $a = a' = c$: $M = c^2(p'_vq_w - p'_wq_v)$, so **Farey-neighbour slopes with the same inverse $\bar p' = c$ give $|M| = c^2$ and $|\Delta\xi| = 2c/(q_vq_w(\sqrt{\sigma_v} + \sqrt{\sigma_w})) \asymp c/(T^2\sqrt\sigma)$**. An explicit infinite family: for every $q \ge 2$ and $t \ge 1$, $v = (q, 1 + tq)$ and $w = (q + 1, 1 + t(q + 1))$ are both inverses $1$ (since $p' \equiv 1 \bmod q$) and Farey neighbours ($p'_vq_w - p'_wq_v = (1 + tq)(q + 1) - (1 + tq + t)q = 1$), so
$$\Delta\xi = 2\Bigl(\sqrt{t + 1/q} - \sqrt{t + 1/(q + 1)}\Bigr) = \frac{1}{q(q + 1)\sqrt t}\,(1 + O(1/(qt))).$$
These pairs are near-resonant for every $H < q(q + 1)\sqrt t \asymp T^2$: they never leave the resonant set as $H$ grows through Theorem L's regime. Counts at $Y = 10^{12}$ (`mixed_families.py`): same-inverse Farey-neighbour pairs 11 492 ($= 0.42\,D$); pairs with $|M| \le 1$: 4373; $|M| \le 4$: 13 343; $\le 10$: 28 500; $\le 100$: 85 000–87 000; all **independent of $H$** between 20 and 100 (they lie far inside $1/H$). They are 7 % ($H = 20$) and 12 % ($H = 100$) of the near-resonant pairs and carry 13 % and 19 % of the trivial bound $\sum|\hat c_v\hat c_w|$.

**4.3 Section 97's count statement is refuted; the pair count exceeds the threshold.** Unordered near-resonant mixed pairs, $k = (0,1)$, $Y = 10^{12}$: 194 326 at $H = 20$ ($1.43\times(T/H)D$) and 112 925 at $H = 100$ ($4.15\times(T/H)D$); ordered counts in `count_pairs.py`: $2.4\times$, $2.4\times$, $2.9\times$, $4.8\times$, $8.3\times$ the threshold at $H = 0.5, 5, 20, 50, 100$. The $H$-independent clustered pairs make the ratio **grow** as $H \to T$. So the statement of section 97 ("the weighted count of near-resonant pairs with the near-dependence is $\ll (T/H)^{1 - \delta}D$") is **false at $Y = 10^{12}$**: the count is $\ge 1.4\,(T/H)D$ and has no power saving; even the trivial large-sieve bound (count $\ll (T/H)D$ with a constant) is not what the data show near $H \asymp T$. Any route to the mixed half of (V$'$) must use the phases.

**4.4 The phases cancel, families included (computed).** Bilinear form $B = 2\sum_{\rm pairs}\mathrm{Re}\,\hat c_v\overline{\hat c_w}\,e(R\Delta\xi)\,(1 - H|\Delta\xi|)$ at 16 values of $R \in [R_0, R_0 + H]$, exact $\hat c_v(0, 1)$ on a $48^2$ grid, $\sum|\hat c_v|^2 = 629$:

| $H$ | pairs | $B$ mean / rms / max | trivial $\sum 2\lvert\hat c\hat c\rvert$ | $\sqrt{}$-scale | $B$ on $\lvert M\rvert \le 4$: mean / rms | trivial, $\sqrt{}$-scale |
|---|---|---|---|---|---|---|
| 20 | 194 326 | $6.07$ / $6.35$ / $9.4$ | 5308 | 16.4 | $1.51$ / $1.52$ | 684, 7.0 |
| 100 | 112 925 | $5.53$ / $5.71$ / $6.8$ | 3338 | 13.3 | $0.02$ / $0.95$ | 634, 6.6 |

Full square-root cancellation over all pairs and over the arithmetic families alone (the family phases $e(R\Delta\xi) = e(2R/(q(q+1)\sqrt t)\,(1 + \ldots))$ oscillate across $(q, t)$). A small positive bias ($B \approx +6$ at every $R$, $1$ % of the diagonal) is present at both $H$ and is not explained here. Together with the diagonal this is $\mathrm{Var}_{\rm mixed} \approx 635$ against the (V) threshold $(T/H)D = 135\,910$ ($H = 20$): the truth is far below, as in section 99.

**4.5 Sharp statement.** **Hypothesis $M_R^{\rm hyp}$ (sharp form).** For every $R$ and $1 \le H = o(T)$, with cells $c$ of length $1/H$ and $A_c = \sum_{(v,k)\ {\rm mixed},\ \xi_{v,k} \in c}\hat c_v(k)\,e\bigl(2R\,a_{v,k}\sqrt{\sigma_v}\bigr)$:
$$\sum_c|A_c|^2 \le (T/H)^{1 - \delta}\,D,$$
equivalently $\sum_{\rm near\text{-}res.\ pairs}\hat c_v\overline{\hat c_w}\,e(R\Delta\xi)K(H\Delta\xi) \ll (T/H)^{1 - \delta}D$ with $\Delta\xi = 2M/(q_vq_w(a\sqrt{\sigma_v} + a'\sqrt{\sigma_w}))$ (Lemma 2); in words, the points $\{2Ra_{v,k}\sqrt{\sigma_v} \bmod 1\}$ of a cell are equidistributed on average over cells. The structured sub-statement, which any proof must contain: for the same-inverse Farey family, $\sum_{q, t}w(q, t)\,e\bigl(2R(\sqrt{t + 1/q} - \sqrt{t + 1/(q + 1)})\bigr) \ll (\#)^{1 - \delta}$ with smooth weights $w = \hat c_v\overline{\hat c_w}$: a two-dimensional exponential sum whose phase $\approx R/(q^2\sqrt t)$ has $t$-derivative $\asymp T^3/(q^2t^{3/2}) \gg 1$ for $q \ll T$ (supercritical in $t$; Poisson lengthens the sum) and $q$-derivative $\asymp 2T^3/(q^3\sqrt t)$, of order $1$ at $q \asymp T$. Not proved here.

**4.6 Is $M_R^{\rm hyp}$ the same problem as SC$^{\ast\ast}$? No (derived).** The pure near-resonant pairs are indexed by the integer **shift** $d = n_v - n_w$ with the binary divisor correlation as weight: an additive convolution, hence spectral/shifted-convolution tools apply in principle. The mixed pairs are indexed by the integer $M = a^2p'_vq_w - a'^2p'_wq_v$ of Lemma 2: the integer points of a **quadric** in the direction data, cut by the modular conditions $ap' \equiv 1 \pmod q$, $a'p'' \equiv 1 \pmod{q'}$; there is no shift and no convolution, and the small-$M$ fibres are Farey-neighbour families, not divisor correlations. The brief's conclusion "M$_R^{\rm hyp}$ and SC$^{\ast\ast}$ are the same shifted-convolution problem" is **refuted**: the brief's chain *was* SC$^{\ast\ast}$ (it used $\sigma = qp' = n$, the norm, i.e. the pure modes), and the mixed problem is a different one. What the two share: a critical-scale exponential sum (quadratic coefficient $\beta = 1/(2\lambda) \asymp 1$ in $d$ for the pure case; $q$-derivative $\asymp 1$ at $q \asymp T$ for the families), square-root cancellation in all data, and the absence of any known mechanism. (V$'_{\rm hyp}$) stays two problems.

## 5. What is proved, what is not

| statement | label |
|---|---|
| Lemma 1: $\xi_{v,k} = 2m/\sqrt n = 2a\sqrt\sigma$, $m, a \in \mathbb Z$ | proved; checked to $10^{-13}$ |
| Lemma 2: $\Delta\xi = 2M/(qq'(a\sqrt\sigma + a'\sqrt{\sigma'}))$, $M \in \mathbb Z$; no dichotomy at scale $1/H$ | proved; identity exact on 194 326 pairs |
| Lemma 3: no same-$n$ near-resonance except the exact pure one for $H < 0.72\,T$ | proved; measured margin $8$–$16\times$ |
| Lemma 4: exact resonances $\ll D\log T$, harmless | proved |
| Lemma 5: lockstep lemma, covariance = lagged cross-correlation of $\theta$-averaged indicators | proved; real hulls: slope $1.00$, corr $0.98$ (300 pairs, $Y = 10^{10}$) |
| $R_f$ table; depth phase carries 33–62 % of the variance | computed |
| Proposition 6: brief's chain = pure-norm problem = SC$^{\ast\ast}$ | proved identification |
| unconditional range for pure cells inside Theorem L's regime | none (band empty only for $H > 1.44\,T$); brief's Theorem M vacuous |
| $\theta$ of Theorem P (7/12) unrelated to the variance window | derived |
| mixed frequency set clustered $4$–$7\times$ Poisson at scales $10^{-4}$–$10^{-2}$; source: Farey-close slopes with equal inverses; explicit family $(q, 1 + tq), (q + 1, 1 + t(q + 1))$ with $\Delta\xi \approx 1/(q(q+1)\sqrt t)$ | proved (family), computed (counts) |
| section 97's count statement $M_R^{\rm hyp}$ | **refuted** at $Y = 10^{12}$: count $\ge 1.4\,(T/H)D$, growing to $4\times$ at $H = T$ |
| mixed bilinear form at $\sqrt{}$-scale, families included; $+1$ % bias | computed |
| sharp Hypothesis $M_R^{\rm hyp}$ (phase form) and the family sub-statement | stated; open |
| "mixed = SC$^{\ast\ast}$" | refuted: shift $d$ versus quadric integer $M$ |

Obstruction, exactly: the mixed half of (V$'_{\rm hyp}$) is the equidistribution of $2Ra_{v,k}\sqrt{\sigma_v} \bmod 1$ over the directions of a frequency cell, for every $R$; its hardest visible part is the two-dimensional sum over the same-inverse Farey families with phase $2R(\sqrt{t + 1/q} - \sqrt{t + 1/(q+1)})$, supercritical in $t$. No tool in the repo or recalled applies; the data show the cancellation at $Y \le 10^{12}$.
