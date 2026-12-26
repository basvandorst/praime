# h206 — Idea 3: Gallagher–Sobolev in the real variable $Y$

Registered 13:33 UTC, 26 Dec 2026 ([`PREDICTION.txt`](PREDICTION.txt), [`REGISTERED.sha256`](REGISTERED.sha256)); runs 13:35–13:55 UTC.
Scripts: [`real_window.py`](real_window.py), [`analyze.py`](analyze.py), [`perx.py`](perx.py). Data: `res_fine.json`, `res_coarse.json`, `analysis.json`, `perx.json`, `S_*.npy`.

**Verdict: disproved as an escape, proved as an identity.** The Sobolev derivative term in the real variable *is* the band-divisor sum of the window — not merely of the same average size as idea 1's $\sum d_B(m)$, but equal to it term by term, for every $x$ (verified as an array identity). The admissible window length is therefore the same $H_\delta$ as in section 247, with its constant now derived exactly as $c'/2$; the window average becomes a genuinely weaker object only at $H \ge Y^{1/3}/1.1447$, a factor $2.523$ longer. The route is blocked by that single constant, not by a power of $Y$.

## 1. The objects

Band block $B = (X, 2X]$, real $Y$. With $\alpha_x = \{Y/x\}$, $\beta'_x = \{Y/x^2\}$, $\gamma_x = Y/x^3$,
$$h_\gamma(\beta) = \min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta\|\bigr),\qquad a_x = 1 - h_{\gamma_x}(\beta'_x),\qquad \mathrm{ind}_x = \mathbf 1[\alpha_x \ge a_x],$$
$W = \lceil 3K_0\rceil$, $K_0 = 1.1447\,\gamma^{-1/3} = 1.1447\,x\,Y^{-1/3}$ (Lemma D of `THEOREM_K_26DEC.md`). The model count is $V_{\rm mod}(Y) = \sum_{x \in B}\mathrm{ind}_x$ and the fluctuation $S(Y) = V_{\rm mod}(Y) - \sum_{x \in B}c'\gamma_x^{1/3}$, $c' = 0.692543$; $C_{\rm tilt}(Y) = \sum_{x \in B}\psi(Y/x - a_x)$. ($V - \sum_x\mathrm{ind}_x = O(d(Y))$ by divisor ties, section 228, and $\sum_x\rho(\gamma_x) - \sum_xc'\gamma_x^{1/3}$ is a smooth drift — measured $12.5$ at $Y = 10^8$, $X = 5000$ — so $S$ is the fluctuation up to an additive constant over the window; all statements below are about variation and are unaffected.)

All three functions are of bounded variation in real $Y$ and piecewise constant ($V_{\rm mod}$) or piecewise smooth ($C_{\rm tilt}$), so the Sobolev/Gallagher inequality takes the BV form
$$\sup_{Y_0 < Y \le Y_0 + H}|S(Y)| \;\le\; \frac1H\int_{Y_0}^{Y_0 + H}|S| \;+\; \mathrm{TV}_{(Y_0, Y_0 + H]}(S).\tag{1}$$
This is the honest reading of idea 3: for a step function the term $\int|S'|$ *is* the total variation, i.e. the jump count. The whole question is what that count is.

## 2. Lemma 3R (the crossing identity) — proved, and verified per $x$

**Lemma 3R.** Let $B = (X, 2X]$ and $H > 0$. In the real window $(Y_0, Y_0 + H]$:

1. For each $x$, the number of wraps of $\alpha_x = \{Y/x\}$ (the moments where $Y/x$ passes an integer) is exactly $\lfloor (Y_0 + H)/x\rfloor - \lfloor Y_0/x\rfloor = \#\{m \in (Y_0, Y_0 + H] : x \mid m\}$. Summed over the block,
$$\#\{\text{wraps}\} \;=\; \sum_{Y_0 < m \le Y_0 + H} d_B(m),$$
$d_B(m)$ the number of divisors of $m$ in $B$ — *idea 1's object, identically*.
2. Each wrap is one down-crossing of $\mathrm{ind}_x$ ($1 \to 0$). Each up-crossing ($0 \to 1$) is a passage of $\alpha_x$ through $a_x$. Since $d\alpha_x/dY = 1/x$ while
$$\Bigl|\frac{da_x}{dY}\Bigr| \;\le\; \frac{K_0}{x^2} + \frac{K_0^2}{x^3} \;=\; \frac{1.1447}{x\,Y^{1/3}}\bigl(1 + 1.1447\,xY^{-1/3}/x\bigr),$$
the threshold moves slower than $\alpha_x$ by the factor $1.1447\,Y^{-1/3}$: over a window of length $H = 0.346\,Y^{1/3}$ the threshold moves by at most $0.40/x$ against $\alpha_x$'s $0.346\,Y^{1/3}/x$. The expected number of $x \in B$ at which $a_x$ overtakes $\alpha_x$ (rather than the other way round) is $\le X \cdot 0.346\,K_0/x \approx 0.346 \cdot 1.1447 = 0.40$ per block, i.e. $O(1)$.
3. Hence $\mathrm{TV}(V_{\rm mod}) = \#\{\text{wraps}\} + \#\{\text{up-crossings}\} + O(1)$, and both counts have expectation $H\sum_{x \in B}1/x = H\ln 2\,(1 + O(1/X))$ per block.

*Proof.* (1) is $\{Y/x\}$ wrapping exactly when $Y$ crosses a multiple of $x$. (2) is the two displayed derivatives: $\gamma' = 1/x^3$, $(\beta')' = 1/x^2$ and $h_\gamma$ is $1$-Lipschitz in $\gamma$ against the factor $k^2 \le K_0^2$ and $K_0$-Lipschitz in $\beta$, so $|da/dY| \le K_0^2/x^3 + K_0/x^2$. (3) follows since between two consecutive wraps $\alpha_x$ sweeps the whole circle once and therefore meets the (slowly moving) threshold exactly once. $\square$

**Verification** ([`perx.py`](perx.py), $Y_0 = 10^8$, $X = 5000$, grid $8000$ over $H = 160.60$): the per-$x$ wrap array equals the per-$x$ divisor array exactly (`per_x_wraps_equal_divisors: true`), totals $87 = 87$. Totals in the other runs ([`real_window.py`](real_window.py)): $88 = 88$ ($Y = 10^8$, $X = 3600$), $224 = 224$ ($Y = 10^9$, $X = 15811$), $2139 = 2139$ (the $20$-window coarse run). **P1 confirmed exactly, in every run.**

Flip accounting at $Y = 10^8$, $X = 5000$: $186$ flips $=$ $87$ wraps (down) $+$ $99$ up-crossings; $97$ of the $x$ have one flip and no wrap (their partner wrap lies outside the window) and $85$ have one flip fewer than $2\times$wraps (the same effect at the other end). Max threshold motion over the window $|\Delta a| = 1.59\cdot10^{-4}$ against $\Delta\alpha = H/x = 3.2\cdot10^{-2}$, ratio $200 \approx Y^{1/3}/1.1447/\ldots$; observed $a$-overtakes: $0$, expected $0.40$. So P3's intent (the threshold is frozen, the window's only arithmetic is the band divisors) holds, while P3 *as written* ("crossings $= 2\,\mathrm{wraps} \pm 4$") **fails**: wraps and up-crossings are two counts of equal expectation $H\ln2 = 111.3$ that fluctuate independently by $\pm 10$, so their difference is $O(\sqrt{H\ln 2})$, not $O(1)$ (measured $+12, +8, -6, +20$).

## 3. What inequality (1) delivers (computed)

$\mathrm{TV}$ rate per unit $Y$ per block: measured $1.158, 1.146, 1.277$ against the law $2\ln 2 = 1.386$ (the deficit is the same sampling fluctuation as above). Wraps against $H\ln2$: $0.78, 0.79, 0.93$ — **P2 holds**. $\mathrm{TV}(C_{\rm tilt})/\mu_{\rm block} = 0.92, 0.91, 0.85$ and the smooth part $H\sum_x 1/x = 111.31$ against $H\ln 2 = 111.32$ ($0.01$ %) — **P6 holds**.

Inequality (1) at the admissible window $H_1 = 0.346\,Y^{1/3}$:

| run | $\mu_{\rm block}$ | $\sup\mid S\mid$ | $H^{-1}\int\mid S\mid$ | $\mathrm{TV}$ | bound | bound$/\mu$ |
|---|---|---|---|---|---|---|
| $Y = 10^8$, $X = 5000$ | $222.81$ | $7.94$ | $2.59$ | $186$ | $188.6$ | $0.846$ |
| $Y = 10^8$, $X = 3600$ | $222.81$ | $6.75$ | $0.99$ | $184$ | $185.0$ | $0.830$ |
| $Y = 10^9$, $X = 15811$ | $480.03$ | $13.56$ | $5.35$ | $442$ | $447.3$ | $0.932$ |

So at the admissible window the Sobolev bound is $0.83$–$0.93$ of the trivial bound: the derivative term is everything.

**The constant, derived.** Requiring the derivative term below $\delta\mu_{\rm block} = \delta c'\ln2\,Y^{1/3}$ with $\mathrm{TV} = 2\ln 2\,H$ gives
$$H \;\le\; \frac{\delta\,c'\ln 2\,Y^{1/3}}{2\ln 2} \;=\; \frac{c'}{2}\,\delta\,Y^{1/3} \;=\; 0.34627\,\delta\,Y^{1/3},$$
numerically section 247's $0.346\,\delta Y^{1/3}$, which was obtained there from the average band-divisor count. The real-variable form *identifies the constant as exactly $c'/2$ and shows it is sharp*: by Lemma 3R the variation is $2\sum d_B(m)$ with no slack to recover.

## 4. Why the real variable does not escape — three measurements

1. **The sup sits on an integer.** In all three fine runs $\sup_{\rm real}|S|$ equals the maximum over the integer points of the same window to the last digit ($7.940$, $6.753$, $13.558$). The real extension adds no values; it only interpolates.
2. **The window mean is not a weaker object at the admissible length.** $\rho_{\rm real}(H) = \mathrm{Var}(\text{window mean})/\mathrm{Var}(S)$ over $20$ windows at $Y = 10^8$, $X = 5000$ ([`analyze.py`](analyze.py)): $0.72$ at $H = 0.346Y^{1/3}$, $0.70$ at $0.5Y^{1/3}$, $0.49$–$0.67$ at $0.69$–$1.0\,Y^{1/3}$, $0.31$–$0.32$ at $1.38$–$2.0\,Y^{1/3}$ (3–5 windows there, noisy). The first figure matches section 247's integer-window $\rho = 0.75$ to within the noise: **passing to real $Y$ changes nothing**. Autocorrelation of $S$: $0.81$ at lag $H_1/4$, $0.58$ at $H_1/2$, $0.36$ at $H_1$, $-0.15$ at $2H_1$. $\sup/\text{mean}|S|$ per window: $2.26$–$3.13$ on average (single-window extremes $3.08$ and $6.85$) — **P4 holds in substance** (no power is gained), its "factor $3$" clause fails on one short window.
3. **The truncation length, exactly.** A window average of width $H$ damps the harmonics $m$ of the vertex indicator for $m \gtrsim x/H$. Damping below the cell scale $K_0 = 1.1447\,xY^{-1/3}$ needs
$$H \;\ge\; \frac{x}{K_0} \;=\; \frac{Y^{1/3}}{1.1447} \;=\; 0.87359\,Y^{1/3},$$
*the same for every $x$ in the band* — verified: $x/K_0 = 405.485$ at both ends of the block $X = 5000$ and $873.591$ at $Y = 10^9$. Against the admissible $c'\delta Y^{1/3}/2$ this is the factor
$$\frac{2}{1.1447\,c'} \;=\; 2.5228 \qquad (\text{measured } 2.5248 \text{ with } 0.346; \textbf{P5 confirmed}).$$

## 5. What this adds (three small positives)

1. The constant $0.346$ of section 247 is exactly $c'/2$, and sharp.
2. The one-sided increment lemma for the *model* count follows from Lemma 3R alone (every down-crossing is a wrap, i.e. a band divisor of an integer in the window), independently of h130's hull lemmas: $V_{\rm mod}(Y') \ge V_{\rm mod}(Y) - \sum_{Y < m \le Y'}d_B(m)$ for real $Y' > Y$ as well as integer.
3. The threshold $a_x$ is frozen over any admissible window ($|\Delta a| \le 1.6\cdot10^{-4}$ against $\Delta\alpha = 3.2\cdot10^{-2}$; $O(1)$ overtakes per block). So on the top of the band the window's entire arithmetic content is the band divisors of its integers — nothing else moves.

## 6. Obstruction and the next break

**Obstruction (named).** A factor $2.5228 = 2/(1.1447\,c')$ in the window length: the increment/Sobolev bound admits $H \le (c'/2)\delta Y^{1/3}$ and the harmonic truncation starts at $Y^{1/3}/1.1447$.

**Its two assumptions.**
(a) The variation is paid with absolute values: both the $\sum d_B(m)$ down-crossings and the equally many up-crossings are charged in full.
(b) Damping the indicator's harmonics below $K_0$ requires $H \ge x/K_0$ with constant $1$ (uncertainty, sharp up to the shape of the weight).

**Which to break: (a).** Each $m \in (Y_0, Y_0 + H]$ with $x \mid m$ produces one down-crossing at the wrap *and* one up-crossing a distance $\le x$ later in $Y$; their contributions to $V_{\rm mod}$ cancel unless the two are separated by the window's end. A two-sided increment bound that exploits this pairing — bounding the *net* change by $o(H\ln2)$ instead of the total variation — would raise the admissible $\delta$ above $2.52$, where the measured $\rho$ is $0.31$–$0.32$ (here) and $0.10$–$0.13$ (section 247 at $2Y^{1/3}$): there the window mean *is* a genuinely weaker object, and a short-window mean value theorem would suffice for 48. This is the only numerically identified route in which averaging in $Y$ closes the every-$Y$ constant, and it is a statement about pairing divisors with threshold passages, not about exponential sums.

A second, cheaper half-step: with a smooth weight of width $H$ in place of the sharp window, (1) becomes $\sup|S| \le |(S * \phi_H)(Y_0)| + \|\phi'_H\|_1^{-1}$-type bounds in which the derivative term carries $\int|\phi'|$; optimising the weight shape trades a constant in (a) against a constant in (b). The factor to beat is $2.52$, so a $20$ % gain on each side is not enough by itself, but it is the kind of gain that combines with a partial pairing argument.
