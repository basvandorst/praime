# Lemma I, the continuity of the endpoint, and the corrected assembly of Theorem K (fork h135, loops 881–886, 26 Dec 2026, 00:15 UTC)

Files: `lemmaI_var.py` (Lemma I check on 200 sections per $R$; $\mathrm{Var}(a)$ on a $\beta'$-grid; `lemmaI_var_R*.json`), `lemmaI_var_m.py` + `lemmaI_var_R30_M*.json` (grid convergence), `decomp.py` + `decomp_R*.json` (slope part versus jump part of $\mathrm{Var}(a)$), `pieces.py` + `pieces_R*.json` (linear pieces of $a$, distribution of the deciding offset $k^{\ast}$).

Setting (h133 Lemma 1): heights $h_k(\alpha) = \lfloor\alpha + c_k\rfloor$, $c_k = -k\beta' + k^2\gamma$, $|k| \le W = 1.5R + 3$, $R = 2/\sqrt\gamma$, $c_0 = 0$. With $d_k = h_k - h_0$, the point $0$ is a strict vertex of the lower hull iff
$$\min_{k > 0}\frac{d_k}{k} \;>\; \max_{j > 0}\frac{-d_{-j}}{j}\qquad(\ast)$$
(the chord from $(-j, h_{-j})$ to $(k, h_k)$ passes above $(0, h_0)$ iff $k\,d_{-j} + j\,d_k > 0$; dividing by $jk$ gives $(\ast)$ pairwise, and the pairwise conditions are equivalent to the min–max inequality).

## 1. Lemma I (proved)

**Lemma I.** For fixed $(\beta', \gamma)$ the vertex status at $0$ is non-decreasing in $\alpha \in [0, 1)$. Hence the set of $\alpha$ with a vertex at $0$ is an interval $[a(\beta'), 1)$ with $a(\beta') \in [0, 1]$ ($a = 1$: empty; $a = 0$: full). On the circle $\alpha \in \mathbb R/\mathbb Z$ this is one cyclic interval with the fixed endpoint $1 \equiv 0$.

*Proof.* On $[0, 1)$, $h_0 = \lfloor\alpha\rfloor = 0$ is constant, and each $h_k$, $k \ne 0$, is non-decreasing (it jumps by $1$ exactly once, at $\alpha = 1 - \{c_k\}$, or not at all if $c_k \in \mathbb Z$). The left side of $(\ast)$ is non-decreasing in each $d_k$, $k > 0$, and the right side is non-increasing in each $d_{-j}$; so the truth value of $(\ast)$ can only pass from false to true as $\alpha$ increases. The status at $\alpha + 1$ equals the status at $\alpha$ (all heights shift by $1$, an affine change), which gives the cyclic statement. $\square$

*Consequence.* $\Phi(\alpha, \beta'; \gamma) = \mathbf 1[\alpha \ge a(\beta')]$, and $a(\beta') = \min\{t : (\ast)\text{ holds with } d_k = \lfloor c_k\rfloor + \mathbf 1[t_k \le t]\}$ where $t_k = 1 - \{c_k\}$: the threshold of the last jump needed. The length $1 - a(\beta')$ averaged over $\beta'$ is the vertex probability; measured $1 - \bar a = 0.2417, 0.1137, 0.05103, 0.024532$ against the vertex law's density $c'\gamma^{1/3} = 0.2368, 0.1139, 0.05103, 0.024531$ at $R = 10, 30, 100, 300$ (equal to four digits from $R = 30$ on; the $2$ % excess at $R = 10$ is the finite-size excess of the bottom of the band).

**Check** (`lemmaI_var.py`): 200 random sections per $R \in \{10, 30, 100, 300\}$, grid of $4000$ $\alpha$'s: every section has exactly one jump, upward: $0$ violations in $800$ sections.

## 2. Lemma C: the endpoint is continuous, piecewise linear, with slopes bounded by the deciding offset (proved)

**Lemma C.** $a : \mathbb R/\mathbb Z \to [0, 1]$ is continuous and piecewise linear. On each linear piece $a(\beta') = t_{k^{\ast}}(\beta') = 1 - \{-k^{\ast}\beta' + k^{\ast 2}\gamma\}$ for one index $k^{\ast} = k^{\ast}(\beta') \ne 0$, so $a' = k^{\ast}$ there (the sign convention: $t_k$ has slope $k$ in $\beta'$). Consequently
$$\mathrm{Var}(a) = \int_0^1|a'(\beta')|\,d\beta' = \mathbb E_{\beta'}|k^{\ast}(\beta')| \;\le\; \max_{\beta'}|k^{\ast}| \;\le\; W = 1.5R + 3 .$$

*Proof.* Between the wrap points of the $t_k$ (the $\beta'$ at which some $c_k \in \mathbb Z$) the integer parts $\lfloor c_k\rfloor$ are constant and the thresholds $t_k$ move continuously with slope $k$. By Lemma I, $a = $ the smallest threshold value $t$ for which $(\ast)$ holds with the set $S(t) = \{k : t_k \le t\}$ switched on; $(\ast)$ is monotone in $S$ and $S(t)$ grows with $t$, so $a = t_{k^{\ast}}$ for the index $k^{\ast}$ whose switch-on completes $(\ast)$. When two thresholds $t_i, t_j$ cross, the two candidate values coincide, so $a$ is continuous there, and between crossings $k^{\ast}$ is constant. At a wrap of $t_k$ at $\beta'_0$ ($c_k(\beta'_0) = m \in \mathbb Z$): for $\beta'$ just below, $d_k(\alpha) = m - 1 + \mathbf 1[\alpha \ge \delta]$; for $\beta'$ just above, $d_k(\alpha) = m + \mathbf 1[\alpha \ge 1 - \delta]$, with $\delta \to 0$; on $\alpha \in [\delta, 1 - \delta]$ both equal $m$, and the other $d_j$ are unchanged, so the status function on $[\delta, 1 - \delta]$ is the same on both sides and $a$ moves by at most $\delta$: continuous (an interval that is empty on one side stays empty on the other, so no jump between $a = 1$ and $a = 0$ either). $|k^{\ast}| \le W$ since all indices lie in $[-W, W]$. $\square$

**Checks.** (i) `decomp.py`: on a grid of $20\,000$ $\beta'$, the part of $\sum|\Delta a|$ carried by steps larger than $3W/M$ (the maximal continuous step) is exactly $0$ at $R = 10, 30, 100$: no jumps. (ii) Grid convergence at $R = 30$: $\mathrm{Var}(a) = 2.5103, 2.5147, 2.5157$ at $M = 5000, 20\,000, 40\,000$. (iii) `pieces.py`: the slopes $a'$ on the grid are integers to rounding, as Lemma C says.

## 3. The size of $\mathrm{Var}(a) = \mathbb E|k^{\ast}|$ (computed; the deterministic bound is $W$)

| $R$ | $W$ | $\mathrm{Var}(a)$ | $\mathrm{Var}(a)/R^{2/3}$ | $\mathrm{Var}(a)\cdot\rho(\gamma)$ | $\max|k^{\ast}|$ | $(R/2)^{2/3} = \gamma^{-1/3}$ | linear pieces of $a$ |
|---|---|---|---|---|---|---|---|
| 10 | 18 | 1.293 | 0.279 | 0.306 | 3 | 2.92 | 13 |
| 30 | 48 | 2.516 | 0.261 | 0.286 | 6 | 6.08 | 43 |
| 100 | 153 | 5.537 | 0.257 | 0.282 | 14 | 13.57 | 235 |
| 300 | 453 | 11.19 | 0.250 | 0.275 | 29 | 28.23 | 1011 |

Exponent of $\mathrm{Var}(a)$ in $R$ over $10$–$300$: $0.63$ (h133 measured $0.25R^{2/3}$ at $R = 5.7, 45, 362$: consistent). Three readings of the table:

1. $\mathrm{Var}(a) \approx 0.28/\rho(\gamma) = 0.28 \times$ (mean edge length): the deciding offset $k^{\ast}$ is a hull neighbour of $0$ at the moment $0$ becomes a vertex, and its size is the typical edge length $1/\rho(\gamma) = \gamma^{-1/3}/c'$, not the maximal edge length $R = 2\gamma^{-1/2}$. This explains the exponent $2/3$: $\gamma^{-1/3} = (R/2)^{2/3}$. **Derived**, not proved; the only proved bound is $|k^{\ast}| \le W$.
2. $\max|k^{\ast}| = 3, 6, 14, 29$ against $\gamma^{-1/3} = 2.92, 6.08, 13.57, 28.23$: the maximal deciding offset over all $\beta'$ equals $\gamma^{-1/3}$ to within $3$ % at all four scales. A deterministic lemma $|k^{\ast}| \le \gamma^{-1/3} + 1$ is strongly suggested and would give $\mathrm{Var}(a) \le \gamma^{-1/3} + 1 = (R/2)^{2/3} + 1$ **for every** $(\beta', \gamma)$. Not proved here (the attempt: at the moment $0$ becomes a vertex, $0$ lies exactly on the lattice chord from $-j$ to $k^{\ast}$, which forces $\gamma jk^{\ast} < 1$ and the sagitta conditions for the points between; these give $j + k^{\ast} < R$ only, and the stronger $k^{\ast} \lesssim \gamma^{-1/3}$ must use the quadratic structure of the fractional parts $\{\alpha - k\beta' + k^2\gamma\}$ along the edge). Open, stated as the next lemma.
3. The deciding offsets are predominantly odd: among the eight most frequent $|k^{\ast}|$ at $R = 300$ all are odd ($1, 3, 5, 7, 9, 11, 13, 17$); at $R = 100$ the odd ones carry $81$ %, at $R = 30$ $70$ %. Observation only.

The number of linear pieces of $a$ grows like $R^{1.28}$ (fit $10$–$300$), consistent with $\asymp \gamma^{-2/3} = (R/2)^{4/3}$: about $\gamma^{-1/3}$ relevant offsets, each with $\asymp\gamma^{-1/3}$ teeth.

## 4. The assembly of Theorem K: Koksma–Hlawka does not apply; corrected error terms (proved)

h133 bounded $\sum_x\Phi(\alpha_x, \beta'_x) - N\,\mathbb E\Phi$ by $V_{HK}(\Phi)\,D_N$ (Koksma–Hlawka). **This step is not valid:** $\Phi = \mathbf 1[\alpha \ge a(\beta')]$ with $a$ continuous and piecewise linear of non-zero slopes is the indicator of a region with a tilted boundary, and such an indicator has infinite Hardy–Krause variation (already the indicator of a triangle does: the Vitali variation over a grid counts, for every $\beta'$-cell, the $\alpha$-cells that the graph of $a$ crosses, and this is unbounded as the grid is refined). The quantity "$V_{HK} \ll 1 + \mathrm{Var}(a)$" of h133 is therefore not a Hardy–Krause variation; the correct inputs are the following two bounds, both proved from Lemmas I and C.

**Bound A (strips).** Let $D_N$ be the discrepancy of the points $(\alpha_x, \beta'_x)$, $x \in [X, 2X]$, $N \asymp X$. Cut $[0, 1)$ in $\beta'$ into $m$ equal intervals $I_i$ and let $\mathrm{osc}_i$ be the oscillation of $a$ on $I_i$ ($\sum_i\mathrm{osc}_i \le \mathrm{Var}(a)$). On the strip $I_i$ the region $\{\alpha \ge a(\beta')\}$ lies between the rectangles $[\max_{I_i}a, 1) \times I_i$ and $[\min_{I_i}a, 1) \times I_i$, whose areas differ by $\mathrm{osc}_i/m$, and the count in each rectangle is within $N D_N$ of $N$ times its area. Hence
$$\Bigl|\sum_x\Phi(\alpha_x, \beta'_x) - N\,\mathbb E\Phi\Bigr| \le mND_N + N\,\mathrm{Var}(a)/m \le 2N\sqrt{\mathrm{Var}(a)\,D_N}\quad(m = \sqrt{\mathrm{Var}(a)/D_N}),$$
and with Lemma C, $\le 2N\sqrt{(1.5R + 3)D_N}$ for every $(\beta', \gamma)$ (the factor $1.5R + 3$ can be replaced by $\gamma^{-1/3} + 1$ if the lemma of reading 2 is proved).

**Bound B (pieces).** On a linear piece $I$ of $a$ with slope $k$, $\{\alpha \ge a(\beta')\} \cap (\mathbb R \times I) = \{u_k \ge c\} \cap (\mathbb R \times I)$ in the coordinates $(u_k, \beta')$, $u_k = \alpha - k\beta' \bmod 1$: an axis-parallel rectangle. The sequence $(u_{k, x}, \beta'_x) = (\{Y/x - kY/x^2\}, \{Y/x^2\})$ has Weyl sums $\sum_xe(hY/x + (h' - hk)Y/x^2)$, the same family as for $(\alpha_x, \beta'_x)$ with the second frequency shifted by $hk$, $|k| \le W$; since $WY/X^4 \ll (Y/X^3)\cdot(R/X)$ and $R/X \ll 1$, the exponent-pair bound of h133 §3 holds for them with the same $\delta(\eta)$ (the shift is absorbed in the $\varepsilon$). Hence each piece contributes $\le ND^{(k)}_N \ll NY^{-\delta(\eta) + \varepsilon}$, and with $P$ pieces
$$\Bigl|\sum_x\Phi - N\,\mathbb E\Phi\Bigr| \ll P\,N\,Y^{-\delta(\eta) + \varepsilon}.$$
$P$ is measured $\asymp R^{1.28} \approx (R/2)^{4/3}$; no deterministic bound on $P$ is proved beyond the trivial $\ll W^2$.

**Theorem K, corrected ranges** ($X = Y^{1/3 + \eta}$, $R = Y^{3\eta/2}$, block mean $\asymp Y^{1/3}$, $\delta(\eta) = 1/21 + 4\eta/7$ for the pair $(1/6, 2/3)$, $0.0550 + 0.567\eta$ for Bourgain's pair; both recalled).

| input | error | condition | range, $(1/6, 2/3)$ | range, Bourgain |
|---|---|---|---|---|
| Bound A with $\mathrm{Var}(a) \le W \ll R$ (**proved**) | $XR^{1/2}Y^{-\delta/2}$ | $\delta > 7\eta/2$ | $\eta < 14/861 = 1/61.5$ | $\eta < 0.0188 = 1/53$ |
| Bound A with $\mathrm{Var}(a) \le \gamma^{-1/3} + 1 \asymp R^{2/3}$ (reading 2, open lemma) | $XR^{1/3}Y^{-\delta/2}$ | $\delta > 3\eta$ | $\eta < 7/357 = 1/51$ | $\eta < 0.0226 = 1/44$ |
| Bound B with $P \asymp R^{4/3}$ (measured) | $XR^{4/3}Y^{-\delta}$ | $\delta > 3\eta$ | $\eta < 1/51$ | $\eta < 1/44$ |
| h133 as written (Koksma–Hlawka, $V_{HK} \ll R^2$) | — | invalid step | ($1/72$ withdrawn) | — |

So the **proved** range of Theorem K is $\eta < 1/61.5$ (pair $(1/6, 2/3)$): wider than h133's withdrawn $1/72$, and resting on a valid argument. At the bottom block $\eta = 0$ ($X = z$, $R = 2$) the block law holds for every $Y$ with error $\ll Y^{1/3 - 1/42 + \varepsilon}$ (Bound A; h133 stated $Y^{1/3 - 1/21}$ through the invalid step). The h133 ranges $1/40$ (conditional) and $1/30$ (measured variation) are replaced by $1/51$ (conditional on the $\gamma^{-1/3}$ lemma or on $P \asymp R^{4/3}$) and $1/44$ with Bourgain's pair.

## 5. Status

| statement | label |
|---|---|
| Lemma I: vertex set in $\alpha$ is $[a(\beta'), 1)$, status monotone in $\alpha$ | proved; 800 sections, 0 violations |
| Lemma C: $a$ continuous, piecewise linear, $a' = k^{\ast}$, $\mathrm{Var}(a) = \mathbb E\lvert k^{\ast}\rvert \le W \ll R$ | proved; 0 jumps measured, slopes integer |
| $\mathrm{Var}(a) \approx 0.28/\rho(\gamma) \asymp (R/2)^{2/3}$; exponent $0.63$ measured | computed; explanation (typical edge length) derived |
| $\max\lvert k^{\ast}\rvert = \gamma^{-1/3}$ within $3$ % at four scales | computed; lemma $\lvert k^{\ast}\rvert \le \gamma^{-1/3} + 1$ open |
| Koksma–Hlawka step of h133 | invalid (infinite Hardy–Krause variation of a tilted indicator) |
| Bound A, Bound B | proved (B modulo the exponent-pair bound of h133 §3 for the shifted frequencies, same $\delta$) |
| Theorem K, every $Y$, $\eta < 1/61.5$ with $(1/6, 2/3)$; bottom block error $Y^{1/3 - 1/42 + \varepsilon}$ | proved modulo the recalled exponent pair |
| Theorem K, $\eta < 1/51$ ($1/44$ Bourgain) | conditional on $\lvert k^{\ast}\rvert \ll \gamma^{-1/3}$ or $P \ll R^{4/3}$ |
