# Theorem K: the exact vertex-law constant at every integer $Y$ on the bottom of the locator band

Consolidated statement of sections 165, 166, 170, 171, 172, 174, 177 and 178 of `GAP_25DEC.md`. Sources: [`../gap/h129/NOTE.md`](../gap/h129/NOTE.md) (locality lemma), [`../gap/h133/PROOF.md`](../gap/h133/PROOF.md) (first draft: parametrisation, mean, discrepancy), [`../gap/h134/REPORT.md`](../gap/h134/REPORT.md) (referee of h133: exceptional set, one-interval theorem, the invalid Koksma–Hlawka step and the carry identity), [`../gap/h135/PROOF.md`](../gap/h135/PROOF.md) (Lemma I, Lemma C, Bound A, Bound B), [`../gap/h138/PROOF.md`](../gap/h138/PROOF.md) (the piece count), [`../gap/h139/PROOF.md`](../gap/h139/PROOF.md) (the exact formula for the boundary function, the deciding offset, Lemma D), [`../gap/h142/REPORT.md`](../gap/h142/REPORT.md) (referee of the first version of this manuscript: the $\gamma$-variation gap, the discrepancy convention, the exceptional-set typo, own numerics), [`../gap/h137/NOTE.md`](../gap/h137/NOTE.md) (the edge identity, context only). First version 26 December 2026, 00:22 UTC (loops 909–912); this revision 03:30 UTC (h146), after the referee h142 and the forks h138, h139.

Labels. *Proved*: complete here or in the cited source. *Proved modulo (named input)*: complete given the named recalled input. *Derived*: obtained by a valid argument from a statement whose own status is weaker (a model, a measured law). *Computed*: a number from a script, named. *Unrefereed*: proved in one fork, not yet read by a second. Which sources were refereed: h133 by h134; the first version of this manuscript (h133, h134, h135 assembled) by h142, which reproduced its numerics with own code and found one real gap (the $\gamma$-variation across a block, Section 6) and two slips (the discrepancy convention in Bound A, the exponent of the exceptional set), all repaired below. h138 and h139 are unrefereed at the time of writing, and every statement that rests on them is marked.

Two ranges are therefore stated throughout. The *refereed range* $\eta < 2/135$ uses only inputs read by two forks (h134, h142). The *extended range* $\eta < 1/51$ uses in addition Lemma D of h139 (a Minkowski argument, reproduced in full in Section 4), refereed by h147 (section 181 of the log; see the Addendum), so both ranges now rest on refereed inputs and the two-range wording is kept only as a record of the order in which the inputs were checked.

## 0. Statement

Throughout, $V(Y)$ is the number of strict vertices of the lower convex hull of the points $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$ over the band $z < x \le A$, $z = \lfloor Y^{1/3}\rfloor$, $A = \lfloor\sqrt Y\rfloor$, and $L_x(Y) \in \{0, 1\}$ is the indicator that $b^+(x)$ is such a vertex, so that $V(Y) = \sum_{z < x \le A}L_x(Y)$. The vertex law (Theorem 3.1 of `LOCATOR_THEOREMS_25DEC.md`, Section 4 of `VERTEX_THEOREMS_25DEC.md`) gives the mean $\mu(Y) = c'Y^{1/3}\ln(A/z)$, $c' = 0.692543094$, at almost every $Y$ (Theorem P) with the vertex density $c'Y^{1/3}/x$ per unit $x$. Write $\gamma_x = Y/x^3$ and $\rho(\gamma)$ for the exact vertex density of the local model of Section 5, with $\rho(\gamma) = c'\gamma^{1/3}(1 + o(1))$ as $\gamma \to 0$ and $c'\gamma_x^{1/3} = c'Y^{1/3}/x$.

**Theorem K (block law at every integer $Y$; proved modulo the exponent pair $(1/6, 2/3)$ and the vertex law in its affine-invariant form).** Let $X = Y^{1/3 + \eta}$. Then for every integer $Y$ and every $\varepsilon > 0$,
$$\sum_{X < x \le 2X}L_x(Y) \;=\; \sum_{X < x \le 2X}\rho(\gamma_x)\,\bigl(1 + O(Y^{-\delta'})\bigr),$$
with an implied constant depending on $\varepsilon$ only, in each of the two ranges:

- *(refereed range; inputs h134, h142)* $0 \le \eta < 2/135 = 1/67.5$, with $\delta' = \tfrac1{42} - \tfrac{45\eta}{28} - \varepsilon$;
- *(extended range; with Lemma D of h139, refereed [h147](../gap/h147/REPORT.md))* $0 \le \eta < 7/357 = 1/51$, with $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$.

Since $\rho(\gamma_x)/(c'\gamma_x^{1/3}) \to 1$ uniformly on the block when $\eta > 0$, this is the exact constant $c'$ of the vertex law at every $Y$, with no exceptional set, on the band segment $Y^{1/3 + \varepsilon} < x \le Y^{1/3 + 2/135}$ (refereed) or $x \le Y^{1/3 + 1/51}$ (extended). With Bourgain's exponent pair in place of $(1/6, 2/3)$ the ranges are $1/58.8$ and $1/44$.

**Corollary (the bottom block).** At $\eta = 0$, for every integer $Y$,
$$\sum_{z < x \le 2z}L_x(Y) = \sum_{z < x \le 2z}\rho(\gamma_x) + O\bigl(Y^{1/3 - 1/21 + \varepsilon}\bigr),$$
where $\sum_{z < x \le 2z}\rho(\gamma_x)$ is the block's deterministic finite-size value ($1.24$–$1.26$ times $c'Y^{1/3}\ln 2$ at $Y = 10^9$–$10^{10}$, Section 8). The exponent $1/21$ comes from Bound B with $O(1)$ pieces; Bound A gives $1/42$. Both are in the refereed range. This corrects section 165 of the log, which listed the bottom segment as uncontrolled.

**What Theorem K is not.** It is not the constant on the whole band: in the logarithmic measure of the band ($\ln x$ from $\tfrac13\ln Y$ to $\tfrac12\ln Y$, total length $\tfrac16\ln Y$) the refereed range covers a share $6\cdot2/135 = 8.9$ % of $\mu$ and the extended range $6/51 = 11.8$ %. The method has a ceiling: with the piece count $P \asymp R^{4/3}$ (h138, computed; h139, proved modulo Davenport–Schinzel) it cannot reach past $X = Y^{2/5}$ even under the exponent-pair conjecture (Section 7.4), so everything above $X = Y^{2/5}$, three fifths of the band in log measure (and in particular the top third, $x > Y^{4/9}$), is outside its reach even under the exponent-pair conjecture. The constant at every $Y$ on the whole band, hence at every prime, remains open; the complementary tool there is the depth channel (Theorem H, sections 159, 162, 168 of the log), see Section 10.

**Novelty.** Theorem P (`LOCATOR_THEOREMS_25DEC.md`, Section 5) gives the constant $c'$ at almost every $Y$; Theorem D (same note, Section 5) gives the exponent $1/3 + o(1)$ at every $Y$ with a constant about $100$ times $c'$. Theorem K is the first statement with the exact constant that holds at every $Y$, for a part of the band. The literature has only the order of magnitude (Section 9). A by-product (Section 4, h139) is an elementary closed form for the boundary of the vertex region and for the vertex density, $\rho_W(\gamma) = \int_0^1\min_{k \le W}(k^2\gamma + \|k\beta\|)\,d\beta$, hence an elementary integral for $c'$.

## 1. Setting and notation

- Band $z < x \le A$, points $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$, lower convex hull, strict vertices (collinear points are not vertices; the monotone chain pops them with a $\le 0$ test).
- Block $[X, 2X]$, $X = Y^{1/3 + \eta}$, $0 \le \eta \le 1/6$; $N \asymp X$ points per block.
- Local parameters at $x$: $\alpha_x = \{Y/x\}$ (the offset), $\beta_x = Y/x^2 = B_x + \beta'_x$ with $B_x = \lfloor\beta_x\rfloor$ and $\beta'_x = \{Y/x^2\}$ (the slope residue), $\gamma_x = Y/x^3$ (the curvature). On a block, $\gamma \asymp Y/X^3 = Y^{-3\eta}$, and $\gamma$ varies by a factor $8$ across the block, with $d\gamma/dx = -3\gamma/x$.
- Locality radius $R(x) = 2x^{3/2}/\sqrt Y = 2/\sqrt{\gamma_x}$; on a block $R \asymp 2Y^{3\eta/2}$. Window half-width $W = 1.5R + 3$ (the local hull is taken over $\lvert k\rvert \le W$).
- Vertex density of the law per unit $x$: $c'Y^{1/3}/x = c'\gamma_x^{1/3}$; the law mean of a block is $c'Y^{1/3}\ln 2$ for $\eta > 0$ in the limit.
- $e(t) = \exp(2\pi it)$; $\{t\}$ the fractional part; $\|t\|$ the distance to the nearest integer; $D_N$ the *extreme* discrepancy of a point set of size $N$ in $[0, 1)^2$ (the supremum over all axis-parallel boxes $[u, v) \times [p, q)$ of $\lvert\text{count}/N - \text{area}\rvert$). The Erdős–Turán–Koksma inequality bounds the extreme discrepancy; the star discrepancy (anchored boxes) is at most the extreme one and at least a quarter of it. (Fix of h142: the first version said "star" and used the constant of the extreme one.)

## 2. Locality (Lemma A; proved)

**Lemma A** ([h129](../gap/h129/NOTE.md), Section 1). Let $\ell$ be the $x$-length of a hull edge with right endpoint $b$. Then $\ell \le 2b^{3/2}/\sqrt Y$. Consequently $b^+(x)$ is a strict vertex of the global lower hull if and only if it is a strict vertex of the lower hull of the points $\{b^+(x') : \lvert x' - x\rvert \le R\}$ for any $R \ge 2.1\,x^{3/2}/\sqrt Y + 1$ (for $x \ge 8$).

*Proof sketch.* Edge bound: the edge joins $b^+(a), b^+(b)$ with $a < b$, $\ell = b - a$, midpoint $m$. Every point of the region $\{xy \ge Y + 1\}$ lies on or above the edge, so $b^+(m) \le Y/m + 1$ lies on or above the chord. The chord of the convex function $Y/x$ at the midpoint exceeds the function by at least $\min f''\cdot\ell^2/8 = (2Y/b^3)\ell^2/8 = Y\ell^2/(4b^3)$, and the chord of $b^+(a), b^+(b)$ lies above the chord of the curve. Hence $Y/m + 1 \ge Y/m + Y\ell^2/(4b^3)$, i.e. $\ell \le 2b^{3/2}/\sqrt Y$. Locality: if $b^+(x)$ is not a global vertex it lies on or above a global edge whose endpoints are within $R$ of $x$ by the edge bound, so it is not a strict local vertex; if it is a global strict vertex, the local hull lies above the global one and touches it at $x$, and a local edge through $x$ would force the global hull to be affine across $x$. $\square$

*Check* (`h129/lemma.py`, registered): local against global vertex status, $0$ mismatches of $2945$ ($Y = 10^7$, every $x$) and of $2000$ random $x$ at $10^8$; the maximal edge length per $x$-octave divided by $x^{3/2}/\sqrt Y$ is $1.72$–$1.95$ against the bound $2$.

So $L_x(Y)$ is a function of the floor values $\lfloor Y/x'\rfloor$ for $\lvert x' - x\rvert \le R(x)$, hence of the single real $Y/x$ and the integer $x$: through $Y/x' = (Y/x)/(1 + (x' - x)/x)$ it depends on $\alpha_x$ exactly and on $\lfloor Y/x\rfloor$ through $\lfloor Y/x\rfloor k/x \bmod 1$, $\lvert k\rvert \le R$, i.e. on $Y \bmod x$ exactly and on $Y \bmod x^2$ at resolution $x/R(x)$.

## 3. Parametrisation (Lemma 1; proved, exceptional set proved modulo the exponent pair)

**Lemma 1** ([h133](../gap/h133/PROOF.md), Section 1; exceptional set as corrected in [h134](../gap/h134/REPORT.md), item 1, and [h142](../gap/h142/REPORT.md), item 4). For $\lvert k\rvert \le W$,
$$\frac{Y}{x + k} = \frac{Y}{x}\Bigl(1 + \frac kx\Bigr)^{-1} = (n + \alpha) - k\beta + k^2\gamma - k^3\delta + \dots,\qquad n = \lfloor Y/x\rfloor,\ \delta = Y/x^4 .$$
The local heights are $n - kB + \lfloor\alpha - k\beta' + k^2\gamma - k^3\delta + \dots\rfloor$. The affine part $n - kB$ does not change the lower hull's vertex set. The remainder after the quadratic term is at most $\sum_{j \ge 3}\lvert k\rvert^jY/x^{j + 1} \le 54\,x^{1/2}Y^{-1/2}(1 + o(1)) \ll X^{1/2}Y^{-1/2}$ on the block. Hence, with
$$\Phi(\alpha, \beta'; \gamma) := \text{the strict-vertex indicator at } k = 0 \text{ of the lower hull of } \{(k, \lfloor\alpha - k\beta' + k^2\gamma\rfloor) : \lvert k\rvert \le W\},$$
one has $L_x(Y) = \Phi(\alpha_x, \beta'_x; \gamma_x)$ for all $x \in [X, 2X]$ outside an exceptional set $E_X(Y)$.

*Exceptional set.* A height error $\varepsilon_x \ll X^{1/2}Y^{-1/2}$ at the point $x + k$ can change a floor only when $\{Y/(x + k)\}$ lies within $\varepsilon_x$ of an integer. For one integer $Y$ this is not a probability statement: the number of exceptional $x$ in a block is at most
$$(2W + 1)\cdot\#\{x' \in [X - W, 2X + W] : \{Y/x'\} \in [0, \varepsilon) \cup (1 - \varepsilon, 1)\} \le (2W + 1)\,N\,(2\varepsilon + D^{(1)}_N),$$
where $D^{(1)}_N$ is the one-dimensional discrepancy of $\{Y/x'\}$ over the block, bounded in Section 6 (the modes $h \ne 0$, $k = 0$) by $Y^{-\delta(\eta) + \varepsilon}$ with the same exponent pair. So
$$\lvert E_X(Y)\rvert \ll \frac{X^3}{Y} + WNY^{-\delta(\eta) + \varepsilon},$$
and relative to the block mean $\asymp Y^{1/3}$ the second term is $Y^{3\eta/2 + 1/3 + \eta - \delta - 1/3} = Y^{5\eta/2 - \delta(\eta) + \varepsilon}$, which is below $Y^{-\delta'}$ in both ranges since $\delta(\eta) > 3\eta/2$ there (h142, item 4: the first version wrote $7\eta/2$, one $\eta$ too many); the first term is $Y^{3\eta}$, below $Y^{1/3}$ for $\eta < 1/9$. The exceptional set is counted on the whole block and does not involve $\gamma$; the sub-block repair of Section 6 leaves it unchanged. Label: proved modulo the pair.

*Check* (exact integer arithmetic, `h134/ref_lemma1.py`; second-order floors $\lfloor(r_1x^2 - kr_2x + k^2Y)/x^3\rfloor$ with $r_1 = Y \bmod x$, $r_2 = Y \bmod x^2$): mismatches between $L_x$ and $\Phi$ are $2/460$, $1/3713$, $1/2287$ at $10^8$ and $2/994$, $2/10001$, $0/1100$ at $10^9$, in blocks with $X^2/Y$ from $0.001$ to $0.9$; rates $\le 4\cdot10^{-3}$ per $x$, not growing with $X^2/Y$, and genuine Taylor truncation (at $x = 626$, $W = 7$, the fourth-order term $k^4Y/x^5 \approx 2.5\cdot10^{-3}$ at $k = 7$ changes a floor with the observed frequency). The crude bound is far from sharp.

$\Phi$ is well defined on the torus $(\alpha, \beta') \in (\mathbb R/\mathbb Z)^2$: $\alpha \to \alpha + 1$ shifts all heights by $1$, $\beta' \to \beta' + 1$ shifts the height at $k$ by $-k$; both are affine changes, which leave the hull's vertex set invariant.

## 4. The boundary function: one interval (Lemma I), piecewise linear (Lemma C), the exact formula (Theorem 1), the deciding offset (Corollary 2), and Lemma D

Fix $(\beta', \gamma)$ and write $h_k(\alpha) = \lfloor\alpha + c_k\rfloor$ with $c_k = -k\beta' + k^2\gamma$, $c_0 = 0$, so $h_0 = 0$ on $\alpha \in [0, 1)$. With $d_k = h_k - h_0$ the point $0$ is a strict vertex of the lower hull iff
$$\min_{k > 0}\frac{d_k}{k} \;>\; \max_{j > 0}\frac{-d_{-j}}{j}\qquad(\ast)$$
(the chord from $(-j, h_{-j})$ to $(k, h_k)$ passes strictly above $(0, h_0)$ iff $k\,d_{-j} + j\,d_k > 0$; dividing by $jk$ and taking the min over $k$ and the max over $j$ gives $(\ast)$).

### 4.1 Lemma I and Lemma C (proved, refereed)

**Lemma I** ([h135](../gap/h135/PROOF.md), Section 1; independently [h134](../gap/h134/REPORT.md), item 3). For fixed $(\beta', \gamma)$ the vertex status at $0$ is non-decreasing in $\alpha \in [0, 1)$. Hence $\{\alpha : \Phi(\alpha, \beta'; \gamma) = 1\} = [a(\beta'), 1)$ for a function $a(\beta') \in [0, 1]$ ($a = 1$: empty; $a = 0$: full), one cyclic interval on $\mathbb R/\mathbb Z$ with the fixed endpoint $1 \equiv 0$.

*Proof.* On $[0, 1)$, $h_0 = 0$ is constant, and each $h_k$ with $k \ne 0$ is non-decreasing: it jumps by $1$ exactly once, at $\alpha = t_k := 1 - \{c_k\}$, or not at all if $c_k \in \mathbb Z$. The left side of $(\ast)$ is non-decreasing in each $d_k$, $k > 0$, and the right side is non-increasing in each $d_{-j}$, $j > 0$. So the truth value of $(\ast)$ can only pass from false to true as $\alpha$ increases. The status at $\alpha + 1$ equals the status at $\alpha$ (all heights shift by $1$), which gives the cyclic statement. $\square$

*Checks.* $800$ random sections ($200$ per $R \in \{10, 30, 100, 300\}$, grid of $4000$ values of $\alpha$): every section has exactly one upward jump, $0$ violations (`h135/lemmaI_var.py`); $340$ sections at $R = 5.7, 45, 128, 362$: components histogram $\{1\}$ only, $0$ monotonicity failures (`h134/ref_interval.py`). The mean interval length $1 - \mathbb E_{\beta'}a$ is $0.2417, 0.1137, 0.05103, 0.024532$ at $R = 10, 30, 100, 300$ against $c'\gamma^{1/3} = 0.2368, 0.1139, 0.05103, 0.024531$: equal to four digits from $R = 30$ on (the $2$ % excess at $R = 10$ is the finite-size excess of the bottom of the band). h142 reproduced $0.11373$ and $0.24173$ with own code.

**Lemma C** ([h135](../gap/h135/PROOF.md), Section 2). $a : \mathbb R/\mathbb Z \to [0, 1]$ is continuous and piecewise linear. On each linear piece $a(\beta') = t_{k^{\ast}}(\beta') = 1 - \{-k^{\ast}\beta' + k^{\ast 2}\gamma\}$ for one index $k^{\ast} = k^{\ast}(\beta') \ne 0$, the *deciding offset*, so $a' = k^{\ast}$ there. Consequently
$$\mathrm{Var}(a) = \int_0^1\lvert a'(\beta')\rvert\,d\beta' = \mathbb E_{\beta'}\lvert k^{\ast}(\beta')\rvert \le \max_{\beta'}\lvert k^{\ast}\rvert \le W = 1.5R + 3 .$$

*Proof.* Between the wrap points (the $\beta'$ at which some $c_k \in \mathbb Z$) the integer parts $\lfloor c_k\rfloor$ are constant and the thresholds $t_k$ move continuously with slope $k$ in $\beta'$. By Lemma I, $a$ is the smallest threshold value $t$ for which $(\ast)$ holds with the set $S(t) = \{k : t_k \le t\}$ switched on; $(\ast)$ is monotone in $S$ and $S(t)$ grows with $t$, so $a = t_{k^{\ast}}$ for the index whose switch-on completes $(\ast)$. When two thresholds cross, the two candidate values coincide, so $a$ is continuous there; between crossings $k^{\ast}$ is constant. At a wrap of $t_k$ at $\beta'_0$ (where $c_k(\beta'_0) = m \in \mathbb Z$): just below, $d_k(\alpha) = m - 1 + \mathbf 1[\alpha \ge \delta]$; just above, $d_k(\alpha) = m + \mathbf 1[\alpha \ge 1 - \delta]$, with $\delta \to 0$; on $\alpha \in [\delta, 1 - \delta]$ both equal $m$ and the other $d_j$ are unchanged, so the status on $[\delta, 1 - \delta]$ is the same on both sides and $a$ moves by at most $\delta$: continuous. $\lvert k^{\ast}\rvert \le W$ since all indices lie in $[-W, W]$. $\square$

*Checks.* On a grid of $20\,000$ values of $\beta'$ the part of $\sum\lvert\Delta a\rvert$ carried by steps larger than the maximal continuous step is exactly $0$ at $R = 10, 30, 100$ (no jumps); the slopes on the grid are integers to rounding; grid convergence of $\mathrm{Var}(a)$ at $R = 30$: $2.5103, 2.5147, 2.5157$ at $M = 5000, 20\,000, 40\,000$ (`h135/decomp.py`, `pieces.py`; h142 reproduces $2.5147$ at $M = 20\,000$ and $1.2930$ at $R = 10$).

*The same argument in $\gamma$ (h142, Section 1; proved).* Every threshold $t_k$ moves by $k^2\,\Delta\gamma$ when $\gamma$ moves by $\Delta\gamma$; sandwiching the switched-on sets between the old ones shifted by $\pm W^2\Delta\gamma$ gives, for every $\beta'$,
$$\lvert a(\beta'; \gamma + \Delta\gamma) - a(\beta'; \gamma)\rvert \le W^2\lvert\Delta\gamma\rvert .$$
This is the only bound on the $\gamma$-sensitivity that uses refereed inputs alone. Since $W^2\gamma = (3/\sqrt\gamma + 3)^2\gamma \to 9$, a relative change $\Delta\gamma/\gamma$ moves the boundary by up to $9\,\Delta\gamma/\gamma$ in $\alpha$, which must be compared with the region's width $\rho(\gamma) \asymp \gamma^{1/3}$: see Section 6.

### 4.2 The exact formula (Theorem 1; proved, refereed h147) and the deciding offset (Corollary 2)

**Theorem 1** ([h139](../gap/h139/PROOF.md), Section 2). Let $m_W(\beta') = \min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta'\|\bigr)$. Then for every $\beta'$ and every $\gamma > 0$,
$$a(\beta') = 1 - m_W(\beta'),\qquad\text{i.e. the vertex set in } \alpha \text{ is } [\,1 - m_W(\beta'),\ 1).$$
Since $m_W \le \gamma + \|\beta'\| \le \gamma + 1/2 < 1$ for $\gamma < 1/2$, the interval is never empty there.

*Proof.* Write $w_k = \{k\beta'\}$, $n_k = \lfloor k\beta'\rfloor$, so $h_k = \lfloor\alpha + k^2\gamma - w_k\rfloor - n_k$ and $h_{-k} = \lfloor\alpha + k^2\gamma + w_k\rfloor + n_k$. The vertex condition is $k\,h_{-j} + j\,h_k \ge 1$ for all $1 \le j, k \le W$.

*Necessity.* The pair $(k, k)$ requires $h_k + h_{-k} \ge 1$, i.e. $\lfloor t - w_k\rfloor + \lfloor t + w_k\rfloor \ge 1$ with $t = \alpha + k^2\gamma$ (the $n_k$ cancel). For $t < 1$ the first floor is $0$ iff $t \ge w_k$ (else $-1$) and the second is $1$ iff $t + w_k \ge 1$ (else $0$), so the sum is $\ge 1$ iff $t \ge \max(w_k, 1 - w_k) = 1 - \|k\beta'\|$; for $t \ge 1$ both hold. Hence a vertex at $\alpha$ forces $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for every $k \le W$, i.e. $\alpha \ge 1 - m_W$.

*Sufficiency.* Let $\alpha \ge 1 - m_W$, so $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for all $k \le W$. Put $F_j = \lfloor\alpha + j^2\gamma + w_j\rfloor$ and $G_k = \lfloor\alpha + k^2\gamma - w_k\rfloor$. If $w_j \le 1/2$ then $\|j\beta'\| = w_j$ and $\alpha + j^2\gamma + w_j \ge 1$; if $w_j > 1/2$ then $\|j\beta'\| = 1 - w_j$ and $\alpha + j^2\gamma + w_j \ge 2w_j > 1$: so $F_j \ge 1$. Likewise $\alpha + k^2\gamma - w_k \ge 1 - 2w_k \ge 0$ (case $w_k \le 1/2$) or $\ge 0$ (case $w_k > 1/2$): so $G_k \ge 0$. Now
$$k\,h_{-j} + j\,h_k = kF_j + jG_k + (k\,n_j - j\,n_k) = kF_j + jG_k + j\,w_k - k\,w_j \;\ge\; k(1 - w_j) + j\,w_k \;>\; 0,$$
using $k n_j - j n_k = k(j\beta' - w_j) - j(k\beta' - w_k) = j w_k - k w_j$. An integer $> 0$ is $\ge 1$, so every pair passes and $0$ is a strict vertex. $\square$

*Checks* (`h139/verify_formula.py`, $4000$ grid and $4000$ random $\beta'$ per $R$, against the exact model with the binary search of h135): $\max\lvert(1 - a) - m_W\rvert = 1\cdot10^{-16}, 4\cdot10^{-16}, 6\cdot10^{-15}, 6\cdot10^{-14}$ at $R = 10, 30, 100, 300$ (floating-point noise); `h139/ratio.py`: $(1 - a)/m_W = 1.000\,000\,000\,000$ on $3 \times 8000$ grid points.

Lemma I and Lemma C are immediate from Theorem 1: $a$ is one minus a minimum of finitely many continuous piecewise-linear functions of $\beta'$ with slopes $\pm k$. In $\gamma$, $a$ is one minus a minimum of linear functions, hence concave and piecewise linear with slope $-k^{\ast 2}$.

**Corollary 2** (h139, Section 3; proved, refereed h147). On a linear piece of $a$, $a(\beta') = 1 - k_0^2\gamma - \|k_0\beta'\|$ for the minimising $k_0$, so $\lvert k^{\ast}\rvert = k_0$: the deciding offset is the minimiser of $k^2\gamma + \|k\beta'\|$ (at a tie, the smallest). Consequently, for every $\beta'$,
$$\gamma\,k^{\ast 2} \le m_W(\beta') = 1 - a(\beta') .$$
Check: $\lvert k^{\ast}\rvert = k_0$ on all $32\,000$ sections of `verify_formula.py`; $\max_{\beta'}\gamma k^{\ast 2}/(1 - a) = 0.9992, 0.9991, 0.9981$ at $R = 30, 100, 300$ (`ratio.py`).

*A refuted conjecture.* The first version of this manuscript conjectured $\lvert k^{\ast}\rvert \le \gamma^{-1/3} + 1$ (its open item 1). h139 refutes it: at $R = 300$ ($\gamma^{-1/3} = 28.2$) the exact scan gives $\lvert k^{\ast}\rvert = 30$ at $\beta' = 7/30$ (the $29$ of Section 8's table was read from grid slopes), and at $R = 1000$ ($\gamma^{-1/3} = 63.0$) $\lvert k^{\ast}\rvert = 69$ at $\beta' = 2/69$. The right statement is a bound on $\lvert k^{\ast}\rvert^3\gamma$:

### 4.3 Lemma D (proved by Minkowski's theorem; refereed [h147](../gap/h147/REPORT.md), constant $3/2$ confirmed)

**Lemma D** (h139, Section 4). For every $\beta'$ and every $\gamma \in (0, 1/2)$ with $W \ge (3/2)^{1/3}\gamma^{-1/3}$ (true in the application, $W = 1.5R + 3 = 3\gamma^{-1/2} + 3$):
$$1 - a(\beta') = m_W(\beta') \le (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3},\qquad \lvert k^{\ast}\rvert \le \sqrt{m_W/\gamma} \le (3/2)^{1/3}\gamma^{-1/3} = 1.1447\,\gamma^{-1/3},$$
i.e. $\lvert k^{\ast}\rvert^3\gamma \le 3/2$, and $k^{\ast 2} \le (3/2)^{2/3}\gamma^{-2/3} = 1.3104\,\gamma^{-2/3}$.

*Proof.* Let $t = m_W(\beta')$. The lattice $\Lambda = \{(k, n - k\beta') : k, n \in \mathbb Z\}$ has determinant $1$, and the body $B_t = \{(k, y) : k^2\gamma + \lvert y\rvert \le t\}$ is convex, symmetric, of area $\int_{-\sqrt{t/\gamma}}^{\sqrt{t/\gamma}}2(t - k^2\gamma)\,dk = \tfrac83\,t^{3/2}\gamma^{-1/2}$. A nonzero lattice point in $B_t$ has $k \ne 0$ (for $k = 0$, $\lvert n\rvert \le t < 1$ forces $n = 0$) and $\lvert n - k\beta'\rvert \ge \|k\beta'\|$, so $k^2\gamma + \|k\beta'\| \le t$ with $\lvert k\rvert \le \sqrt{t/\gamma} \le W$; by the definition of $t$ as the minimum this is possible only with equality, so the interior of $B_t$ contains no nonzero lattice point. Minkowski's theorem gives $\mathrm{area}(B_t) \le 4$, i.e. $t \le (3/2)^{2/3}\gamma^{1/3}$. The bound on $k^{\ast}$ follows from Corollary 2. $\square$

*Sharp constant (computed, not proved).* At $\beta' = p/q$ the deciding offset is $q$ iff $\gamma \le C(p, q)/q^3$ with $C(p, q) = \min_{1 \le k < q}\mathrm{dist}_q(kp)/(1 - k^2/q^2)$; `h139/supC.py` over all $q \le 600$ gives $\sup C = 4/3$ (at $(1, 2)$, approached along $p = 2$: $1.33185$ at $q = 599$), and no grid or random scan exceeds the rational maxima ($1.08, 0.96, 1.098, 1.2$ at $R = 10, 30, 100, 300$; $1.314$ at $R = 1000$). So $\sup\lvert k^{\ast}\rvert^3\gamma = 4/3$ is the apparent truth; everything below uses the proved $3/2$.

*Consequences used below.* (i) $\mathrm{Var}(a) = \mathbb E_{\beta'}\lvert k^{\ast}\rvert \le 1.1447\,\gamma^{-1/3}$ for every $\gamma < 1/2$, deterministic; measured $\mathbb E\lvert k^{\ast}\rvert\,\gamma^{1/3} = 0.441, 0.414, 0.409, 0.408$ at $R = 10, 30, 100, 300$ (`verify_formula.py`), i.e. the mean is $0.41$ of the maximum. (ii) $\lvert\partial a/\partial\gamma\rvert = k^{\ast 2} \le 1.3104\,\gamma^{-2/3}$ for every $(\beta', \gamma)$: the deciding-offset lemma "in both variables" that h142 asked for. (iii) The number of linear pieces of $a$: by Lemma D only $k \le K_0 = (3/2)^{1/3}\gamma^{-1/3}$ can attain the minimum, so $a$ is the lower envelope of $\sum_{k \le K_0}2k \asymp K_0^2 \asymp \gamma^{-2/3}$ segments; the Davenport–Schinzel bound for lower envelopes of segments ($\lambda_3(n) = O(n\,\alpha(n))$, recalled) gives $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3})$, matching the measured $P = 0.28\,R^{4/3}$ (Section 7.3).

*Consequence for the shape of $\Phi$ and the carry identity (refereed).* $\Phi(\alpha, \beta') = \mathbf 1[\alpha \ge a(\beta')]$: the indicator of the region above the graph of a continuous piecewise-linear function with integer slopes. On a piece with slope $k$, in the coordinates $u_k = \alpha - k\beta' \bmod 1$ the region is axis-parallel, $\{u_k \ge c\}$, and the exact carry identity $\mathbf 1[\{u\} + \{v\} \ge 1] = \{u\} + \{v\} - \{u + v\}$ gives, on that piece,
$$\Phi(\alpha_x, \beta'_x) = \{Y/x\} + \{c_k(x)\} - \{Y/x + c_k(x)\},\qquad c_k(x) = -kY/x^2 + k^2Y/x^3,$$
three one-dimensional sawtooth functions of smooth phases ([h134](../gap/h134/REPORT.md), item 5). This is the local form of the depth-phase relation $\varphi_v = \{\delta_v\}$ of section 163: the vertex event on a piece is a carry.

## 5. The mean (proved modulo the vertex law in affine-invariant form)

**Proposition M.** Under $(\alpha, \beta')$ uniform on $[0, 1)^2$ and fixed $\gamma$, $\mathbb E\,\Phi(\cdot, \cdot; \gamma) = \rho(\gamma)$, the vertex density per unit $x$ of the lattice in uniformly random position relative to a parabola of curvature $2\gamma$; and $\rho(\gamma) = c'\gamma^{1/3}(1 + o(1))$ as $\gamma \to 0$.

*Why.* A horizontal shift $u$ of the lattice relative to the parabola changes $\beta$ by $2\gamma u$, so $\beta'$ uniform is $u$ uniform over a parabola segment of length $1/(2\gamma) \gg R$, and $\alpha$ uniform is the vertical shift; the configuration $\lfloor\alpha - k\beta' + k^2\gamma\rfloor$ is therefore the real-parameter model of the vertex manuscript at curvature parameter $\gamma$. Its hull-vertex density equals the vertex law's density $c'Y^{1/3}/x = c'\gamma^{1/3}$ as $\gamma \to 0$ by the law's affine invariance (section 38 of the log, registered $4/4$; the general-curve form of Theorem 3.1 of the locator note, proved modulo routine assembly). Label: proved modulo the vertex law. Remark (h142, item 5): at fixed $x$ with $Y$ varying, $(\{Y/x\}, \{Y/x^2\})$ runs along $x$ parallel lines of slope $1/x$ with $\beta'$-spacing $1/x$, uniform at the resolution $1/W \gg 1/x$ at which $\Phi$ depends on $\beta'$; this is why the real-parameter vertex law and the uniform-$(\alpha, \beta')$ model have the same mean.

*Closed form (h139, Section 5(c); proved in the model, refereed h147: $\gamma^{-1/3}\rho = 0.6925437$ at $\gamma = 10^{-8}$).* By Theorem 1 the vertex set at fixed $\beta'$ has length $m_W(\beta')$, so
$$\rho_W(\gamma) = \int_0^1\min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta\|\bigr)\,d\beta,\qquad c' = \lim_{\gamma \to 0}\gamma^{-1/3}\int_0^1\min_{k \ge 1}\bigl(k^2\gamma + \|k\beta\|\bigr)\,d\beta .$$
`h139/rho_formula.py`: $\gamma^{-1/3}\rho = 0.69409, 0.69242, 0.69233, 0.69257, 0.692555, 0.692537$ at $\gamma = 10^{-2}, \dots, 10^{-7}$ (grid integration, error about $10^{-5}$ at the last two), against $c' = 0.692543$. The identity of this integral with $2^{4/3}I/\pi^2$, $I$ the Balog–Deshouillers constant, is a separate task (h145).

*Checks (computed).* Monte Carlo over uniform $(\alpha, \beta')$: $\mathbb E\,\Phi/(c'\gamma^{1/3}) = 1.066, 1.010, 1.032$ at $R = 5.7, 45, 362$ (`h133/step2.py`); own code of the referee: $1.044, 1.021, 1.005$ at $R = 5.7, 45, 128$ (`h134/ref_interval.py`); the Lemma I check above gives agreement to four digits at $R = 30, 100, 300$ from the mean interval length. At $R = 2$ every point is a vertex ($\mathbb E\,\Phi = 1$ against $c'\gamma^{1/3} = 0.69$): the finite-size excess of the bottom block, deterministic, is the difference between $\sum_x\rho(\gamma_x)$ and $c'Y^{1/3}\ln 2$ there.

## 6. Discrepancy of $(\{Y/x\}, \{Y/x^2\})$ for a single $Y$ (proved modulo recalled exponent pairs), and the $\gamma$-variation across a block

For one integer $Y$ the points $(\alpha_x, \beta'_x)$, $x \in [X, 2X]$, have the Weyl sums
$$S_{h,k} = \sum_{X < x \le 2X}e\bigl(hY/x + kY/x^2\bigr).$$
For $h \ne 0$ and $\lvert k\rvert \le hX/6$ the phase $f(x) = hY/x + kY/x^2$ has $f' = -hY/x^2 - 2kY/x^3$ and $f'' = 2hY/x^3 + 6kY/x^4$, so $f^{(j)} \asymp FX^{-j}$ with $F = hY/X \ge X$ (as $X^2 \le Y \le hY$); the brackets $1 + (j + 1)k/(hx)$ multiplying the $h$-term of $f^{(j)}$ lie in $[1/3, 5/3]$ for $j \le 3$, which is what the pair $(1/6, 2/3) = AB(0, 1)$ requires (h142, item 2). An exponent pair $(\kappa, \lambda)$ (in the convention $\sum e(f) \ll (\lvert f'\rvert)^\kappa N^\lambda$ for $\lvert f'\rvert \asymp F/X$ on a range of length $N \asymp X$) gives
$$\frac{\lvert S_{h,k}\rvert}{N} \ll \Bigl(\frac{hY}{X^2}\Bigr)^\kappa X^{\lambda - 1} = h^\kappa\,Y^{-s(\eta)},\qquad s(\eta) = (1 + 2\kappa - \lambda)\Bigl(\frac13 + \eta\Bigr) - \kappa .$$
The three pairs used: $(1/2, 1/2)$ gives $s = 3\eta/2$; $(1/6, 2/3)$ (van der Corput's $AB$-process, classical, recalled) gives $s = \tfrac23(\tfrac13 + \eta) - \tfrac16 = \tfrac1{18} + \tfrac{2\eta}3$; Bourgain's $(13/84, 55/84)$ (recalled) gives $s = \tfrac{55}{84}(\tfrac13 + \eta) - \tfrac{13}{84} = \tfrac{4}{63} + \tfrac{55\eta}{84}$.

For $h = 0$, $k \ne 0$: $f' = -2kY/x^3$; the first-derivative test (Kusmin–Landau) gives $\lvert S_{0,k}\rvert/N \ll Y^{-1/3 + 2\eta}/k$ when $\lvert f'\rvert < 1/2$ on the block, i.e. $k < Y^{3\eta}/4$; for larger $k$ the second-derivative test gives $\lvert S_{0,k}\rvert/N \ll k^{1/2}Y^{-1/6 - 2\eta} + k^{-1/2}Y^{-1/6 + \eta}$, which is $\le Y^{-\delta(\eta)}$ for $\eta < 5/66$ (the fix of [h134](../gap/h134/REPORT.md), item 4; it changes no range).

Erdős–Turán–Koksma in two dimensions with $H \le X/6$:
$$D_N \ll \frac1H + \sum_{0 < \lvert h\rvert \le H}\ \sum_{\lvert k\rvert \le H}\frac{\lvert S_{h,k}\rvert/N}{\max(1, \lvert h\rvert)\max(1, \lvert k\rvert)} + \sum_{0 < \lvert k\rvert \le H}\frac{\lvert S_{0,k}\rvert/N}{\lvert k\rvert} \ll \frac1H + H^\kappa Y^{-s}\log^2H + Y^{-1/3 + 2\eta},$$
and the choice $H = Y^{s/(1 + \kappa)}$ gives $D_N \ll Y^{-\delta(\eta) + \varepsilon}$ with $\delta = s/(1 + \kappa)$:
$$\delta_{(1/2, 1/2)}(\eta) = \eta,\qquad \delta_{(1/6, 2/3)}(\eta) = \frac{1/18 + 2\eta/3}{7/6} = \frac1{21} + \frac{4\eta}7,\qquad \delta_{\rm Bourgain}(\eta) = \frac{4/63 + 55\eta/84}{97/84} = 0.0550 + 0.567\,\eta .$$
The pair $(1/6, 2/3)$ beats the trivial pair for $\eta < 1/9$.

*Sub-blocks.* On a sub-interval of length $L = X/m'$ the exponent-pair bound is $(F/X)^\kappa L^\lambda$, a loss $(X/L)^{1 - \lambda} = m'^{1/3}$ per normalised Weyl sum for $(1/6, 2/3)$, hence
$$D_{\rm sub} \ll Y^{-\delta(\eta) + \varepsilon}\,m'^{(1 - \lambda)/(1 + \kappa)} = Y^{-\delta(\eta) + \varepsilon}\,m'^{2/7}\qquad(\text{Bourgain: } m'^{29/97}).$$

*The $\gamma$-variation across a block (the gap found by h142; repaired).* The indicator at $x$ is $\Phi(\alpha_x, \beta'_x; \gamma_x)$ with $\gamma_x$ varying by a factor $8$ across the block, while Bound A and Bound B treat one region $\{\alpha \ge a(\beta'; \gamma)\}$ at a time. The first version said the variation "is absorbed in the $\varepsilon$" by sub-blocks on which $\gamma$ is constant to $1 + O(Y^{-\varepsilon})$. That is void: the region's width is $\rho(\gamma) \asymp Y^{-\eta}$, and the boundary must move by $o(\rho)$ across a sub-block, which the refereed Lipschitz bound of Section 4.1 ($\lvert\Delta a\rvert \le W^2\Delta\gamma \approx 9\,\Delta\gamma/\gamma$) guarantees only when $\Delta\gamma/\gamma = o(Y^{-\eta})$. Over a sub-block of length $X/m'$, $\Delta\gamma \le 3\gamma/m'$ (from $d\gamma/dx = -3\gamma/x$), so:

- *(refereed inputs)* $\lvert\Delta a\rvert \le W^2\Delta\gamma \le 27/m'$; this is $o(\rho)$ iff $m' \gg Y^{\eta}$; take $m' = Y^{\eta + \varepsilon'}$.
- *(with Lemma D)* $\lvert\Delta a\rvert \le \sup k^{\ast 2}\,\Delta\gamma \le 1.3104\,\gamma^{-2/3}\cdot3\gamma/m' = 3.93\,\gamma^{1/3}/m' \le 5.7\,\rho(\gamma)/m'$; relative size $1/m'$, so $m' = Y^{\varepsilon}$ suffices.

Measured (`h142/gamma_shift.py`, $M = 20\,000$ at $R = 30$, $8000$ at $R = 100$): $\sup_{\beta'}\lvert\Delta a\rvert = 0.0002, 0.0016, 0.0114$ at $R = 30$ for $\Delta\gamma/\gamma = 10^{-3}, 10^{-2}, 10^{-1}$, against $\gamma^{-2/3}\Delta\gamma = 0.00016, 0.00164, 0.01644$ and $W^2\Delta\gamma = 0.010, 0.102, 1.024$; at $R = 100$: $0.0001, 0.0008$ against $0.00007, 0.00074$. The sup shift equals $\gamma^{-2/3}\Delta\gamma$ within a factor $1.5$ and lies $50$–$100$ times below $W^2\Delta\gamma$; Lemma D's $1.31\,\gamma^{-2/3}$ is the proof of what was measured.

*Shifted frequencies.* Bound B of Section 7 needs the same bound for the points $(u_{k, x}, \beta'_x) = (\{Y/x - kY/x^2\}, \{Y/x^2\})$ with $\lvert k\rvert \le W$: their Weyl sums are $\sum_xe(hY/x + (h' - hk)Y/x^2)$, the same family with the second frequency shifted by $hk$. Since the second frequency enters $f''$ through $6(h' - hk)Y/x^4$ and $WY/X^4 \ll (Y/X^3)(R/X) \ll Y/X^3$, the exponent-pair bound holds for them with the same $\delta(\eta)$ (the frequencies needed are $\lvert k\rvert \le HW \le hX/6$ since $W \ll X$).

## 7. Assembly

### 7.1 Why Koksma–Hlawka does not apply

The first draft ([h133](../gap/h133/PROOF.md), Section 3) bounded $\lvert\sum_x\Phi(\alpha_x, \beta'_x) - N\rho\rvert$ by $V_{\rm HK}(\Phi)\,N\,D_N$ with the Hardy–Krause variation $V_{\rm HK}(\Phi) \ll 1 + \mathrm{Var}(a)$. This step is void: $\Phi = \mathbf 1[\alpha \ge a(\beta')]$ with $a$ continuous and piecewise linear of non-zero integer slopes is the indicator of a region with a tilted boundary, and such an indicator has infinite Vitali, hence infinite Hardy–Krause, variation (already the indicator of a triangle does: a grid of mesh $h$ meets a segment of slope $k \ne 0$ and length $\ell$ in $\asymp(1 + \lvert k\rvert)\ell/h$ cells, each with $\lvert\Delta^2\Phi\rvert = 1$, unbounded as $h \to 0$). The quantity measured in h133 ("$\beta'$-jumps at fixed $\alpha$", mean $0.25R^{2/3}$) is $\mathrm{Var}(a)$ by the Banach indicatrix, which controls the variation of $\Phi$ along lines, not the two-dimensional variation. Found independently by [h134](../gap/h134/REPORT.md) (item 5) and [h135](../gap/h135/PROOF.md) (Section 4); the ranges $\eta < 1/72$ (proved) and $1/40$, $1/30$ (conditional) of section 166 are withdrawn.

### 7.2 Bound A (strips; proved, refereed)

Fix $\gamma$. Cut $[0, 1)$ in $\beta'$ into $m$ equal intervals $I_i$ and let $\mathrm{osc}_i$ be the oscillation of $a$ on $I_i$, so $\sum_i\mathrm{osc}_i \le \mathrm{Var}(a)$. On the strip $[0, 1) \times I_i$ the region $\{\alpha \ge a(\beta')\}$ lies between the rectangles $[\max_{I_i}a, 1) \times I_i$ and $[\min_{I_i}a, 1) \times I_i$, whose areas differ by $\mathrm{osc}_i/m$, and the number of points $(\alpha_x, \beta'_x)$ in each rectangle is within $ND_N$ of $N$ times its area, $D_N$ the extreme discrepancy (with the star discrepancy the rectangle is a signed sum of four anchored boxes and the constant becomes $4$: h142, item 1). $N$ times the area of region $\cap$ strip also lies between the two rectangle areas. Summing over the $m$ strips,
$$\Bigl\lvert\sum_{X < x \le 2X}\Phi(\alpha_x, \beta'_x) - N\rho(\gamma)\Bigr\rvert \le mND_N + \frac{N\,\mathrm{Var}(a)}{m} \le 2N\sqrt{\mathrm{Var}(a)\,D_N}\qquad\bigl(m = \sqrt{\mathrm{Var}(a)/D_N}\bigr),$$
the constant $2 + o(1)$ once $m$ is rounded to an integer. No wrap problem: the region's $\alpha$-interval always ends at $1$ (Lemma I), $a \in [0, 1]$, and $a$ is continuous on the $\beta'$-circle (Lemma C), so no strip straddles a jump. With Lemma C, $\mathrm{Var}(a) \le W = 1.5R + 3$ (refereed); with Lemma D, $\mathrm{Var}(a) \le 1.1447\,\gamma^{-1/3}$ (refereed h147).

*Varying $\gamma$.* On a sub-block with $\gamma \in [\gamma_1, \gamma_2]$ let $a_- = \min$ and $a_+ = \max$ of $a(\beta'; \gamma)$ over that range. Each is continuous in $\beta'$ with the same Lipschitz and variation bounds as $a$ itself (a min or max of $W$-Lipschitz functions). Since $\mathbf 1[\alpha \ge a_+] \le \Phi(\alpha, \beta'; \gamma_x) \le \mathbf 1[\alpha \ge a_-]$ for every $x$ in the sub-block, Bound A applied to $a_\pm$ brackets the sum, and the two bracketing means differ by $N_{\rm sub}\int\lvert a_+ - a_-\rvert\,d\beta' \le N_{\rm sub}\sup\lvert\Delta a\rvert$, which Section 6 bounds by $27N_{\rm sub}/m'$ (refereed) or $5.7\,\rho N_{\rm sub}/m'$ (Lemma D). This is the repair of h142's item 1 (its item 7 replacement text).

### 7.3 Bound B (pieces; proved modulo the shifted-frequency bound of Section 6)

On a linear piece $I$ of $a$ with slope $k$, $\{\alpha \ge a(\beta')\} \cap (\mathbb R \times I) = \{u_k \ge c\} \cap (\mathbb R \times I)$ in the coordinates $(u_k, \beta')$, an axis-parallel rectangle; the restriction $\mathbf 1_I(\beta'_x)$ is handled by Vaaler majorants in $\beta'$ (modes $S_{0, j}$, which save $Y^{-1/3 + 2\eta}$, far more than needed). Each piece contributes at most $ND^{(k)}_N \ll NY^{-\delta(\eta) + \varepsilon}$ by Section 6, and with $P$ (written $P^{\prime}$ in the log, where $P$ is the pure part of the fluctuation) linear pieces (including the pieces on which $\Phi \equiv 0$ or $\equiv 1$),
$$\Bigl\lvert\sum_x\Phi - N\rho\Bigr\rvert \ll P\,N\,Y^{-\delta(\eta) + \varepsilon}.$$
Equivalently, by the carry identity of Section 4, the sum over a piece is three one-dimensional sawtooth sums along smooth phases, each bounded by the one-dimensional Erdős–Turán inequality with the same input. The $\gamma$-variation is handled as in 7.2 (sub-blocks and the bracketing functions $a_\pm$, whose piece counts are at most the sum of those of $a(\cdot; \gamma_1)$, $a(\cdot; \gamma_2)$ plus their crossings).

*The piece count $P$.* Refereed: $P \ll W^3 \asymp 3.4R^3$ (between two of the $\asymp W^2$ wrap events, $a$ is the upper envelope of at most $2W + 1$ lines, [h134](../gap/h134/REPORT.md)); h138 shows that Davenport–Schinzel gives no gain on this crude count. Computed ([h138](../gap/h138/PROOF.md), Section 3, grid-converged to $1$–$2$ %): $P = 0.28\,R^{4/3}$ with $P/R^{4/3} = 0.284, 0.280, 0.281, 0.282, 0.278$ at $R = 100, 362, 500, 1000, 2000$, the exponent between $R = 362$ and $2000$ being $1.326$; the exponent $1.2$ of the first version came from undersampled grids of $3000$–$8000$ points. Derived (h138, Section 2): the binding offset is the denominator of the best approximation of the local slope at the parabola's edge scale $(2\gamma)^{-1/3} = R^{2/3}/2$, with the Farey count $3Q^2/\pi^2$ at $Q = R^{2/3}$ giving the order $R^{4/3}$; the binding offset is concentrated (median $0.24R^{2/3}$, share above $0.7R^{2/3}$ at most $10^{-3}$). Proved modulo a recalled input, unrefereed (h139, Section 5(b)): $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3}) \asymp R^{4/3}\alpha(R)$ by Lemma D plus the Davenport–Schinzel bound $\lambda_3(n) = O(n\alpha(n))$.

### 7.4 The range, step by step

Parameters on a block: $N \asymp X = Y^{1/3 + \eta}$; $\gamma \asymp Y/X^3 = Y^{-3\eta}$; $R = 2/\sqrt\gamma \asymp Y^{3\eta/2}$; block mean $N\rho(\gamma) \asymp Y^{1/3 + \eta}\cdot Y^{-\eta} = Y^{1/3}$; $D_{\rm sub} \ll Y^{-\delta(\eta) + \varepsilon}m'^{2/7}$ with $\delta(\eta) = \tfrac1{21} + \tfrac{4\eta}7$ for the pair $(1/6, 2/3)$.

*Bound A, refereed inputs ($\mathrm{Var}(a) \le W \ll R$, $\lvert\Delta a\rvert \le W^2\Delta\gamma$).* With $m' = Y^{\eta + \varepsilon'}$ sub-blocks the error relative to the block mean is
$$Y^{\eta}\cdot Y^{3\eta/4}\cdot Y^{-\delta_{\rm sub}/2 + \varepsilon} + \frac{27\,Y^{\eta}}{m'},\qquad \delta_{\rm sub} = \delta(\eta) - \tfrac27(\eta + \varepsilon'),$$
(the first factor $Y^\eta$ is $N/(N\rho)$, the second is $\sqrt{\mathrm{Var}(a)}$, the last term is the $\gamma$-bracket). The second term is $Y^{-\varepsilon'}$; the first is $Y^{\eta + 3\eta/4 + \eta/7 - 1/42 - 2\eta/7 + \varepsilon''} = Y^{45\eta/28 - 1/42 + \varepsilon''}$, which is $o(1)$ with a power saving iff
$$\frac{45\eta}{28} < \frac1{42},\qquad\text{i.e.}\qquad \eta < \frac{28}{45\cdot42} = \frac2{135} = \frac1{67.5},$$
with the saving exponent $\delta' = \tfrac1{42} - \tfrac{45\eta}{28} - \varepsilon$. Optimising $m'$ instead of fixing it gives the same exponent. Bourgain's pair: $(1 - \lambda)/(1 + \kappa) = 29/97$, condition $\tfrac{7\eta}2 < 0.05499 + 0.268\eta$, $\eta < 0.01701 = 1/58.8$. Remark: with $\gamma$ frozen the same bound would give $\tfrac{7\eta}2 < \tfrac1{21} + \tfrac{4\eta}7$, i.e. $\eta < 14/861 = 1/61.5$, the range stated in the first version; the difference is the price of the $\gamma$-variation under the Lipschitz constant $W^2$.

*Bound A, extended inputs (Lemma D: $\mathrm{Var}(a) \le 1.1447\,\gamma^{-1/3} \asymp Y^{\eta}$, $\lvert\partial_\gamma a\rvert \le 1.31\,\gamma^{-2/3}$).* Now $m' = Y^{\varepsilon'}$ and the relative error is
$$Y^{\eta}\cdot Y^{\eta/2}\cdot Y^{-\delta/2 + \varepsilon} + \frac{5.7}{m'} = Y^{3\eta/2 - 1/42 - 2\eta/7 + \varepsilon} + Y^{-\varepsilon'} = Y^{17\eta/14 - 1/42 + \varepsilon} + Y^{-\varepsilon'},$$
which is $o(1)$ with a power saving iff $\tfrac{17\eta}{14} < \tfrac1{42}$, i.e. $\eta < \tfrac{14}{17\cdot42} = \tfrac7{357} = \tfrac1{51}$, with $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$. Bourgain: $3\eta < 0.0550 + 0.567\eta$, $\eta < 0.0226 = 1/44$. The exceptional set of Section 3 is $Y^{5\eta/2 - \delta + \varepsilon}$ relative, below $Y^{-\delta'}$ in both ranges.

*The bottom block, $\eta = 0$.* $R = 2$–$6$, $W \le 7$, $\gamma \in [1/8, 1]$, $\rho \asymp 1$, so $m' = Y^{\varepsilon}$ sub-blocks suffice already with the refereed Lipschitz bound ($W^2\Delta\gamma \le 49\cdot3/m'$ against $\rho \asymp 1$). Bound A with $\mathrm{Var}(a) \le W = O(1)$ gives the error $Y^{1/3 - 1/42 + \varepsilon}$; Bound B with $P \ll W^3 = O(1)$ pieces per sub-block gives $Y^{1/3 - 1/21 + \varepsilon}$. Both are refereed; $1/21$ is the Corollary. (Section 166 stated $Y^{1/3 - 1/21}$ through the invalid step; the exponent survives, by Bound B.)

*Bound B ranges.* The condition is $\log_YP + \eta < \delta(\eta)$ (h138, Section 4), i.e. with $P \ll R^{4/3 + o(1)} = Y^{2\eta + o(1)}$ (h139 via Davenport–Schinzel, unrefereed; h138 computed): $3\eta < \tfrac1{21} + \tfrac{4\eta}7$, the same $\eta < 1/51$ ($1/44$ Bourgain) as Bound A with Lemma D. With $P \ll R^2 = Y^{3\eta}$: $\eta < 1/72$. With the refereed $P \ll W^3 = Y^{9\eta/2}$: $\tfrac{11\eta}2 < \tfrac1{21} + \tfrac{4\eta}7$, $\eta < 14/1449 = 1/103.5$, weaker than Bound A.

*Ceiling.* Under the exponent-pair conjecture $(\varepsilon, \tfrac12 + \varepsilon)$, $s = \tfrac12(\tfrac13 + \eta) - \varepsilon$ and $\delta = \tfrac16 + \tfrac\eta2 - \varepsilon$. Bound A with $\mathrm{Var}(a) \asymp Y^\eta$: $3\eta < \tfrac16 + \tfrac\eta2$, $\eta < 1/15$, $X \le Y^{2/5}$; Bound B with $P \asymp Y^{2\eta}$: the same $\eta < 1/15$ (the first version's $0.406$ used the undersampled exponent $1.2$). So $X \le Y^{2/5}$: no exponent pair reaches past $X = Y^{2/5}$ by this route; the top third ($X > Y^{4/9}$) is out in any case.

*The two losses, in exponent.* (1) Resolution: the vertex event has probability $\rho(\gamma) \asymp Y^{-\eta}$, so the residues must equidistribute at that resolution with power to spare; the exponent pairs give $\delta(\eta) > \eta$ only for $\eta < 1/9$, the conjecture only for $\eta < 1/3$. (2) Boundary: Bound A pays $\sqrt{\mathrm{Var}(a)} \asymp R^{1/3}$ (Lemma D) or $R^{1/2}$ (refereed), Bound B pays $P \asymp R^{4/3}$; a cell decomposition in $\beta'$ fine enough to fix $a$ gives cells of $x$-length $\asymp Y^{2\eta}/2$, on which the second-derivative test saves only $Y^{-\eta/2}$, below the resolution needed: no gain.

### 7.5 Theorem K, assembled

For $0 \le \eta < 2/135$ (refereed) or $0 \le \eta < 1/51$ (with Lemma D): Lemma 1 writes $\sum_{X < x \le 2X}L_x(Y) = \sum_x\Phi(\alpha_x, \beta'_x; \gamma_x) + O(\lvert E_X(Y)\rvert)$; the block is cut into $m' = Y^{\eta + \varepsilon'}$ (refereed) or $Y^{\varepsilon'}$ (Lemma D) sub-blocks, so that the boundary function moves by $o(\rho)$ across each (Section 6, the $\gamma$-variation paragraph); on each sub-block the indicator at $\gamma_x$ is sandwiched between the indicators at the sub-block's extreme boundary functions $a_\pm$, both $W$-Lipschitz, and Bound A with Lemma C (or Lemma D) and the sub-block discrepancy bound of Section 6 gives $\sum\Phi = N_{\rm sub}\rho(\gamma)(1 + O(Y^{-\delta'}))$; Proposition M identifies $\rho$; summing the sub-blocks and adding the exceptional set gives the statement, with $\sum_x\rho(\gamma_x)$ in place of $N\rho$ since $\rho$ is continuous and $\gamma_x$ moves by $1 + O(1/m')$ across a sub-block. Every input is either proved here or one of the two named inputs: the exponent pair $(1/6, 2/3)$ and the vertex law in affine-invariant form; the extended range adds Lemma D (proved in Section 4.3, unrefereed). $\square$

## 8. Numerics (computed)

**Single-$Y$ block tables** (`h133/step4.py`; three blocks reproduced exactly by `h134/ref_blocks.py` and again by `h142/ref_blocks2.py`). $Y = 10^9 + 7$, $z = 1000$, law $c'Y^{1/3}\ln 2 = 480.0$ per block; $Y = 10^{10} + 19$, $z = 2154$, law $1034.2$. $D^{\ast}$ on a $50 \times 50$ grid; $D_\alpha$, $D_{\beta'}$ the one-dimensional discrepancies.

| block | $N$ | $V_{\rm block}$ | dev$/$law | $D^{\ast}$ | $D_\alpha$ | $D_{\beta'}$ |
|---|---|---|---|---|---|---|
| $10^9$: $[z, 2z)$ | 999 | 593 | $+0.235$ | 0.033 | 0.033 | 0.021 |
| $[2z, 4z)$ | 2000 | 480 | $0.000$ | 0.041 | 0.041 | 0.006 |
| $[4z, 8z)$ | 4000 | 471 | $-0.019$ | 0.016 | 0.016 | 0.007 |
| $[8z, 16z)$ | 8000 | 459 | $-0.044$ | 0.026 | 0.018 | 0.021 |
| $[16z, A]$ | 15623 | 460 | $-0.025$ | 0.110 | 0.006 | 0.110 |
| $10^{10}$: $[z, 2z)$ | 2153 | 1304 | $+0.261$ | 0.026 | 0.025 | 0.016 |
| $[2z, 4z)$ | 4308 | 1059 | $+0.024$ | 0.015 | 0.015 | 0.004 |
| $[4z, 8z)$ | 8616 | 1063 | $+0.028$ | 0.011 | 0.011 | 0.003 |
| $[8z, 16z)$ | 17232 | 1045 | $+0.010$ | 0.014 | 0.009 | 0.014 |
| $[16z, 32z)$ | 34464 | 1041 | $+0.007$ | 0.042 | 0.005 | 0.042 |
| $[32z, A]$ | 31073 | 561 | $+0.010$ | 0.156 | 0.003 | 0.156 |

Totals $V = 2463$, $\mu = 2391.9$ (ratio $1.030$) and $V = 6073$, $\mu = 5726.2$ ($1.061$). The bottom block carries the finite-size excess ($+24$–$26$ %, the deterministic value $\sum\rho$ of the Corollary); the middle blocks are within $\pm4.4$ % of the asymptotic law; $D_\alpha$ sits at the random level $\asymp N^{-1/2}$; $D_{\beta'}$ is far below random in the middle (a slow smooth sweep) and large in the top blocks ($Y/x^2$ sweeps $O(1)$ units there). The Koksma–Hlawka-type bound $N D^{\ast}$ exceeds the observed block deviations by a factor $5$–$20$ even without any variation factor: the bounds are far from sharp.

**The boundary function** (`h134/ref_interval.py`, `h135/lemmaI_var.py`, `pieces.py`, `h138/pieces.py`, `h139/kstar_scan.py`):

| $R$ | $W$ | $\mathrm{Var}(a)$ | $0.25R^{2/3}$ | $\max\lvert k^{\ast}\rvert$ | $\gamma^{-1/3} = (R/2)^{2/3}$ | $1.1447\,\gamma^{-1/3}$ | pieces $P$ |
|---|---|---|---|---|---|---|---|
| 5.7 | 11 | 1.09 | 0.80 | 2 | 2.0 | 2.3 | 5 |
| 10 | 18 | 1.293 | 1.16 | 3 | 2.92 | 3.3 | 13 |
| 30 | 48 | 2.516 | 2.41 | 6 | 6.08 | 7.0 | 43 |
| 45 | 70 | 3.29 | 3.16 | 8 | 7.9 | 9.0 | 50–81 |
| 100 | 153 | 5.537 | 5.39 | 14 | 13.57 | 15.5 | 132–235 |
| 128 | 195 | 6.26 | 6.35 | 16 | 16.0 | 18.3 | 275–293 |
| 300 | 453 | 11.19 | 11.21 | 30 | 28.23 | 32.3 | 1011 |
| 362 | 546 | 12.96 | 12.7 | 34 | 32.0 | 36.6 | 726 |
| 1000 | 1503 | 25.46 | 25.0 | 69 | 63.0 | 72.1 | 2820 |
| 2000 | 3003 | 38.7 | 39.7 | – | 100.0 | 114.5 | 7005 |

The $\max\lvert k^{\ast}\rvert$ column gives the exact scan of h139 where available ($30$ at $R = 300$, $69$ at $R = 1000$; the grid-slope readings of h135 were $29$ and the grid of h138 found rare excursions to $\asymp W$ on sets of measure $\le 10^{-3}$, which the exact formula excludes: those were grid artefacts at switches); the piece counts are h138's grid-converged values where two differ from the earlier undersampled ones (h134's $81, 293$ at $R = 45, 128$ against h138's $50, 275$). Exponent of $\mathrm{Var}(a)$ in $R$: $0.63$ (h135), $0.6$ (h134), $2/3$ over $R = 45$–$2000$ (h138, constant $0.256\,R^{2/3} = 0.41\,\gamma^{-1/3}$). $\mathrm{Var}(a) \approx 0.28/\rho(\gamma)$, i.e. $0.28$ times the mean edge length: the deciding offset is a hull neighbour of typical size $\gamma^{-1/3}$, not of the maximal size $R$; Lemma D makes this a theorem with the constant $1.1447$ for the maximum, while the mean sits at $0.41$ of it. The pieces grow like $0.28\,R^{4/3}$: about $\gamma^{-1/3}$ relevant offsets, each with $\asymp\gamma^{-1/3}$ teeth. Observation only: the deciding offsets are predominantly odd (all eight most frequent $\lvert k^{\ast}\rvert$ at $R = 300$; $81$ % at $R = 100$).

## 9. Prior art

Alcántara, Blanco, Criado and Santos (arXiv 2501.19193, 2025; read against the paper in section 150 of the log) prove that the convex hull of the lattice points of $\{xy \ge n\}$ has between $2n^{1/3} - 2$ and $Cn^{1/3}(\log_2n + 2)$ vertices, $C = 8.205$, and find the next vertex in $O(\log n)$ operations. Balog and Bárány (arXiv 2602.06897, 2026, *Acta Sci. Math.*) prove that the number of vertices is of order $N^{1/3}\log N$. Both are bounds with explicit constants in the bounds only; neither states an asymptotic constant, for almost every or for every $N$. A web search in the main session (26 Dec 2026, 00:15 UTC, section 170 of the log) found no exact asymptotic constant in print. The almost-every constant $c' = 0.692543094$ with $I = 2.712521697793$ is ours (`VERTEX_THEOREMS_25DEC.md`, Theorem 3.1 of the locator note), and Theorem K is, as far as that search reaches, the first every-$Y$ statement with the exact constant on any part of the band. The closed form $a = 1 - \min_k(k^2\gamma + \|k\beta'\|)$ and the integral for $c'$ (Sections 4.2, 5) have not been searched for in print; that search is open (main session, web).

## 10. Status table and open items

| statement | label |
|---|---|
| Lemma A (edge length $\le 2b^{3/2}/\sqrt Y$; vertex status local within $R(x)$) | proved; $0$ mismatches ($10^7$ all $x$; $10^8$, $2000$ $x$) |
| Lemma 1 (local heights $=$ affine $+ \lfloor\alpha - k\beta' + k^2\gamma\rfloor$; $L_x = \Phi(\alpha_x, \beta'_x; \gamma_x)$ off an exceptional set) | proved; exceptional set $\ll X^3/Y + WNY^{-\delta}$, relative $Y^{5\eta/2 - \delta}$, proved modulo the pair (h142 fixed the exponent); mismatch $\le 4\cdot10^{-3}$ per $x$ in exact arithmetic |
| $\Phi$ well defined on the torus | proved |
| Lemma I (vertex set in $\alpha$ is $[a(\beta'), 1)$) | proved (h134, h135 independently; corollary of Theorem 1); $1140$ sections, $0$ violations |
| Lemma C ($a$ continuous, piecewise linear, $a' = k^{\ast}$; $\mathrm{Var}(a) = \mathbb E\lvert k^{\ast}\rvert \le W$) | proved, refereed; $0$ jumps measured, integer slopes |
| $\gamma$-sensitivity: $\lvert\Delta a\rvert \le W^2\Delta\gamma$ | proved, refereed (h142); measured $\asymp\gamma^{-2/3}\Delta\gamma$, $50$–$100$ times smaller |
| Theorem 1: $a = 1 - \min_{k \le W}(k^2\gamma + \|k\beta'\|)$ | proved (h139), refereed [h147](../gap/h147/REPORT.md); exact to $10^{-14}$ on $32\,000$ sections |
| Corollary 2: $\lvert k^{\ast}\rvert = $ the minimiser; $\gamma k^{\ast 2} \le 1 - a$ | proved (h139), refereed h147; $0$ mismatches |
| Lemma D: $1 - a \le 1.3104\,\gamma^{1/3}$; $\lvert k^{\ast}\rvert \le 1.1447\,\gamma^{-1/3}$; $\lvert\partial_\gamma a\rvert \le 1.3104\,\gamma^{-2/3}$ | proved by Minkowski (h139), refereed h147 (constant $3/2$ confirmed); sharp constant $4/3$ computed |
| conjecture $\lvert k^{\ast}\rvert \le \gamma^{-1/3} + 1$ of the first version | refuted ($30 > 29.2$ at $R = 300$; $69 > 64$ at $R = 1000$) |
| Carry identity on a piece: $\Phi = \{Y/x\} + \{c_k\} - \{Y/x + c_k\}$ | proved (exact identity) |
| Proposition M ($\mathbb E\,\Phi_\gamma = \rho(\gamma) \to c'\gamma^{1/3}$) | proved modulo the vertex law in affine-invariant form (section 38); ratios $1.00$–$1.07$ measured |
| $\rho_W(\gamma) = \int_0^1 m_W\,d\beta$; $c' = \lim\gamma^{-1/3}\int\min_k(k^2\gamma + \|k\beta\|)\,d\beta$ | proved in the model (h139), refereed h147 ($0.6925437$ at $\gamma = 10^{-8}$ against $0.6925431$); identity with $2^{4/3}I/\pi^2$ proved ([h154](../gap/h154/PROOF.md), refereed [h156](../gap/h156/REPORT.md)) modulo the routine assembly of the vertex manuscript restricted to one arc and the recalled horocycle equidistribution; five decimals numerically |
| Discrepancy $D_N \ll Y^{-\delta(\eta) + \varepsilon}$, $\delta = \tfrac1{21} + \tfrac{4\eta}7$; sub-block loss $m'^{2/7}$ | proved modulo the exponent pair $(1/6, 2/3)$ (recalled; arithmetic rechecked by h142); Bourgain's pair gives $0.0550 + 0.567\eta$ |
| Koksma–Hlawka step of the first draft | invalid (infinite Hardy–Krause variation of a tilted indicator); withdrawn with its ranges $1/72$, $1/40$, $1/30$ |
| "$\gamma$ absorbed in the $\varepsilon$" of the first version | invalid (h142); repaired by $m' = Y^{\eta + \varepsilon'}$ sub-blocks (refereed) or $Y^{\varepsilon'}$ with Lemma D |
| Bound A (strips, extreme discrepancy, constant $2$), Bound B (pieces) | proved, refereed (B modulo the shifted-frequency bound, same $\delta$) |
| **Theorem K**, every $Y$, $0 \le \eta < 2/135 = 1/67.5$, $\delta' = \tfrac1{42} - \tfrac{45\eta}{28} - \varepsilon$ | proved modulo the pair $(1/6, 2/3)$ and the vertex law; every input refereed (h134, h142); $8.9$ % of $\mu$ in log measure |
| **Theorem K**, every $Y$, $0 \le \eta < 1/51$ ($1/44$ Bourgain), $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$ | proved modulo the same two inputs plus Lemma D (refereed h147, section 181); $11.8$ % of $\mu$ |
| Corollary, bottom block, error $Y^{1/3 - 1/21 + \varepsilon}$ (Bound B, $P = O(1)$) or $Y^{1/3 - 1/42 + \varepsilon}$ (Bound A) | proved modulo the pair, refereed; corrects section 165 |
| Piece count $P$: $\ll W^3$ | proved, refereed |
| Piece count $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3}) \asymp R^{4/3}\alpha$; $P = 0.28\,R^{4/3}$ | proved modulo Davenport–Schinzel (h139), unrefereed; computed to $R = 2000$ (h138), $1$–$2$ % |
| Theorem K for $\eta < 1/51$ by Bound B | proved modulo the pair, the vertex law, Lemma D and Davenport–Schinzel; same range as Bound A |
| Ceiling $X \le Y^{2/5}$ under the exponent-pair conjecture | derived; the top third of the band is out of reach of this route |
| $\mathrm{Var}(a) = 0.41\,\gamma^{-1/3}$, $\max\lvert k^{\ast}\rvert^3\gamma \to 4/3$ | computed |
| Prior art: order $N^{1/3}\log N$ only in print | checked (web, section 170); the closed form for $a$ and the $c'$ integral not yet searched |

**Open items.**
1. *Referee Lemma D, Theorem 1 and Corollary 2* (h139): done, h147 (section 181), all hold with constant $3/2$. The extended range $1/51$ is the refereed range; the two-range statement stands only as a record.
2. *The piece count* $P \ll R^{4/3 + \varepsilon}$: proved modulo the recalled Davenport–Schinzel bound (h139), unrefereed; the measured constant $0.28$ and the Farey mechanism (h138) suggest $P \sim (3/\pi^2)\,c\,R^{4/3}$ with an explicit $c$, not pursued.
3. *The ceiling.* Both bounds pay a power of $R$ against a discrepancy saving that itself fails above $\eta = 1/9$. A route that uses the exact formula without paying for the boundary (a direct exponential-sum treatment of $\mathbf 1[\{Y/x\} \ge 1 - \min_k(k^2\gamma_x + \|k\beta'_x\|)]$ in which the deciding offset is summed over as a variable, i.e. a sum over $(x, k)$ of a carry indicator with the smooth phase $Y/x - kY/x^2 + k^2Y/x^3$) is the natural next attempt; Theorem 1 makes the integrand explicit for the first time; it is open.
4. *The top of the band and the depth channel.* Above $X = Y^{2/5}$ the residue route cannot work even conjecturally. There the single-$Y$ fluctuation is carried by the depth phases $2\sqrt{nY}$ of the edge directions, in quadrature (the response law $r_v = f_v - \kappa_vm_v$, sections 168–169 of the log, refereed), and Theorem H (sections 159, 162) bounds the smooth part of that channel by $Y^{\theta + \varepsilon}$ at every $Y$ modulo the divisor-problem exponent and one exponent pair; the unproved step there is the replacement of each edge term by its average over the shift. The exact edge identity $V - \mu = \sum_e(1 - \kappa_eK_e) + 1 - c' + O(Y^{-1/6}\ln Y)$ ([h137](../gap/h137/NOTE.md), section 172) is the common frame: Theorem K controls the edges of the bottom blocks through their residues, the depth channel controls the top through the directions, and the band between $Y^{2/5}$ and $Y^{4/9}$ is covered by neither route at present. See the single-$Y$ paragraph of `LOCATOR_THEOREMS_25DEC.md`, Section 9.
5. *Independence of the pair.* Both ranges depend on the exponent pair; a range bounded below independently of any pair would need the discrepancy of $(\{Y/x\}, \{Y/x^2\})$ at the bottom of the band from a different source. No such source is known to us.
6. *The $\gamma$-variation.* With refereed inputs the Lipschitz constant $W^2$ of $a$ in $\gamma$ costs the range $1/61.5 \to 1/67.5$; Lemma D gives the constant $1.31\,\gamma^{-2/3}$ (measured within a factor $1.5$) and restores $1/61.5$ and, with the same lemma in $\beta'$, $1/51$. Closed with item 1 (h147).
7. *The constant $c'$ as an elementary integral.* Whether $\lim\gamma^{-1/3}\int_0^1\min_k(k^2\gamma + \|k\beta\|)\,d\beta$ equals $2^{4/3}I/\pi^2$ exactly, by lattice equidistribution of the Farey structure, was derived by [h145](../gap/h145/PROOF.md) (refereed [h149](../gap/h149/REPORT.md): every step holds, the final identification of phases is within the local model, so 'derived', not 'proved'): the minimiser is a convergent denominator (Lemma CF, checked on $20\,000$ sections), $\gamma^{-1/3}m(\beta) = F(L_\beta)$ with $F$ continuous and bounded on the modular surface, equidistribution of expanding closed horocycles (Sarnak, Zagier; recalled) gives $C = \int F\,d\mu$, and the right-edge decomposition of $\rho$ gives the same limit as $2^{4/3}I/\pi^2$; numerics agree to five decimals ($0.6925481$ by inclusion–exclusion quadrature, $0.69244 \pm 0.00022$ Haar Monte Carlo). Open: a referee, and a closed form of the $[1, T]$ integral.

*Addendum (03:36 UTC).* Section 177's results (Theorem 1, Corollary 2, Lemma D with constant $3/2$, convexity in $\gamma$, the $\rho$ integral) were refereed by [h147](../gap/h147/REPORT.md) with independent code and hold without fixes; the extended range $\eta < 1/51$ therefore rests on refereed inputs only (h134, h142, h147), modulo the exponent pair $(1/6, 2/3)$ and the vertex law in affine-invariant form. Remaining 'unrefereed' labels in this file refer to h129, h135 and h138 steps that h142 or h147 did not cover.
