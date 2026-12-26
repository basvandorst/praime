# The pointwise constant as an edge-length statement (gapH137, loops 891–896, hand-off)

Band: locator band $z = \mathrm{round}(Y^{1/3}) < x \le A = \lfloor\sqrt Y\rfloor$ (Task B uses the h131 band $z = Y^{0.41}$ for comparability with the model code). Hull: lower convex hull of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$. For an edge $e$ between consecutive vertices: primitive direction $(q_e, -p'_e)$, **steps** $K_e = \gcd(\Delta x, \Delta y)$ (the edge carries $K_e + 1$ lattice points; h131's "$k$" is $K + 1$), $x$-length $\ell_e = q_eK_e$, midpoint $x_e$, $n_e = q_ep'_e$, $\lambda_e = 2n_e^{3/2}/\sqrt{Y + 1}$, $\kappa_e = c'Y^{1/3}q_e/x_e$, weight $w_e = 1 - \kappa_eK_e$. $c' = 0.692543094$. Files: `edges.py` (+ `edges.log`, `edges.json`), `curv.py` (+ `curv.log`), `modelcheck.py` (+ `modelcheck.log`), `h131/common.py` (copy).

## 1. Theorem (the edge-length identity; proved)

For every integer $Y$,
$$\sum_e\frac{\ell_e}{x_e} = \ln\frac{A}{z + 1} - \delta(Y),\qquad 0 \le \delta(Y) \le \sum_e\frac{\ell_e^3}{12\,x_e^3}\Bigl(1 + O\bigl(\tfrac{\ell_e}{x_e}\bigr)\Bigr) \le \frac{\max_e\ell_e/x_e}{12}\cdot\sum_e\frac{\ell_e}{x_e}\cdot\max_e\frac{\ell_e}{x_e}.$$
*Proof.* The edges tile $[z + 1, A]$ (the chain runs from $b^+(z + 1)$ to $b^+(A)$ without gaps), so $\sum_e\ell_e/x_e$ is the midpoint rule for $\int_{z+1}^A dx/x = \ln(A/(z + 1))$ with the edges as cells. For $f(x) = 1/x$, $f'' = 2/x^3 > 0$, the midpoint rule on a cell of length $\ell$ at centre $x$ underestimates the integral by $f''(\xi)\ell^3/24 = \ell^3/(12\xi^3)$, $\xi$ in the cell; summing gives $\delta \ge 0$ and the bound. By Lemma A of section 165, $\ell_e \le 2x_e^{3/2}/\sqrt Y$, so $\ell_e/x_e \le 2\sqrt{x_e/Y} \le 2Y^{-1/4}$ and $\delta \le \tfrac{4}{12}Y^{-1/2}\ln(A/z)$. $\square$

Multiplying by $c'Y^{1/3}$: with $\mu'(Y) := c'Y^{1/3}\ln(A/(z + 1)) = \mu(Y) - c' + O(Y^{-1/3})$,
$$C(Y) := \sum_e\frac{\ell_e}{\langle\ell\rangle_{\rm law}(x_e)} = c'Y^{1/3}\sum_e\frac{\ell_e}{x_e} = \mu'(Y) - c'Y^{1/3}\delta(Y),\qquad 0 \le c'Y^{1/3}\delta \le \tfrac{c'}{3}Y^{-1/6}\ln(A/z).$$
Measured (`curv.py`): $\sum_e\ell_e/x_e - \ln(A/(z + 1)) = -5.50\cdot10^{-6}, -1.30\cdot10^{-6}, -2.90\cdot10^{-7}$ at $10^8 + 7$, $10^9 + 7$, $10^{10} + 19$, equal to the midpoint-rule sum $\sum\ell^3/(12x^3)$ to four digits; times $c'Y^{1/3}$: $-0.0018, -0.0009, -0.0004$. So $C(Y) = \mu(Y) - c' + O(Y^{-1/6}\ln Y)$: the "$O(1)$" of h136 item 6 is the end term $-c'$ exactly (measured $C - \mu = -0.694, -0.693, -0.693$ with sd $0.000$ over 20 $Y$ at $10^8$ and 3 at $10^{10}$ at a fixed band; h136's sd $0.18$ came from its band $z = Y^{0.41}$ moving with $Y$, i.e. from the end term, not from the curvature).

**Corollary (exact reformulation).** Since $\sum_e1 = V - 1$,
$$V(Y) - \mu(Y) = \sum_ew_e + 1 - c' + c'Y^{1/3}\delta(Y) = \sum_e\bigl(1 - \kappa_eK_e\bigr) + 0.307 + O(Y^{-1/6}\ln Y).$$
Checked: $\sum_ew_e = 12.70$, $V - \mu = 13.00$ at $10^8 + 7$; $70.75$ and $71.06$ at $10^9 + 7$ (difference $0.307 - 0.002$ both times).

**$\kappa$ in terms of $\lambda$ (derived, checked).** The direction $(q, -p')$ is tangent to $xy = Y$ at $x_v = \sqrt{Yq/p'}$, so $c'Y^{1/3}q/x_v = c'Y^{1/3}\sqrt{qp'/Y} = c'\,n^{1/2}Y^{-1/6} = c'\,(n^{3/2}/\sqrt Y)^{1/3} = c'(\lambda_v/2)^{1/3}$ with $\lambda_v = 2n^{3/2}/\sqrt Y$ (the depth parameter of the vertex manuscript, Section 4, specialised to the hyperbola as in h131). With $x_e$ the edge midpoint instead of the tangent point the two agree to $O(\ell_e/x_e)$ (h136: $2\cdot10^{-9}$ in the mean).

## 2. The pointwise statement in this language

$V(Y) = \mu(Y)(1 + o(1))$ at a single $Y$ is equivalent to
$$\sum_e\bigl(1 - \kappa_eK_e\bigr) = o(\mu):\quad\text{the edge $x$-lengths of one hull, in units of the local law length } \langle\ell\rangle_{\rm law}(x) = x/(c'Y^{1/3}), \text{ average to } 1.$$
Each term is $1 - c'(\lambda_e/2)^{1/3}K_e$ with $K_e \ge 1$.

**Lemma K (the lattice length of an edge; proved).** An edge in direction $v$ with depth parameter $\lambda$ has
$$K \le \Bigl\lfloor\sqrt{\tfrac{8d_1}{\lambda} + \bigl(\tfrac{d_1}{n}\bigr)^2}\Bigr\rfloor,\qquad d_1 = \tfrac{\lambda}{8} + 1,\qquad\text{so } K \le \lfloor\sqrt{1 + 8/\lambda}\rfloor \text{ up to the } (d_1/n)^2 \text{ term}.$$
*Proof.* In the comb model of the vertex manuscript (exact for the hyperbola, h120 "exact edge test", h131 `vertex_check`), the lattice line of direction $v$ at depth $d = j + \varphi$ ($j = 0, 1, \dots$ counted from the support line) meets the region in a chord of lattice width $W(d) = \sqrt{8d/\lambda + (d/n)^2}$, increasing in $d$. A line with $W \ge 1$ contains a lattice point. The edge in direction $v$, if any, lies on the first non-empty line $j^\ast$; since every line with $W \ge 1$ is non-empty, $j^\ast + \varphi \le d^\ast + 1$ where $W(d^\ast) = 1$, and $d^\ast \le \lambda/8$ (drop the $(d/n)^2$ term, which only lowers $d^\ast$). The edge's lattice points lie on that chord, so $K \le \lfloor W(j^\ast + \varphi)\rfloor \le \lfloor W(\lambda/8 + 1)\rfloor$. $\square$
Consequences: $K = 1$ whenever $\lambda > 8/3$ ($\sqrt{1 + 8/\lambda} < 2$); $K \le 2$ for $\lambda > 1$; $K \le 3$ for $\lambda > 8/15$; and in general $K \le \sqrt{8/\lambda}(1 + \lambda/8)^{1/2}$. (h131's "for $\lambda \ge 2$ the chord has $k \le 2$ points" is the case $K = 1$, true for $\lambda > 8/3$; for $2 \le \lambda \le 8/3$ a two-step edge is allowed by the bound.) Checked on all edges at $10^8 + 7$ and $10^9 + 7$: $0$ violations, and the bound is sharp: $\max_e K_e/\sqrt{1 + 8/\lambda_e} = 0.990, 0.996$.

Hence the weight range: $w_e \in [1 - c'(\lambda/2)^{1/3}\sqrt{1 + 8/\lambda},\ 1 - c'(\lambda/2)^{1/3}]$; for $\lambda > 8/3$ the weight is $1 - c'(\lambda/2)^{1/3}$ exactly (one value per direction, positive for $\lambda < 2/c'^3 = 6.02$, negative above); for $\lambda \to 0$, $|w_e| \le 1 + c'2^{7/6}\lambda^{-1/6} \le 1.4\,Y^{1/12}$ (using $\lambda \ge 2/\sqrt Y$).

## 3. What is deterministic, and why it does not bound the sum

(a) **Tiling.** $\sum_e\kappa_eK_e = \mu' - c'Y^{1/3}\delta$ for every $Y$ (the theorem): the long edges cannot carry more than $\mu$ in total; this is the identity itself, not a bound on $\sum w_e$.

(b) **Small-norm directions** (section 154: edges with $q^2 + p'^2 \le n_0$ number at most $\tfrac{3}{2\pi}n_0$). Checked: $43, 84, 160$ edges with $q^2 + p'^2 \le n_0 = Y^{1/3 - 0.05}$ against the bounds $88, 169, 325$ at $10^8, 10^9, 10^{10}$. But their **weights** are not $O(1)$: these are the long edges ($K$ up to $100$–$117$, $\lambda$ down to $10^{-3}$), and their $w$-sum is $-52.7, -110.7, -195.9$, i.e. $-5.3$ %, $-4.6$ %, $-3.4$ % of $\mu$. The deterministic bound $\tfrac{3}{2\pi}n_0 \cdot 1.4\,Y^{1/12}$ exceeds $\mu$ for $n_0 \ge Y^{1/4}$: the $n$-split controls counts, not lengths.

(c) **Per-$\lambda$ class the mean weight is far from zero** (exact hulls, deciles of $\lambda$ over the edges, `edges.log`): at $10^8 + 7$ the decile sums of $w$ are $-98, -30, -8, +12, +23, +26, +28, +30, +26, +4$ (mean $w$ from $-0.98$ at $\lambda < 0.1$ to $+0.30$ at $\lambda \approx 1.7$, back to $+0.04$ above $3.3$); at $10^9 + 7$: $-228, -46, -1, +44, +48, +60, +70, +72, +56, -5$. So $\sum_ew_e = o(\mu)$ is a cancellation between the long edges of the small-$\lambda$ directions ($\approx -13$ % of $\mu$) and the one-step edges of $\lambda \in [0.4, 3]$ ($\approx +15$ % of $\mu$). The comb model reproduces this transfer in integrated form (`modelcheck.py`, h131 band at $10^8$): $\sum_v\mathbb E_\varphi f_v = 532.77$, $\sum_v\kappa_v\mathbb E_\varphi m_v = 532.79$ against $\mu = 532.92$ and the exact $\sum_e\kappa_eK_e = 532.83$ at $Y_0$; so $\sum_v\mathbb E_\varphi r_v = -0.02$ (the model satisfies the identity to $0.02$), while by $\lambda$-band the model's $\sum\mathbb E\,r_v$ is $-69.3$ ($\lambda < 0.25$), $+3.1, +18.3, +32.6, +19.8, +1.6, -3.2, -2.9$ (bands $[0.25, 0.5), [0.5, 1), [1, 2), [2, 4), [4, 8), [8, 16), [16, 40)$). A pointwise proof therefore cannot proceed class by class with absolute values; it must use the identity to subtract the class means, i.e. bound $\sum_v[E_v(1 - \kappa_vK_v) - \mathbb E_\varphi r_v]$, exactly the unproved step of h136 item 6.

(d) **Edge directions and the local slope (proved inequality, not a convergent property).** For an edge $e$ with endpoints $x_1 < x_2$, convexity places its slope between the curve's tangent slopes at the endpoints: $Y/x_2^2 \le p'_e/q_e \le Y/x_1^2$ (the heights $\lfloor Y/x\rfloor + 1$ differ from $Y/x$ by less than $1$, and the supporting-line argument of h131 `vertex_check` makes it exact for interior vertices). Hence $|p'_e/q_e - Y/x_e^2| \le 2Y\ell_e/x_e^3 \le 4\sqrt Y/x_e^{3/2}$, and with $q_e \le \ell_e$ also $\le 2Y\ell_e/x_e^3$ with $\ell_e = q_eK_e$, which is weaker than the convergent property $|p'/q - \alpha| < 1/q^2$ by the factor $2Yq_e^3K_e/x_e^3 \asymp \lambda_eK_e$: the edge directions are convergent-like only for $\lambda_eK_e \lesssim 1$. The exact characterisation stays the one of h131: the right edge at a vertex $P_i$ has direction $\arg\max p'/q$ over $p' \le y_i - (Y + 1)/(x_i + q)$.

## 4. Numerics (exact hulls, locator band; `edges.log`, `edges.json`)

| | $10^8 + 7$ | $10^9 + 7$ |
|---|---|---|
| $z, A, V, \mu$ | $464, 10000, 1000, 987.00$ | $1000, 31622, 2463, 2391.94$ |
| $V - \mu$ / $\sum_ew_e$ / $C - \mu$ | $13.00$ / $12.70$ / $-0.694$ | $71.06$ / $70.75$ / $-0.693$ |
| shares $K = 1, 2, 3, \ge 4$ | $0.547, 0.167, 0.092, 0.194$ | $0.561, 0.181, 0.076, 0.182$ |
| $K_{\max}$; Lemma K violations; $\max K/\sqrt{1 + 8/\lambda}$ | $100$; $0$; $0.990$ | $117$; $0$; $0.996$ |
| $\sum w$ over $\lambda \le 8$ / $\lambda > 8$ (share of edges $\lambda \le 8$) | $+15.9$ / $-3.2$ ($0.988$) | $+88.2$ / $-17.5$ ($0.978$) |

Running sum of $w$ along the band (10 bins equal in $\ln x$, law count per bin $98.7$ resp. $239.2$): at $10^8 + 7$ the bins hold $142, 111, 96, 90, 92, 95, 92, 96, 94, 91$ edges and $\sum w = +43.9, +13.0, -3.1, -9.4, -6.1, -3.1, -7.4, -2.5, -5.2, -7.5$; at $10^9 + 7$: $324, 267, 245, 234, 239, 231, 231, 225, 234, 232$ edges and $+85.8, +28.0, +5.0, -4.1, -0.5, -9.1, -8.1, -14.7, -5.2, -6.3$. The positive total is the bottom-of-band finite-size excess (section 166: $+24$–$26$ % in $[z, 2z]$; here $+44$ and $+86$ in the lowest $1.36$ octave), the other nine bins are each slightly negative ($-3$ to $-15$). No bursts: over 50 bins in $\ln x$ the sd of the bin sums divided by $\sqrt{\text{mean count}}$ is $0.75$ and $0.89$, the scale of independent edges with per-edge sd $\approx 0.8$.

Identity test at a fixed band: $C - \mu = -0.693 \pm 0.000$ over 20 $Y$ at $10^8$ and 3 at $10^{10}$ (sd of $V - \mu$ there: $19.3$, $52.8$).

## 5. Labels and the obstruction

- Theorem (identity with the explicit end term $-c'$ and the curvature term $\le \tfrac{c'}{3}Y^{-1/6}\ln(A/z)$): **proved**, checked to $4$ digits.
- Corollary $V - \mu = \sum_e(1 - \kappa_eK_e) + 1 - c' + O(Y^{-1/6}\ln Y)$: **proved**, checked ($0.307$ both $Y$).
- $\kappa_e = c'(\lambda_e/2)^{1/3}$: **derived**, checked (h136).
- Lemma K, $K \le \lfloor W(\lambda/8 + 1)\rfloor$, sharp: **proved** (within the comb model, which is exact for the hyperbola per h120/h131), checked $0$ violations.
- The per-class transfer (small-$\lambda$ long edges $\approx -13$ % of $\mu$, mid-$\lambda$ one-step edges $\approx +15$ %) and the model's integrated consistency ($\sum_v\mathbb E\,r_v = -0.02$): **computed**.
- The $n$-split bound and the convergent-like inequality: **proved**, and shown not to bound $\sum_ew_e$.

**Obstruction (one sentence).** The pointwise constant at a single $Y$ is the statement that the joint distribution of $(\lambda_e, K_e)$ over the edges of that one hull matches the comb model's $\varphi$-average class by class up to a total of $o(\mu)$, where the class means themselves are $\pm13$ % of $\mu$ and cancel only through the tiling identity; every deterministic input available (tiling, Lemma K, the $n$-split, the slope inequality) bounds counts or totals but not this distribution, so the remaining step is the shift-coupled part of $\sum_v[E_v(1 - \kappa_vK_v) - r_v(\varphi_v)]$ (h136 item 6), with the weight $1 - \kappa(K)$ making typical edges invisible and leaving the atypically long and short ones.
