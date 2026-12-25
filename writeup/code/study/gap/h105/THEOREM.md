# gapH105: a lower bound of order $Y^{1/3}$ for every piecewise-linear exact count of the lattice points under the hyperbola, for every $Y$

Files: `THEOREM.md` (this), `lemma_check.py` (support lemma, random lines), `hull_vs_bound.py` (hull edges against the bound, exactness of the hull representation). Loops 715–720. Written 19:31–19:40 UTC, 25 Dec 2026.

Notation. $Y \ge 1$, $A = \lfloor\sqrt Y\rfloor$, a band $(z, A]$ with $0 \le z < A$. $R_Y = \{(x, y) \in \mathbb Z^2 : z < x \le A,\ 1 \le y \le Y/x\}$, $F(x) = \lfloor Y/x\rfloor$, $b(x) = (x, F(x)) \in R_Y$, $b^+(x) = (x, F(x) + 1) \notin R_Y$. The locator's object is $\#R_Y = D_{\rm half}$ over the band (window parity law, section 1 of the log), and the hull method computes it with $V \sim c'Y^{1/3}\ln(A/z)$ pieces (vertex law).

## 1. The model

**Definition (linear-piece representation).** A finite family $(Q_i, \varepsilon_i)_{i \le m}$ where each $Q_i \subset \mathbb R^2$ is a bounded set whose topological boundary $\partial Q_i$ is contained in a finite union of $k_i \ge 1$ line segments (a polygon, convex or not, simple or not, with or without holes; a segment or a point counts as $k_i = 1$; which boundary points belong to $Q_i$ is arbitrary), $\varepsilon_i \in \mathbb Z \setminus \{0\}$, $P_i = Q_i \cap \mathbb Z^2$. Its **cost** is the edge count $E = \sum_i k_i$. It **represents** $R_Y$ if
$$\sum_i \varepsilon_i\,\mathbf 1_{P_i}(v) = \mathbf 1_{R_Y}(v) \quad \text{for every } v \in \mathbb Z^2,$$
and represents it **mod 2** if the identity holds modulo $2$. Every $\#P_i$ is a sum of at most $k_i$ floor sums $\sum_x\lfloor\alpha x + \beta\rfloor$, each computable in $O(\log Y)$ arithmetic operations by the Euclidean recursion, so an algorithm in the model costs $O(E\log Y)$ operations.

The model contains every known exact method for $D(Y)$, $D_{\rm half}(Y)$ and the window parity: the hull method (trapezoids under the hull edges, one per edge), the Euclid/Sierpiński-type floor-sum algorithms (each floor sum over a range is one trapezoid), the Tao–Croot–Helfgott $Y^{1/3}$ algorithm (hull), and the locator's rows (each row is $R_{Y/s^2}$ in the same model). Unimodular changes of coordinates map polygons to polygons, so they add nothing.

**Hull upper bound (checked).** In these coordinates the relevant hull is the lower convex hull of the points $b^+(x)$ (the lattice points just above the convex curve $y = Y/x$): a chord of two points above a convex curve lies above the curve, and no lattice point lies between the curve and a hull edge, so the lattice points strictly below the edge over its columns are exactly the points of $R_Y$ there. Hence $E \le V^+$, the number of edges of that hull. `hull_vs_bound.py` verifies the exactness of this representation (band count reproduced to the unit) at $Y = 10^6, 10^8$, and $V^+ = 165, 998, 6068, 33013$ at $Y = 10^6, 10^8, 10^{10}, 10^{12}$ with $z = Y^{1/3}$, within $1$–$6$ % of $c'Y^{1/3}\ln(A/z)$.

## 2. Two lemmas

**Lemma 1 (one piece must cut every column).** If $(Q_i, \varepsilon_i)$ represents $R_Y$, exactly or mod 2, then for every integer $x \in (z, A]$ there is an $i$ with $\mathbf 1_{P_i}(b(x)) \ne \mathbf 1_{P_i}(b^+(x))$, and for that $i$ some edge $e$ of $Q_i$ meets the closed vertical unit segment $[b(x), b^+(x)]$.

*Proof.* $g_i(x) := \mathbf 1_{P_i}(b(x)) - \mathbf 1_{P_i}(b^+(x)) \in \{-1, 0, 1\}$ and $\sum_i\varepsilon_ig_i(x) = \mathbf 1_{R_Y}(b(x)) - \mathbf 1_{R_Y}(b^+(x)) = 1$ (exactly, or $\equiv 1 \bmod 2$). Either way some $g_i(x) \ne 0$. Then one endpoint of the segment lies in $Q_i$ and the other in its complement; the segment is connected, so it meets $\partial Q_i$, which lies in the union of the edges. $\square$

The edge $e$ in Lemma 1 is either vertical, at abscissa $x$, or lies on a line $\ell(t) = \alpha t + \beta$ with $\ell(x) \in [F(x), F(x) + 1]$, hence $|\ell(x) - Y/x| \le 1$ because $F(x) \le Y/x < F(x) + 1$.

**Lemma 2 (a line stays within one of the hyperbola only briefly).** Let $Y > 4096$, $\ell$ affine, $\varphi(t) = Y/t - \ell(t)$. The set $S = \{t \in (z, A] : |\varphi(t)| \le 1\}$ is contained in at most two intervals $I = [a, b]$, and each satisfies
$$b - a \le \frac{8\,a^{3/2}}{\sqrt Y}.$$

*Proof.* $\varphi$ is convex on $t > 0$ with $\varphi'' = 2Y/t^3$. $\{\varphi \le 1\}$ is an interval and $\{\varphi < -1\}$ an open sub-interval of it, so $\{|\varphi| \le 1\} = \{\varphi \le 1\} \setminus \{\varphi < -1\}$ is at most two intervals, on each of which $\varphi \ge -1$ throughout. Let $I = [a, b] \subset (z, A]$ be one of them (intersected with the band), $m$ its midpoint. Taylor's formula with $\varphi'' \ge c$ on $I$ gives $\varphi(a) + \varphi(b) \ge 2\varphi(m) + c(b - a)^2/4$, and $\varphi(a), \varphi(b) \le 1$, $\varphi(m) \ge -1$, so $(b - a)^2 \le 16/c$. If $b \le 2a$ then $c = 2Y/b^3 \ge Y/(4a^3)$ and $b - a \le 8a^{3/2}/\sqrt Y$. If $b > 2a$, apply the same to $[a, 2a] \subset I$: $a \le 8a^{3/2}/\sqrt Y$, i.e. $a \ge Y/64$, impossible for $a \le A = \sqrt Y$ when $Y > 4096$. $\square$

Numerically (`lemma_check.py`, $Y = 10^8$ and $10^{10}$, $1000$ and $300$ random lines per scale, tangent at a random $x_0 \sim X$ with intercept shift in $[-1, 1]$ and slope perturbed by up to $2\sqrt{x_0/Y}$): at most two intervals in every case, and the longest interval reaches $0.36$ of the bound $8a^{3/2}/\sqrt Y$ (the sharp length at exact tangency is $2\sqrt2\,a^{3/2}/\sqrt Y$). The floors $\lfloor\ell(x)\rfloor$ and $\lfloor Y/x\rfloor$ agree at only $49$–$51$ % of the integers of $S$, as the drift argument predicts (fraction $1 - |\varphi|$ at each $x$).

## 3. The theorem

Let $w(x) = \min(1, \sqrt Y\,x^{-3/2})$, decreasing in $x$.

**Theorem (proved; every $Y > 4096$, every band).** Every linear-piece representation of $R_Y$, exact or mod 2, has edge count
$$E \;\ge\; \frac1{18}\sum_{z < x \le A}\min\Bigl(1, \frac{\sqrt Y}{x^{3/2}}\Bigr).$$
In particular, for $Y^{1/3} \le z \le A/4$,
$$E \;\ge\; \frac19\Bigl(\sqrt{\tfrac{Y}{z + 1}} - Y^{1/4}\Bigr), \qquad\text{so } E \ge (1 + o(1))\,\tfrac19\,Y^{1/3} \text{ for } z = Y^{1/3},$$
and for the full range $z = 0$, $E \ge (1/6 + o(1))\,Y^{1/3}$. The bound holds for every $Y$ with no exceptional set, and only the identity at the $2(A - z)$ points $b(x), b^+(x)$ is used.

*Proof.* By Lemma 1, every integer $x \in (z, A]$ lies in the **support** of some edge: for a vertical edge the single abscissa; for a non-vertical edge on the line $\ell$ the set $S(\ell) \cap \mathbb Z$ of Lemma 2. Hence $\sum_{z < x \le A}w(x) \le \sum_{\text{edges } e}\sum_{x \in \mathrm{supp}(e)}w(x)$. For a vertical edge the inner sum is $w(x) \le 1$. For a non-vertical edge, $\mathrm{supp}(e)$ lies in at most two intervals $I = [a, b]$ with $b - a \le 8a^{3/2}/\sqrt Y$, each containing at most $8a^{3/2}/\sqrt Y + 1$ integers, all with weight $\le w(a)$. If $a \ge Y^{1/3}$: $\sum_{x \in I}w(x) \le (8a^{3/2}/\sqrt Y + 1)\sqrt Y/a^{3/2} = 8 + \sqrt Y/a^{3/2} \le 9$. If $a < Y^{1/3}$: $w \le 1$ and the interval has fewer than $9$ integers. So each edge contributes at most $18$, and $E \ge \frac1{18}\sum_xw(x)$. For $z \ge Y^{1/3}$ the weights are $\sqrt Y x^{-3/2}$ and $\sum_{z < x \le A}x^{-3/2} \ge \int_{z + 1}^At^{-3/2}dt = 2(z + 1)^{-1/2} - 2A^{-1/2}$. $\square$

**Remarks.**
1. *Exponent sharp, constant and logarithm open.* The hull gives $E \le V^+ = (1 + o(1))c'Y^{1/3}\ln(A/z)$; the bound is $Y^{1/3}/9$ without the logarithm. Measured ratios $V^+/\text{bound} = 21.8, 24.7, 29.7, 33.0$ at $Y = 10^6$–$10^{12}$ ($z = Y^{1/3}$), growing like $\ln(A/z)$. Two sources of slack: the proved per-edge weight $18$ against the measured maximum $3.4$ (sharp tangency gives $2\sqrt2 + 1$ per interval), and the logarithm: at scale $X$ the hull spends $Y^{1/3}$ edges per dyadic range while Lemma 2 forbids only fewer than $\sqrt{Y/X}$. Whether a representation with $o(Y^{1/3}\ln Y)$ edges exists (a line tangent at scale $X$ serves $X^{3/2}/\sqrt Y$ columns but matches the floor at only half of them, and the mismatches are the lattice points of a sliver of width $1$ between the line and the curve, which would need a second-level hull) is open in the model. The exponent $1/3$ is the content.
2. *No vertex law needed.* The hull's $Y^{1/3}$ is proved on average and at almost every $Y$ (vertex law, Theorems P and E); the lower bound is deterministic for every $Y$. So: in the model the hull is optimal up to a logarithm for every single $Y$.
3. *Why a line and not a curve.* The model forbids pieces bounded by curves because a piece "under the hyperbola over $[u, u']$" is the problem itself; a piece under any other smooth curve of curvature $\kappa$ has the same Lemma 2 with the curvature difference in place of $2Y/t^3$, so pieces under curves of different curvature gain nothing either; only pieces under curves that osculate the hyperbola to second order over long stretches would, and counting lattice points under such a curve exactly has no cheaper method.

## 4. What the model excludes, and the window difference

The theorem is a theorem about a model. Three things are outside it, and they are exactly the three faces of the wall in section 136 of the log.

**(i) Congruence-restricted pieces.** A piece $Q \cap \Lambda$ with $\Lambda \subsetneq \mathbb Z^2$ a sublattice can separate $b(x)$ from $b^+(x)$ by the lattice instead of by an edge (vertical period $\ge 2$), so Lemma 1 gives no edge through the strip and Lemma 2 does not apply. Such pieces are the lattice-point form of arithmetic (character and residue-class) methods. For the natural family of residue classes in $y$ with modulus $q$ the slack per class is $q$ instead of $1$, the support grows by $\sqrt q$, and there are $q$ classes, so the cost grows by $\sqrt q$; a general bound is not proved here. Open.

**(ii) The window difference is cheap to represent and expensive to find.** The locator needs $\#R_{Y + h} - \#R_Y$, the count of the shell $\{Y < xy \le Y + h,\ z < x \le A\}$. For $x > h$ each column holds at most one shell point, and the shell holds about $h\ln(A/z)$ points in all; each point is a piece of cost $1$, so the shell has a representation with $E = O(h\ln Y)$, and the model's lower bound for the shell is of the same small order (the shell's columns are sparse, about $h$ per dyadic range of $x$, and Lemma 1 only forces an edge through each of them). The model charges nothing for **finding** the pieces, and the shell's pieces are the divisors $x \le \sqrt{n}$ of the integers $n$ of the window: trial division. This is the second face of the wall (exactness of the near-divisors) stated in the model's own terms: the full count is hard to evaluate even with the pieces given ($Y^{1/3}$, Theorem above), the window difference is easy to evaluate and hard to locate. A lower bound for the window parity therefore needs a model that charges for locating the pieces, which this note does not provide.

**(iii) Analytic methods.** Voronoi and Fourier representations of $\#R_Y$ are not piecewise linear; section 136 refuted them for parity (truncation never pins the integer; parity is not continuous) but gave no lower bound.

A non-pointwise parity condition ($\sum\varepsilon_i\#P_i \equiv \#R_Y$ without the pointwise identity) is not a model of computation: a single piece of the right parity satisfies it, and choosing it requires the answer. The pointwise mod-2 model is the honest one, and the theorem covers it.

## 5. Numerics

| $Y$ | $z$ | points | $V^+$ (hull edges) | bound $\frac1{18}\sum w$ | $V^+/$bound | $c'Y^{1/3}\ln(A/z)$ | $V^+/$law | hull representation exact |
|---|---|---|---|---|---|---|---|---|
| $10^6$ | $100$ | $900$ | $165$ | $7.6$ | $21.8$ | $159.5$ | $1.035$ | yes (band count $2\,297\,677$) |
| $10^8$ | $464$ | $9\,536$ | $998$ | $40.4$ | $24.7$ | $987.0$ | $1.011$ | yes ($306\,938\,263$) |
| $10^{10}$ | $2154$ | $97\,846$ | $6\,068$ | $204.2$ | $29.7$ | $5\,726.2$ | $1.060$ | not run |
| $10^{12}$ | $10^4$ | $990\,000$ | $33\,013$ | $1000.0$ | $33.0$ | $31\,892.8$ | $1.035$ | not run |
| $10^8$ | $1$ | $9\,999$ | $1\,461$ | $66.2$ | $22.1$ | | | yes ($878\,755\,784$) |

Support lemma (`lemma_check.py`): maximum number of intervals $2$ in all $6500$ lines; maximum interval length $0.36$ of $8a^{3/2}/\sqrt Y$; maximum weighted sum per line $3.4$ (bound $18$); floor-match fraction $0.49$–$0.51$.

## 6. Labels

| item | label |
|---|---|
| Lemma 1 (an edge through the unit strip at every column; exact and mod 2) | proved |
| Lemma 2 (two intervals, length $8a^{3/2}/\sqrt Y$) | proved; sharp constant $2\sqrt2$ computed |
| Theorem, $E \ge \frac1{18}\sum_x\min(1, \sqrt Yx^{-3/2}) \ge Y^{1/3}/9$ for $z = Y^{1/3}$, every $Y > 4096$ | proved |
| hull representation exact and $E \le V^+ \sim c'Y^{1/3}\ln(A/z)$ | checked ($10^6$, $10^8$); law computed at four scales |
| logarithm between hull and bound | open in the model |
| congruence-restricted pieces | outside the model; open |
| window difference: $O(h\ln Y)$ pieces exist, finding them is the wall | derived |
| prior art | not searched (no web); the mechanism "a line approximates the hyperbola over $x^{3/2}/\sqrt Y$" is the standard heuristic for the $Y^{1/3}$ exponent; a formal lower bound in this model is not known to the writer (medium confidence) |


## 7. Prior art (added by the main session, 22:27 UTC, from fetched abstracts; referee h107 and this appendix)

Alcántara, Blanco, Criado, Santos (arXiv 2501.19193): the hull above $xy = n$ has $\ge 2n^{1/3} - 2$ vertices (the first $n^{1/3}$ lattice lines parallel to each asymptote contain vertices) and $\le 8.205\,n^{1/3}(\log_2 n + 2)$. Balog, Bárány (arXiv 2602.06897): order $N^{1/3}\log N$. Li (arXiv 2609.29949), introduction: "an approximation which resolves the hyperbola to this precision requires $\Omega(N^{1/3})$ linear pieces. Although this does not give a computational lower bound for $D(N)$, it suggests that improving on the exponent $1/3$ requires a mechanism beyond" a local piecewise-linear resolution; Li's own algorithm is that mechanism for the full count ($N^{9/28+o(1)}$ expected, randomised through factoring $N^{9/28}$ integers at the edge). So the mechanism of Lemma 2 is in print as a remark; what is new here is the formal model (signed representations by arbitrary polygons, exact or mod 2), the explicit constant $1/9$ for every $Y > 4096$ and every band, and the coset extension of h107. Li's algorithm lies outside the model (analytic, with the edge done candidate by candidate), consistent with the theorem; for the window parity its edge step factors the candidates themselves (section 142 of the log).
