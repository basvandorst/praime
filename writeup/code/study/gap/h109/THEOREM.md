# gapH109: the logarithm in the piecewise-linear model: genuine for exact-fit partitions (computed, constant $0.56\,c'$, the hull is not optimal), not reachable by the column-covering or strip arguments; what a proof needs

Loops 737–742, 22:34 UTC, 25 Dec 2026. Files: `THEOREM.md` (this), `exactfit.py` (minimal exact-fit partition by greedy maximal extension with a margin LP; exact verification of the representation), `cutset.py` (cut sets of free lines), `ef_1e6.json`, `ef_1e7.json`, `ef_1e8.json`, `ef_1e10.json` (all pieces and the dyadic tables).

Model and notation as in [h105](../h105/THEOREM.md): band $(z, A]$, $A = \lfloor\sqrt Y\rfloor$, $z = \lfloor Y^{1/3}\rceil$; $F(x) = \lfloor Y/x\rfloor$, $b(x) = (x, F(x)) \in R_Y$, $b^+(x) = b(x) + (0, 1) \notin R_Y$; a representation is a signed family of polygons with $\sum\varepsilon_i\mathbf 1[Q_i \cap \mathbb Z^2] = \mathbf 1[R_Y]$ on $\mathbb Z^2$; cost $E$ = edges. h105 proved $E \ge Y^{1/3}/9$; the hull method uses $V^+ = c'Y^{1/3}\ln(A/z)(1 + o(1))$ edges, $c' = 0.692543$.

## 1. Exact fits and the partition number $M(Y)$

A line $\ell$ **fits exactly** at the column $x$ if $\lfloor\ell(x)\rfloor = F(x)$, i.e. $F(x) \le \ell(x) < F(x) + 1$: exactly the condition under which the trapezoid under $\ell$ is right at $x$, and (Lemma 1 of h105) exactly the condition under which the edge on $\ell$ cuts the unit segment $[b(x), b^+(x)]$. An interval of columns is an **exact-fit interval** if one line fits exactly at all its columns. The property is hereditary, so the greedy left-to-right maximal extension gives the minimum number $M(Y)$ of exact-fit intervals covering the band; $M(Y)$ trapezoids (one per interval, no cancellation) represent $R_Y$ exactly, so $E_{\min} \le M(Y) + O(1)$ non-vertical edges. Feasibility of an interval is the linear programme $\max m$ subject to $F(x) + m \le \alpha x + \beta \le F(x) + 1 - m$; the interval is feasible iff $m > 0$ (we require $m > 10^{-9}$ and verify every piece afterwards: the line's floors equal $F$ at every column and the signed count reproduces $\sum F$ exactly).

**Proposition 1 (computed; representations verified exact at $10^6, 10^7, 10^8$).**

| $Y$ | columns | $M(Y)$ | $V^+$ | $c'Y^{1/3}\ln(A/z)$ | $M/\text{law}$ | $V^+/\text{law}$ | $M/V^+$ |
|---|---|---|---|---|---|---|---|
| $10^6$ | 900 | 89 | 165 | 159.5 | 0.558 | 1.035 | 0.539 |
| $10^7$ | 2 947 | 238 | 430 | 401.1 | 0.593 | 1.072 | 0.553 |
| $10^8$ | 9 536 | 555 | 998 | 987.0 | 0.562 | 1.011 | 0.556 |
| $10^{10}$ | 97 846 | 3 252 | 6 068 | 5 726.2 | 0.568 | 1.060 | 0.536 |

Pieces per dyadic block of $x$ are constant along the band ($10^{10}$: $656, 604, 577, 553, 561$ for the five full blocks, against hull edges $1303, 1060, 1061, 1043, 1040$), so $M(Y) = (0.57 \pm 0.02)\,c'\,Y^{1/3}\ln(A/z)$: **the logarithm is genuine for exact-fit partitions, and the hull is not the optimal representation in the model: free lines (any slope, any intercept) fit exactly $1.8$ times longer than hull edges**, because hull edges must pass through two lattice points $b^+$. Mean exact-fit length by block at $10^{10}$: $3.3, 7.1, 15.0, 31.1, 61.5, 103$ against hull edge means $1.7, 4.1, 8.1, 16.5, 33.1, 55.4$ and the hull-spacing law $x/(c'Y^{1/3}) = 1.4, 2.9, 5.8, 11.5, 23.1, 46.2$; the free-line within-1 bound $8x^{3/2}/\sqrt Y$ is $8, 23, 64, 181, 512, 1448$: exact fits are a factor $2$–$14$ shorter than the within-1 support and the gap grows like $(x/Y^{1/3})^{1/2}$.

## 2. Why: cut sets are scattered

`cutset.py`: lines tangent to $Y/x$ at a random $x_0$ (log-uniform in the band) with a uniform vertical shift in $[-1/2, 1/2]$; $3000$ lines at $10^8$, $2000$ at $10^{10}$.

| quantity | $10^8$ | $10^{10}$ |
|---|---|---|
| within-1 support / Lemma-2 bound $8x_0^{3/2}/\sqrt Y$ | 0.247 | 0.246 |
| cut set (columns with $\lfloor\ell\rfloor = F$) / support | 0.569 | 0.580 |
| cut set / Lemma-2 bound | 0.144 | 0.146 |
| maximal exact-fit run through $x_0$ / hull spacing $x_0/(c'Y^{1/3})$ | 0.70 | 0.62 |
| run / support | 0.27 | 0.22 |

By block at $10^{10}$ (support, cut set, run; medians of the run in brackets): $x_0 \in [2154, 4308)$: $3.5, 2.0, 1.5\,[2]$; $[8616, 17232)$: $27.8, 16.7, 6.4\,[4]$; $[34464, 68928)$: $221, 131, 12.5\,[4]$; $[68928, 137856)$: $473, 282, 15\,[6]$. So a free line cuts $\asymp 0.15 \cdot 8x^{3/2}/\sqrt Y$ columns, growing with $x$ exactly as Lemma 2 allows, **but scattered**: the cut set is a union of runs of length $\asymp x/Y^{1/3}$ (the hull spacing), separated by columns where $\lfloor\ell\rfloor = F \pm 1$. Heuristic (derived, matches the data): with $g(x) = \ell(x) - Y/x$ concave of curvature $2Y/x^3$ and $u(x) = \{Y/x\}$ equidistributed, the line fits at $x$ iff $u(x) + g(x) \in [0, 1)$, which fails with probability $|g(x)|$; the first failure after the tangency comes when $\sum_t Yt^2/x^3 \asymp 1$, i.e. at $t \asymp x/Y^{1/3}$, while the cut set over the whole support has density $1 - |g|$, mean $2/3$ (measured $0.57$).

## 3. Consequences for a lower bound with the logarithm

**(a) The column-covering argument cannot give it.** h105's Lemma 1 charges each column to one cutting edge; an edge genuinely cuts $\asymp x^{3/2}/\sqrt Y$ columns (Section 2), so the covering bound is $\sum_x\sqrt Y x^{-3/2} \asymp Y^{1/3}$ with no logarithm, and this is sharp for the incidence count, not an artefact of Lemma 2's constant.

**(b) The Balog–Bárány strip argument transfers to the same $Y^{1/3}$.** The strip $Y < xy \le Y + \Delta$, $\Delta \asymp Y^{1/3}$, has $\asymp \Delta\ln(A/z)$ lattice points, one per column at a fraction $\Delta/x$ of the columns; an edge at position $x$ cuts $\asymp x^{3/2}/\sqrt Y$ columns and hence $\asymp (\Delta/x)\,x^{3/2}/\sqrt Y = (x/Y^{1/3})^{1/2}$ strip columns (lattice-area constraint: three non-collinear strip points of one edge span $\gg x/Y^{1/3}$, which allows exactly this many collinear clusters); dividing the strip count by the capacity gives $\sum_{X\ {\rm dyadic}}\Delta\,(Y^{1/3}/X)^{1/2} \asymp Y^{1/3}$ again. In Balog–Bárány the capacity is $O(1)$ because the objects are hull edges through lattice points; in the model the edges are free lines.

**(c) Where the logarithm lives: the cell-mass structure.** Write $\mu_x = \sum_{i\ {\rm present\ at}\ x}\varepsilon_i\,\delta_{\ell_i(x)}$ (signed point masses at the heights of the pieces' upper lines at column $x$). The representation condition is exactly: $\mu_x([y, y + 1)) = \delta_{y, F(x)}$ for every integer $y$: unit signed mass in the current cell $[F(x), F(x) + 1) \ni Y/x$, zero in every other unit cell. A line that is not an exact fit at $x$ sits in a non-current cell and must be cancelled there by a line of opposite sign in the same cell at that column. Two distinct lines in a cancelling pair are split by a cell boundary at a column $x$ whenever an integer lies between them; over a stretch where $|\ell_i - \ell_j| = \eta(x) < 1$ the split columns are those with $\{\ell_i(x)\} \in [1 - \eta, 1)$, a set of density $\eta$ **if the fractional parts $\{\ell_i(x)\}$ equidistribute**, and at a split column one member of the pair is alone in a non-current cell and needs a third line, whose own wrong set must then be matched, and so on; a pair that is never split cancels identically and is useless. So every representation is, up to null pairs, a set of exact-fit pieces plus cancelling clusters whose members are split only at columns where the fractional parts avoid a gap. The logarithm therefore rests on an **equidistribution statement for $\{Y/x\}$ and for $\{sx + c\}$ along the band**, the same kind of arithmetic input that gives Balog–Bárány their logarithm through the divisor sum over the strip. Without it the model admits representations whose lines are chosen against the specific fractional parts (the exact-fit partition is one), and a deterministic lower bound can only use what holds for every staircase: Lemma 2, which has no logarithm.

**(d) Honest status.** The logarithm lower bound in the model is **not proved here**. What is established: (i) computed: the minimal no-cancellation representation has $M(Y) = (0.57 \pm 0.02)c'Y^{1/3}\ln(A/z)$ pieces, the logarithm present, the hull beaten by the constant factor $1.8$ (new inside the model; the hull method's $V^+$ is not the model's optimum); (ii) derived: both known lower-bound mechanisms (column covering, strip count) stop at $Y^{1/3}$ in the model because free lines cut $\asymp x^{3/2}/\sqrt Y$ scattered columns; (iii) derived: the exact form of the missing input, equidistribution of fractional parts along cancelling clusters. Whether a representation **with cancellation** can beat $M(Y)$ by more than a constant was not tested; the cell-mass argument of (c) makes a saving of the logarithm implausible without such an input, but gives no bound.

## 4. Labels

| statement | label |
|---|---|
| $M(Y)$ minimal exact-fit partition by greedy (hereditary property) | proved |
| $M(Y)/V^+ = 0.54$–$0.56$ at $10^6$–$10^{10}$; $M = (0.57 \pm 0.02)c'Y^{1/3}\ln(A/z)$; representations verified exact | computed |
| cut set of a free line $\approx 0.146 \cdot 8x^{3/2}/\sqrt Y$, scattered in runs $\approx 0.65\,x/(c'Y^{1/3})$ | computed; heuristic derivation matches |
| column covering and strip counting give only $Y^{1/3}$ in the model | derived |
| cell-mass reformulation; logarithm needs an equidistribution input | derived |
| $E \ge cY^{1/3}\ln(A/z)$ in the model | open |
