# gapH107: referee of the lower bound of gapH105 (edges of a piecewise-linear exact count of the hyperbola region)

Loops 727–730. Files: `REPORT.md` (this), `adv_lemma.py` (adversarial Lemma 2 test), `coset_hull.py` (sublattice classes and the window shell). Reviewed: `/tmp/claude-1000/s/369893850648/scratchpad/gapH105/THEOREM.md`. Written 19:40 UTC, 25 Dec 2026.

## Verdicts

| item | verdict |
|---|---|
| (1) model well defined; contains hull, Euclid/Sierpiński floor sums, Tao–Croot–Helfgott, hyperbola symmetry, recursive floor sums | holds; one fix in the hull upper bound ($E \le V^+ + 3$, not $E \le V^+$: the region under the whole hull chain is one polygon with $V^+$ hull edges, two vertical sides and the bottom) |
| (2) Lemma 1 for non-convex pieces, holes, segments, points; mod 2 | holds |
| (3) Lemma 2: two intervals, length $8a^{3/2}/\sqrt Y$, constant, case $b > 2a$ | holds; adversarial maximum $0.357$ of the bound (sharp constant $2\sqrt2$ confirmed) |
| (4) weight $\le 18$ per edge; $\sum w$ and the constants $1/9$, $1/6$ | holds; measured maximum weight per line $3.57$ |
| (5) vertical and horizontal edges | holds (steep lines weight $\le 0.65$, horizontal $\le 0.97$) |
| (6i) congruence-restricted pieces | partly closed: extension proved below, $E \ge Y^{1/3}/(8\sqrt{p^{\ast}} + g)$ for pieces restricted to cosets of lattices containing a common sublattice with vertical period $p^{\ast}$ and column spacing $g$; so the exponent $1/3$ survives bounded moduli; growing moduli open. Pure coset partitions cost $q^{2/3}$ more (measured $1.56, 2.05, 2.89, 4.57, 9.61, 22.8$ against $q^{2/3} = 1.59, 2.08, 2.92, 4.64, 9.65, 21.5$) |
| (6ii) window shell outside the bound | holds (shell points $18, 45, 262$ at $h = 10, 20, 100$, $Y = 10^8$; no column with two points) |
| (7) novelty | mechanism folklore; a formal model theorem not known to me (low–medium confidence); search terms below |
| (8) numerics | reproduced: $V^+ = 165$ at $10^6$ (ratio $21.8$), $2460$ at $10^9$ (ratio $26.9$, law ratio $1.028$); representation exact at $10^6$ |

Overall: **the theorem holds as stated** (every $Y > 4096$, every band, exact or mod 2, $E \ge \frac1{18}\sum_x\min(1, \sqrt Yx^{-3/2})$). Two fixes of wording ($E \le V^+ + 3$; "upper hull of $b$" in the script output is the two-point chord, irrelevant, the representation uses the lower hull of $b^+$) and one extension (6i).

## (1) Model

Well defined: pieces are bounded sets with boundary inside $k_i$ segments, integer non-zero coefficients, pointwise identity on $\mathbb Z^2$, cost $\sum k_i$. Each known method, expressed:

- **Hull method** (Tao–Croot–Helfgott, our locator): one piece, the polygon under the lower hull chain of the points $b^+(x)$ over the band with the two vertical sides and $y = 1$ as bottom: $k = V^+ + 3$. Exactness checked by the fork's script ($10^6$, $10^8$) and by me ($10^6$). The note's "$E \le V^+$" should read $E \le V^+ + 3$ (or: $V^+$ non-vertical edges).
- **Euclid / Sierpiński floor sums**: each $\sum_{x \in [u, u']}\lfloor\alpha x + \beta\rfloor$ is the trapezoid under a segment, $k = 4$; the direct column sums $x \le Y^{1/3}$ are vertical segments, $k = 1$ each.
- **Dirichlet symmetry** $a \leftrightarrow Y/a$: the reflection is linear with determinant $-1$, polygons to polygons; the identity $D = 2\#\{x \le \sqrt Y\} - \lfloor\sqrt Y\rfloor^2$ is a signed polygon union.
- **Recursive floor sums, "all distinct values of $\lfloor Y/a\rfloor$" ($\sqrt Y$ methods)**: vertical segments and rectangles.
- **Analytic (Voronoi, Perron), FFT**: not piecewise linear and not exact; outside, as the note says. Prime-counting methods of Deléglise–Rivat type do not apply to $\sum\lfloor Y/a\rfloor$.

I know of no exact method for $D(Y)$ or $D_{\rm half}(Y)$ outside the model (medium confidence; same as the note's).

## (2) Lemma 1

For every piece type the argument is topological: the closed segment $[b(x), b^+(x)]$ is connected, one endpoint in $Q_i$ and one in its complement, so it meets $\partial Q_i \subset \bigcup_{\rm edges}e$. Holes: their boundaries are among the $k_i$ segments. A point piece: boundary is the point, counted as one degenerate segment; it meets the strip only at its own abscissa and carries weight $\le 1$, consistent with the accounting. A segment piece: $k = 1$, same. Mod 2: $\sum\varepsilon_ig_i(x) \equiv 1$ forces some $g_i(x) \ne 0$. Unbounded pieces would also be fine. Holds.

## (3) Lemma 2

Checked the Taylor step ($\varphi(a) + \varphi(b) \ge 2\varphi(m) + c(b - a)^2/4$ with $\varphi'' \ge c$), the inequality $(b - a)^2 \le 16/c$, $c = 2Y/b^3 \ge Y/(4a^3)$ for $b \le 2a$, and the case $b > 2a$ ($a \ge Y/64$ contradicts $a \le \sqrt Y$ for $Y > 4096$). The components of $\{|\varphi| \le 1\}$ satisfy $|\varphi| \le 1$ throughout, so sub-intervals inherit the hypothesis. Holds.

Adversarial test (`adv_lemma.py`, $Y = 10^8$, whole band scanned, exact rationals for chords, integer slopes and horizontals):

| family | lines | max intervals | max $(b - a)/(8a^{3/2}/\sqrt Y)$ | max weight (bound 18) |
|---|---|---|---|---|
| tangents, shifted intercept | 399 | 1 | 0.356 | 3.57 |
| chords through two staircase points | 300 | 2 | 0.357 | 3.35 |
| integer slopes $-k$ through a staircase point | 300 | 2 | 0.353 | 2.81 |
| steep lines (slope $-10$ to $-10^6$) | 200 | 1 | 0.000 | 0.65 |
| horizontal $y = h$ | 300 | 1 | 0.002 | 0.97 |
| fork's random recipe | 399 | 2 | 0.357 | 3.17 |

The maximum $0.357 \times 8 = 2.85$ is the sharp tangency constant $2\sqrt2 = 2.83$ (measured with $a$ the left end rather than the midpoint). Never more than two intervals.

## (4), (5) Weights and constants

Per interval with $a \ge Y^{1/3}$: $(8a^{3/2}/\sqrt Y + 1)\sqrt Y/a^{3/2} = 8 + \sqrt Y/a^{3/2} \le 9$; with $a < Y^{1/3}$: fewer than $9$ integers of weight $\le 1$. Two intervals: $18$. $\sum_{z < x \le A}\sqrt Yx^{-3/2} \ge \sqrt Y(2(z + 1)^{-1/2} - 2A^{-1/2})$, giving $E \ge \frac19(\sqrt{Y/(z + 1)} - Y^{1/4})$ and $Y^{1/3}/9$ at $z = Y^{1/3}$; $z = 0$ adds $Y^{1/3}$ unit weights: $3Y^{1/3}/18 = Y^{1/3}/6$. Vertical edges: weight $\le 1$. Horizontal: $\{|Y/t - h| \le 1\}$ has length $\le 2Y/(h^2 - 1) \approx 2a^2/Y \le 8a^{3/2}/\sqrt Y$. All hold; measured maxima are $5\times$ below the bound.

## (6i) Congruence-restricted pieces: extension

Let every piece be $Q_i \cap (\Lambda_i + v_i)$ with $\Lambda_i \supseteq \Lambda^{\ast}$ for a common sublattice $\Lambda^{\ast}$ of index $q^{\ast} = gp^{\ast}$, $g$ the generator of its $x$-projection (column spacing) and $p^{\ast}$ its vertical period (upper-triangular Hermite basis $(g, s), (0, p^{\ast})$). Restricted to a coset $C$ of $\Lambda^{\ast}$ the identity involves only the pieces whose coset contains $C$; in a column $x$ occupied by $C$ the points of $C$ are spaced $p^{\ast}$, the top point $b_C(x) \in R_Y$ and the next $b_C(x) + (0, p^{\ast}) \notin R_Y$, so Lemma 1 gives an edge with $|\ell(x) - Y/x| \le p^{\ast}$, and Lemma 2 with $1$ replaced by $p^{\ast}$ gives support intervals of length $\le 8\sqrt{p^{\ast}}a^{3/2}/\sqrt Y$, holding $\le 8\sqrt{p^{\ast}}a^{3/2}/(g\sqrt Y) + 1$ columns of $C$. Demand: each column is occupied by $q^{\ast}/g = p^{\ast}$ cosets, so $p^{\ast}\sum_xw(x)$. Supply per edge: at most $q^{\ast}$ cosets, each $\le 2(8\sqrt{p^{\ast}}/g + 1)$. Hence

$$E \;\ge\; \frac{p^{\ast}\sum_xw(x)}{2q^{\ast}(8\sqrt{p^{\ast}}/g + 1)} = \frac{\sum_xw(x)}{16\sqrt{p^{\ast}} + 2g} \;\ge\; (1 + o(1))\frac{Y^{1/3}}{8\sqrt{p^{\ast}} + g} \quad (z = Y^{1/3}),$$

which is the theorem at $p^{\ast} = g = 1$. **Proved** (same two lemmas). Consequence: congruence restrictions to bounded moduli cannot change the exponent; the bound is vacuous for $p^{\ast} \ge Y^{2/3}$ or $g \ge Y^{1/3}$, so sublattice pieces of large index remain the open gap. Evidence that they do not help: splitting $R_Y$ by $y \bmod q$ and taking the hull of each class costs $q^{2/3}V^+$ (hull scaling with covolume $q$; measured ratios above, `coset_hull.py`, $Y = 10^8$: $1.56, 2.05, 2.89, 4.57, 9.61, 22.8$ for $q = 2, 3, 5, 10, 30, 100$ against $q^{2/3} = 1.59, 2.08, 2.92, 4.64, 9.65, 21.5$); splitting by $x \bmod q$ costs $1.66, 2.17, 2.94, 4.25, 7.11, 9.45$ (saturating because the classes get short). Mixed strategies untested; label: open for unbounded moduli.

## (6ii) Window shell

The shell $\{Y < xy \le Y + h,\ z < x \le A\}$ at $Y = 10^8$, $z = 464$: $18, 45, 262$ points for $h = 10, 20, 100$ ($h\ln(A/z) = 31, 61, 307$), no column with two points. Each point is a cost-1 piece, and Lemma 1 forces an edge only through the columns that hold a shell point, so the model's bound for the shell is $O(h\ln Y)$. Confirmed: the theorem bounds the full count $\#R_Y$, not the window difference; finding the shell's pieces is trial division, which the model does not charge. Holds as stated.

## (7) Novelty (no web access; recollection)

The mechanism "a line approximates $Y/x$ to within one over $x^{3/2}/\sqrt Y$ columns, so $Y^{1/3}$ lines are needed" is the standard heuristic behind the $Y^{1/3}$ exponent (Voronoi–Sierpiński error terms, Tao–Croot–Helfgott's remarks). I do not recall a published lower bound in a formal piecewise-linear or decision-tree model for counting lattice points under a hyperbola (low–medium confidence that it is not in print). Search terms for the main session: "lower bound" "divisor summatory function" algorithm; "lattice points" hyperbola "convex hull" complexity "lower bound"; "algebraic decision tree" "lattice point counting"; Tao Croot Helfgott "Deterministic methods to find primes" section on $\sum\lfloor x/n\rfloor$; Sutherland "divisor sum" "$x^{1/3}$"; Galway "Dissecting a sieve"; Hurst "computations of the Mertens function" (uses hull-type counting).

## (8) Numerics

`hull_vs_bound.py` rerun: $Y = 10^6$: $V^+ = 165$, bound $7.6$, ratio $21.8$, law ratio $1.035$, representation exact ($2\,297\,677$); $Y = 10^9$: $V^+ = 2460$, bound $91.3$, ratio $26.9$, law ratio $1.028$. The script's "V(upper hull of b)=1" is the chord of the two endpoints (the points lie under a convex curve), not a bug but not the hull in question.

## Score recommendation

A clean deterministic theorem for every $Y$ with explicit constants, in a model containing every known exact method, plus the coset extension; it turns the wall's first face (hull sharpness) into a proved optimality statement up to the logarithm. It is a model theorem, not a lower bound for the window parity (gap ii) nor for arithmetic or analytic methods, and the plan's rung E asks for a lower bound on short-interval counting. Recommendation: record as proved; the main session decides whether a model-restricted lower bound earns a point (half of what an unconditional one would).
