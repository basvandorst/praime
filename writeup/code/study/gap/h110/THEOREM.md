# gapH110: lattice-restricted pieces in the piecewise-linear lattice-count model. The column lemma is a cyclotomic recurrence; the lower bound survives with the slack equal to the rank of the active combs; all-sparse representations are expensive; the mixed case is an equidistribution statement

Loops 743–748, 22:35 UTC, 25 Dec 2026. Files: `THEOREM.md` (this), `combs1d.py` (brute force over $\mathbb Z$ and $\mathbb Q$ of the one-dimensional lemma), `recur1d.py` (the cyclotomic characterisation). Context: [h105](../h105/THEOREM.md) (the theorem $E \ge Y^{1/3}/9$), [h107](../h107/REPORT.md) (referee; coset extension $E \ge Y^{1/3}/(8\sqrt{p^{\ast}} + g)$ for a common sublattice).

## 1. Model and cost

A piece is $Q_i \cap (\Lambda_i + v_i)$: a polygon (any, as in h105) intersected with a coset of an arbitrary lattice $\Lambda_i \subseteq \mathbb Z^2$ of index $q_i$. Coefficients $\varepsilon_i \in \mathbb Z \setminus \{0\}$, identity $\sum_i\varepsilon_i\mathbf 1[Q_i \cap (\Lambda_i + v_i)] = \mathbf 1[R_Y]$ pointwise on $\mathbb Z^2$ (or mod 2). Cost $E = \sum_i k_i$, the edges of the polygons; the lattice restriction is free. This is the honest cost: the lattice points of a coset of $\Lambda$ under a line segment are, after the change of basis of $\Lambda$, the lattice points of $\mathbb Z^2$ under another segment, so each edge is still one Euclid floor sum of $O(\log Y)$ operations whatever the index (for a congruence $x \equiv r \bmod g$ alone, substitute $x = r + gx'$: a floor sum with slope $g\alpha$).

Two invariants of a lattice: its **vertical period** $p(\Lambda)$, the least $p > 0$ with $(0, p) \in \Lambda$, and its **column spacing** $g(\Lambda)$, the index of the projection to the $x$-axis; $q = gp$. A coset meets a column either not at all or in an arithmetic progression of step $p$. The vertical period is all that enters below.

## 2. The column lemma (one dimension)

Fix a column $x$ with $Y_x = \lfloor Y/x\rfloor$. The cross-section of piece $i$ at $x$ is a finite union of intervals whose endpoints are the **cut heights** of $i$ at $x$ (each produced by an edge of $Q_i$); the coset contributes the comb $\mathrm{comb}_{p_i, r_i}(y) = \mathbf 1[y \equiv r_i \bmod p_i]$. Let $c_{\rm lo} < Y_x + \tfrac12 < c_{\rm hi}$ be the cut heights (of all pieces present at $x$) nearest to the staircase on each side, and $D = \min(Y_x - c_{\rm lo}, c_{\rm hi} - Y_x) - 1 \ge 0$ the number of lattice points on each side of $Y_x$ inside the stretch. On $(c_{\rm lo}, c_{\rm hi})$ the active set is constant and the identity reads
$$f(y) := \sum_{i\ {\rm active}}\varepsilon_i\,\mathrm{comb}_{p_i, r_i}(y) = s(y) := \mathbf 1[y \le Y_x] \qquad (y \in [Y_x - D, Y_x + D] \cap \mathbb Z).$$
Let $P_x$ be the set of distinct periods of the active pieces, $\mathcal D(P_x)$ the set of all divisors of its elements, and
$$r_x = \sum_{d \in \mathcal D(P_x)}\varphi(d) = \deg\Phi_x, \qquad \Phi_x(T) = \prod_{d \in \mathcal D(P_x)}\Phi_d(T),$$
with $\Phi_d$ the cyclotomic polynomials. Then $r_x \le \sum_{p \in P_x}p$, with equality iff the periods are pairwise coprime... (no: equality iff $P_x$ is a single period; in general $r_x \le \sum_{p \in P_x} p$ with $r_x = \sum\varphi(d)$ over the divisor set).

**Lemma C1 (proved).** The $\mathbb Q$-span of $\{\mathrm{comb}_{p, r} : p \in P_x, 0 \le r < p\}$ is exactly the space of sequences satisfying the linear recurrence with characteristic polynomial $\Phi_x$; its dimension is $r_x$. *Proof.* $\mathrm{comb}_{p,r}$ is a combination of the characters $y \mapsto e(ay/p)$, $0 \le a < p$, whose orders are the divisors of $p$; conversely every character of order $d \mid p$ is a combination of the $\mathrm{comb}_{p, r}$. The span is therefore the span of all characters of orders in $\mathcal D(P_x)$, i.e. of the roots of $\Phi_x$, i.e. the solution space of the recurrence $\sum_{j=0}^{r_x}\phi_jf(y - j) = 0$, $\Phi_x(T) = \sum_j\phi_jT^{r_x - j}$. $\square$

**Lemma C2 (proved).** $D \le r_x - 1$: some cut height lies within $r_x + 1$ of $Y_x$, and the line of the edge producing it satisfies $|\ell(x) - Y/x| \le r_x + 2$. *Proof.* Write $\Phi_x = (T - 1)\Psi_x$ ($1 \in \mathcal D(P_x)$ always); the recurrence applied at $y_0$ with $[y_0 - r_x, y_0] \subseteq [Y_x - D, Y_x + D]$ gives $0 = \sum_j\phi_js(y_0 - j) = \sum_{j \ge y_0 - Y_x}\phi_j = \psi_{y_0 - Y_x - 1}$ by telescoping ($\psi_k$ the coefficients of $\Psi_x$, which is monic of degree $r_x - 1$ with $\psi_{r_x - 1} = 1$ and $\Psi_x(0) = \pm1$). If $D \ge r_x$, take $y_0 = Y_x + r_x$: then $\psi_{r_x - 1} = 1 \ne 0$, a contradiction. $\square$

**Lemma C3 (computed; proved for single periods).** The exact value is $D_{\max}(P_x) = \lfloor(r_x - 1)/2\rfloor$: the admissible $y_0$ are those with $r_x - D \le y_0 - Y_x \le D$, and the obstruction is a non-vanishing middle coefficient of the palindromic $\Psi_x$. For a single period $p$, $\Psi = 1 + T + \cdots + T^{p-1}$ has all coefficients $1$, so $D_{\max} = \lfloor(p - 2)/2\rfloor$ (proved). For 19 period sets ($\{2\}$, $\{3\}$, $\{2,3\}$, $\{2,4\}$, $\{3,4\}$, $\{2,3,4\}$, $\{2,3,5\}$, $\{4,6\}$, $\{6,10,15\}$, $\{2,3,5,7\}$, $\{3,5\}$, $\{5,7\}$, $\{7\}$, $\{8\}$, $\{9\}$, $\{12\}$, $\{2,3,5,7,11\}$, $\{30\}$, $\{10,15\}$) the recurrence value equals $\lfloor(r_x - 1)/2\rfloor$ (`recur1d.py`), and the brute force over the $\mathbb Z$-span (`combs1d.py`, Smith normal form) gives the same $D$ as over $\mathbb Q$, with explicit integer combinations, e.g. $P = \{2, 3\}$: $f = \mathrm{comb}_{2,0} + \mathrm{comb}_{2,1} - \mathrm{comb}_{3,1}$ matches the step on $3$ points. **The lcm plays no role**: for $\{2, 3, 5, 7\}$, $L = 210$ but $D_{\max} = 6$ ($r = 14$); for $\{6, 10, 15\}$, $L = 30$, $r = 22$, $D_{\max} = 10$. The distance of the nearest cut height to the staircase is governed by the rank $r_x$, between $\max P_x$ and $\sum_{p \in P_x}p$.

| $P$ | $L = \mathrm{lcm}$ | $r$ | $D_{\max}$ ($\mathbb Q$ = $\mathbb Z$ = recurrence) | $\lfloor(r-1)/2\rfloor$ |
|---|---|---|---|---|
| $\{2,3\}$ | 6 | 4 | 1 | 1 |
| $\{3,4\}$ | 12 | 6 | 2 | 2 |
| $\{2,3,5\}$ | 30 | 8 | 3 | 3 |
| $\{4,6\}$ | 12 | 8 | 3 | 3 |
| $\{6,10,15\}$ | 30 | 22 | 10 | 10 |
| $\{2,3,5,7\}$ | 210 | 14 | 6 | 6 |
| $\{2,3,5,7,11\}$ | 2310 | 24 | 11 | 11 |
| $\{30\}$ | 30 | 30 | 14 | 14 |

## 3. The lower bound with lattice pieces

**Theorem L (proved; every $Y > 4096$, every band, exact or mod 2).** Let $\sigma = 2 + \max_x r_x$ over the columns of the band ($r_x$ the rank of the combs active in the stretch of the staircase at $x$). Then
$$E \;\ge\; \frac1{18}\sum_{z < x \le A}\min\Bigl(1, \frac{\sqrt Y}{\sqrt\sigma\,x^{3/2}}\Bigr) \;\ge\; (1 + o(1))\,\frac{Y^{1/3}}{9\sqrt\sigma} \quad (z = Y^{1/3}).$$
*Proof.* By Lemma C2, at every column some edge has $|\ell(x) - Y/x| \le \sigma$. Lemma 2 of h105 with slack $\sigma$ (the Taylor step gives $(b - a)^2 \le 16\sigma/c$): the set $\{|Y/t - \ell(t)| \le \sigma\}$ is at most two intervals of length $\le 8\sqrt\sigma\,a^{3/2}/\sqrt Y$. Weighted covering with $w(x) = \min(1, \sqrt Y/(\sqrt\sigma x^{3/2}))$: each interval carries weight $\le 8 + 1$, each edge $\le 18$. $\square$

This contains h105 ($\sigma = 2$, all periods $1$... with $r_x = 1$, $\sigma = 3$; the constant $1/9$ of h105 uses slack $1$ directly) and h107's coset extension (there $r_x \le p^{\ast}$ and the column spacing $g$ appears only through the weaker per-coset bookkeeping; Theorem L needs no common sublattice and no $g$). The bound is non-trivial as long as $\sigma \le Y^{2/3 - \varepsilon}$, and the exponent $1/3$ survives exactly when $\sigma = O(1)$: lattice restrictions can lower the cost only through the rank of the combs active at the staircase.

**Proposition S (proved): all-sparse representations.** If every piece has vertical period $p_i \ge \Pi$, then $E \ge \#\{\text{pieces}\} \ge \tfrac12\min(\Pi, \#R_Y/A)$, where $\#R_Y = \sum_{z < x \le A}\lfloor Y/x\rfloor \ge Y\ln(A/z) - A$. *Proof.* Every point of $R_Y$ lies in some piece, and piece $i$ holds at most $\sum_x(\lfloor Y/x\rfloor/p_i + 1) \le \#R_Y/\Pi + A$ points of $R_Y$; so $n(\#R_Y/\Pi + A) \ge \#R_Y$. Each piece has at least one edge (a point counts as one). $\square$ With $\Pi = Y^{2/3}$ this is $E \gg Y^{1/2}\ln(A/z)$: pieces so sparse that Theorem L says nothing about them are, on their own, far more expensive than the hull.

## 4. What remains: the mixed case is an equidistribution statement

The adversary who defeats Theorem L must have, at most columns, an active piece whose period is $\gg Y^{2/3}$, or many active pieces of moderate period: a comb with $p_i > 2D + 1$ contributes at most one point to the window $[Y_x - D, Y_x + D]$, so such a piece acts in the column lemma as an extra cut height (a "lattice endpoint") that costs no edge. The question is how many columns a single sparse piece can serve in this way. Its coset is $\{y \equiv \alpha x + \beta \bmod p\}$ for some $\alpha, \beta$ (plus a condition on $x$); the coset point lands within $\tau$ of the staircase at column $x$ iff $(\lfloor Y/x\rfloor - \alpha x - \beta) \bmod p \in [-\tau, \tau]$. For $p$ larger than the height range of the band this is a line within $\tau$ of the hyperbola and Lemma 2 bounds the columns by $8\sqrt\tau a^{3/2}/\sqrt Y$ per stretch: the sparse piece is no better than an edge. For moderate $p$ ($\tau \ll p \ll Y^{2/3}$) the condition is that the sawtooth $\lfloor Y/x\rfloor \bmod p$ hits a short window along a lattice line, which holds for a proportion $\approx 2\tau/p$ of the columns **if $\lfloor Y/x\rfloor$ is equidistributed modulo $p$ along the band against linear phases**, i.e. if
$$\sum_{x \in I}e\Bigl(\frac{k(\lfloor Y/x\rfloor - \alpha x)}{p}\Bigr) = o(|I|) \qquad (1 \le k < p)$$
on the relevant intervals $I$. Under this (a Weyl-sum statement for the function $Y/x$ modulo $p$, of the same kind as the equidistribution inputs of the vertex theory, true on average over $Y$ and provable for $p \ll$ a power of the interval length by van der Corput, but not deterministic for every $Y$ and every $(p, \alpha)$), each sparse piece supplies $\ll (\tau/p)(A - z) + $ (the Lemma 2 stretches) lattice endpoints near the staircase, and the covering argument goes through with the dense pieces alone: $E \gg Y^{1/3}/\sqrt{\sigma_{\rm dense}}$ minus the sparse supply. Without it, a deterministic adversary who could make $\lfloor Y/x\rfloor \equiv \alpha x + \beta \pmod p$ on a positive proportion of columns would get those columns for free. **Label:** the general-lattice lower bound at exponent $1/3$ is proved for $\sigma = O(1)$ (Theorem L), for all-sparse representations (Proposition S), and is conditional on the equidistribution of $\lfloor Y/x\rfloor \bmod p$ along lattice lines in the mixed case; this is the exact residue of gap (i) of h105.

## 5. Labels

| statement | label |
|---|---|
| cost of a lattice-restricted edge is one floor sum | proved (change of basis) |
| Lemma C1: comb span = cyclotomic recurrence of order $r_x$ | proved |
| Lemma C2: a cut height within $r_x + 1$ of the staircase | proved |
| Lemma C3: $D_{\max} = \lfloor(r_x - 1)/2\rfloor$; lcm irrelevant; $\mathbb Z$-span = $\mathbb Q$-span | computed (19 sets); proved for one period |
| Theorem L: $E \ge Y^{1/3}/(9\sqrt{2 + \max_xr_x})$ | proved |
| Proposition S: all periods $\ge \Pi$ forces $E \ge \frac12\min(\Pi, \#R_Y/A)$ | proved |
| mixed case (sparse pieces with $\tau \ll p \ll Y^{2/3}$) | reduced to the equidistribution of $\lfloor Y/x\rfloor \bmod p$ along lattice lines; open as a deterministic statement |
