# Lower bound for lattice-count representations with congruence pieces (model $M_q$)

Fork h155, loops 985–990, 26 Dec 2026. Extends section 138 (h105, THEOREM.md) and its referee's coset extension (h107, REPORT.md, (6i)). Files here: `THEOREM.md` (this), `residue_runs.py`, `residue_runs.log`, `residue_runs.json`.

## 0. Statement

Notation as in h105: $R_Y = \{(x, y) \in \mathbb Z^2 : z < x \le A,\ 1 \le y \le Y/x\}$, $A = \lfloor\sqrt Y\rfloor$, $w(x) = \min(1, \sqrt Y\,x^{-3/2})$, $\sum_{z < x \le A}w(x) = (2 + o(1))Y^{1/3}$ for $z = Y^{1/3}$.

**Model $M_q$.** A representation $\sum_i\varepsilon_i\,\mathbf 1[Q_i \cap (\Lambda_i + v_i)] = \mathbf 1[R_Y]$ on $\mathbb Z^2$ (exactly or mod 2), $Q_i$ polygons as in h105, $\Lambda_i \subseteq \mathbb Z^2$ sublattices of index $m_i \le q$, $v_i \in \mathbb Z^2$. Cost $E = $ total number of edges. No common sublattice is assumed.

**Theorem 1 (proved).** Let $L = \operatorname{lcm}(m_i)$ (so $L \le L_q := \operatorname{lcm}(1, \dots, q) < e^{1.03883\,q}$), and assume $L \le Y^{1/2}$. Every representation in $M_q$ has
$$E \;\ge\; \frac{1}{16\sqrt L + 2L}\sum_{z < x \le \min(A,\,Y/L)}w(x) \;\ge\; (1 + o(1))\,\frac{Y^{1/3}}{8\sqrt L + L} \qquad (z = Y^{1/3}).$$
More precisely, with $(g, s), (0, p^{\ast})$ the upper-triangular Hermite basis of $\Lambda^{\ast} = \bigcap_i\Lambda_i$ (so $g, p^{\ast} \mid L$), $E \ge \sum_xw(x)/(16\sqrt{p^{\ast}} + 2g)$, which is h107's bound (6i) applied to $\Lambda^{\ast}$; h107 stated it for families with a common sublattice given in advance, and the point here is only that every family in $M_q$ has one, of controlled index.

**Corollary (proved).** For every $Y$, every representation of $R_Y$ (exact or mod 2) whose congruence pieces have moduli with $\operatorname{lcm} \le Y^{o(1)}$ needs $Y^{1/3 - o(1)}$ edges; in particular every representation in $M_q$ with $q \le \varepsilon\ln Y$ needs $\ge Y^{1/3}/(2e^{1.04\,\varepsilon\ln Y}) = Y^{1/3 - 1.04\varepsilon}/2$ edges for large $Y$. The bound is non-trivial for $q < 0.32\ln Y$ and vacuous beyond.

**Theorem 2 (h107, proved; restated).** If all $\Lambda_i$ contain a common sublattice of index $q^{\ast} = gp^{\ast} \le q$, then $E \ge \sum_xw(x)/(16\sqrt{p^{\ast}} + 2g) \ge (1 + o(1))Y^{1/3}/(8\sqrt q + q)$: a constant polynomial in $q$.

**Open (stated precisely in section 3).** A constant polynomial in $q$ for general $M_q$ (mixed moduli without a small common sublattice). The computed evidence (section 2) is that the residue-covering mechanism that would give it works with run lengths $O(q\ln q)$ at the bottom of the band and $O(q\,t^{\ast})$ at the top, but a deterministic proof needs the equidistribution of $\lfloor Y/x\rfloor \bmod m$ over short stretches for every $Y$, which is not available.

## 1. Proof of Theorem 1

Every sublattice of index $m$ contains $m\mathbb Z^2$ (the quotient has order $m$), so $\Lambda_i \supseteq m_i\mathbb Z^2 \supseteq L\mathbb Z^2$ for all $i$, and $\Lambda^{\ast} = \bigcap_i\Lambda_i \supseteq L\mathbb Z^2$ has index $q^{\ast} \le L^2$. Each coset $\Lambda_i + v_i$ is a union of cosets of $\Lambda^{\ast}$. Fix a coset $C$ of $\Lambda^{\ast}$, with Hermite data: $C$ occupies the columns $x \equiv a \pmod g$ and in each such column its points are spaced $p^{\ast}$ apart. Restricted to $C$, the identity reads $\sum_{i : C \subseteq \Lambda_i + v_i}\varepsilon_i\mathbf 1[Q_i] = \mathbf 1[R_Y]$ on $C$: a plain linear-piece representation of $R_Y \cap C$.

*Lemma 1 on $C$.* In a column $x$ occupied by $C$ with $Y/x \ge p^{\ast}$, let $b_C(x)$ be the top point of $C$ with $y \le Y/x$ (it exists and has $y \ge 1$) and $b_C^+(x) = b_C(x) + (0, p^{\ast}) \notin R_Y$. As in h105 Lemma 1, some relevant piece contains exactly one of them, so an edge of its polygon meets the vertical segment $[b_C, b_C^+]$ of length $p^{\ast}$; its line $\ell$ (if not vertical) satisfies $|\ell(x) - Y/x| \le p^{\ast}$, because $Y/x \in [y(b_C), y(b_C) + p^{\ast})$.

*Lemma 2 with slack $p^{\ast}$.* For $\varphi(t) = Y/t - \ell(t)$, the set $\{|\varphi| \le p^{\ast}\} \cap (z, A]$ lies in at most two intervals $[a, b]$ with $b - a \le 8\sqrt{p^{\ast}}\,a^{3/2}/\sqrt Y$: Taylor at the midpoint with $\varphi'' \ge Y/(4a^3)$ gives $(b - a)^2 \le 16p^{\ast} \cdot 4a^3/Y$ (the case $b > 2a$ is excluded for $Y > 4096\,p^{\ast 2}$ as in h105). Such an interval contains at most $8\sqrt{p^{\ast}}a^{3/2}/(g\sqrt Y) + 1$ columns of $C$, each of weight $\le w(a) \le \sqrt Y/a^{3/2}$ (for $a \ge Y^{1/3}$; for $a < Y^{1/3}$ the weights are $\le 1$ and the interval has at most $8\sqrt{p^{\ast}}/g + 1$ columns of $C$), so an edge serves weight at most $2(8\sqrt{p^{\ast}}/g + 1)$ on $C$.

*Counting.* Demand: every column $x \le \min(A, Y/p^{\ast})$ is occupied by $q^{\ast}/g = p^{\ast}$ cosets of $\Lambda^{\ast}$, each needing an edge there, total $p^{\ast}\sum_xw(x)$. Supply: an edge belongs to one piece $i$ and is relevant to the cosets $C \subseteq \Lambda_i + v_i$, at most $q^{\ast}$ of them, each served with weight $\le 2(8\sqrt{p^{\ast}}/g + 1)$. Hence
$$E \cdot q^{\ast} \cdot 2\Bigl(\frac{8\sqrt{p^{\ast}}}{g} + 1\Bigr) \;\ge\; p^{\ast}\sum_xw(x), \qquad E \;\ge\; \frac{\sum_xw(x)}{16\sqrt{p^{\ast}} + 2g}.$$
With $p^{\ast}, g \le L$ this is $\ge \sum_xw(x)/(16\sqrt L + 2L)$. The restriction $x \le Y/p^{\ast}$ costs nothing when $p^{\ast} \le \sqrt Y$. The bound $L_q = e^{\psi(q)} < e^{1.03883\,q}$ is Rosser–Schoenfeld (recalled). $\square$

Remarks. (a) The supply count uses $q^{\ast}$ cosets per edge; a piece of index $m_i$ is relevant to only $q^{\ast}/m_i$ cosets, so pieces of large index are charged less, but the worst case ($m_i = 1$) fixes the constant. (b) Mod 2 the same proof works (Lemma 1 mod 2 as in h105). (c) The exponent is sharp in the model since the hull is in it; the constant is not: at $L = 1$ the bound is $Y^{1/3}/9$ against the hull's $c'Y^{1/3}\ln(A/z)$, and for cosets the measured cost of the natural constructions grows with the index ($q^{2/3}V^+$ for the hull per class $y \bmod q$, h107 `coset_hull.py`), while the bound falls like $1/L$.

## 2. The residue-covering mechanism (why a polynomial constant should hold, and why it is not proved here)

Where the brief's argument stands. In a column $x$ with no edge through the unit segment $[b(x), b^+(x)]$, each piece contains both points or neither, so with $I(x) = \{i : b(x) \in Q_i\}$ the periodic function $f_x(y) = \sum_{i \in I(x)}\varepsilon_i\mathbf 1[(x, y) \in \Lambda_i + v_i]$ satisfies $f_x(F(x)) = 1$, $f_x(F(x) + 1) = 0$. Over a stretch of columns in one class $x \bmod L$ where $I(x)$ is constant, $f$ is one function of $y \bmod L$ with $L = \operatorname{lcm}(m_i : i \in I)$, and the hit residues $R = \{F(x) \bmod L\}$ must satisfy $R \cap (R + 1) = \emptyset$. Two gaps: (i) $I(x)$ changes when an edge passes between $b(x)$ and $b(x + 1)$ without meeting a unit segment; such an edge is within $Y/x^2 + 2$ of the curve somewhere in $[x, x + 1]$, and Lemma 2 with that slack allows it a support of $\asymp\sqrt x$ columns, too long to charge. (ii) With mixed moduli $L$ is large and the hit set is sparse in $\mathbb Z/L$: $R \cap (R + 1) \ne \emptyset$ needs $F(x) - F(x') \equiv 1 \pmod L$, which below $x < \sqrt{Y/2}$ (steps $\ge 2$) requires a genuine wrap of length $L$. To use the $\mathbb Z$-span of the indicators of progressions with moduli $\le q$ (dimension $\asymp q^2$ against period $L$) one needs that $\lfloor Y/x\rfloor \bmod m$ is equidistributed, jointly for all $m \le q$, over the stretch, deterministically for every $Y$: a short-interval statement about $\lfloor Y/x\rfloor$ that is not available (on average over $Y$ it is elementary, and that is not what a lower bound for every $Y$ needs).

Computed (`residue_runs.py`, Y = 1e8 and 1e10, q = 2, 3, 5, 7, 40 random starts at each of five scales X): the number of steps $t$ (within one class $x \equiv x_0 \bmod q$) until $\lfloor Y/x\rfloor \bmod q$ has taken all $q$ values, against the drift scale $t^{\ast} = X^{3/2}/(q\sqrt Y)$ at which the second-order term of $Y/x$ shifts the residue pattern by one unit.

| $Y$ | $q$ | $X = z$ (mean / max run) | $X = A/4$ | $X = A/2$ | $t^{\ast}$ at $A/2$ | max run $/ t^{\ast}$ at $A/2$ |
|---|---|---|---|---|---|---|
| $10^8$ | 2 | 1.8 / 6 | 3.2 / 13 | 2.5 / 18 | 17.7 | 1.02 |
| $10^8$ | 3 | 5.8 / 10 | 5.4 / 14 | 4.2 / 16 | 11.8 | 1.36 |
| $10^8$ | 5 | 8.2 / 15 | 11.1 / 30 | 7.2 / 15 | 7.1 | 2.12 |
| $10^8$ | 7 | 17.4 / 29 | 15.6 / 31 | 10.9 / 30 | 5.1 | 5.94 |
| $10^{10}$ | 2 | 2.4 / 7 | 3.2 / 26 | 2.4 / 21 | 55.9 | 0.38 |
| $10^{10}$ | 3 | 5.2 / 16 | 4.8 / 33 | 4.7 / 36 | 37.3 | 0.97 |
| $10^{10}$ | 5 | 8.8 / 19 | 9.7 / 28 | 5.8 / 26 | 22.4 | 1.16 |
| $10^{10}$ | 7 | 16.2 / 35 | 13.8 / 42 | 10.0 / 35 | 16.0 | 2.19 |

Reading (computed, not proved): at the bottom of the band the steps $\lfloor Y/x\rfloor - \lfloor Y/(x + q)\rfloor \approx qY/x^2$ are large and the residues behave like coupon collecting, mean run $\approx q\ln q$ ($1.8, 5.8, 8.2, 17.4$ against $q\ln q = 1.4, 3.3, 8.0, 13.6$); at the top the runs are governed by the drift, max run $\le 6\,t^{\ast}$ in every cell and $\le 2.2\,t^{\ast}$ at $10^{10}$ for $q \le 7$. Both regimes give runs $\ll q\,t^{\ast} + q\ln q$ with $q\,t^{\ast} = X^{3/2}/\sqrt Y$, exactly the support length of h105's Lemma 2. So the mechanism, if it could be made deterministic and combined with a charge for the between-column edges of gap (i), would give $E \ge \sum_xw(x)/\mathrm{poly}(q)$; neither step is done here.

## 3. What is proved and what is open

| Statement | Label |
|---|---|
| $E \ge \sum_xw(x)/(16\sqrt{p^{\ast}} + 2g)$ for every family in $M_q$, with $(g, p^{\ast})$ from $\bigcap_i\Lambda_i$; $\le$ via $L = \operatorname{lcm}(m_i) \le L_q < e^{1.04q}$ | proved (this note, from h105 Lemmas 1, 2 and h107 (6i)) |
| Exponent $1/3$ survives congruence pieces of index $\le q$ for $q \le \varepsilon\ln Y$ (every $Y$, exact or mod 2) | proved (Corollary) |
| Common sublattice of index $\le q$: constant $8\sqrt q + q$ | proved (h107) |
| Polynomial constant for general $M_q$ | open; mechanism identified (section 2), computed to work at $q \le 7$ |
| Moduli $\ge \ln Y$ (index $Y^{\varepsilon}$) | open; the bound is vacuous there |
| Residue-run scales $q\ln q$ (bottom), $\le 6t^{\ast}$ (top) | computed |

**Consequence for the plan.** In the piecewise-linear model enlarged by congruence pieces of index $\le q$, no exact or mod-2 lattice-count representation of $R_Y$ (hence of $D_{\rm half}(Y)$) has fewer than $Y^{1/3}/(8\sqrt{L_q} + L_q)$ edges, for every $Y$; for bounded $q$ this is $\Theta(Y^{1/3})$, and for $q \le \varepsilon\ln Y$ it is $Y^{1/3 - 1.04\varepsilon}$. Congruence tricks with moduli below $\ln Y$ cannot bring the hull method below the $x^{1/3}$ wall; moduli of size $Y^{\varepsilon}$ remain outside every lower bound we have, and the only evidence there is the measured growth of the natural coset constructions (h107).
