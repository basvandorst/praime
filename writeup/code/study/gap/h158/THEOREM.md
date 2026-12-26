# gapH158: a polynomial constant for the $Y^{1/3}$ lower bound with congruence pieces (model $M_q$), by a one-line lemma on sums of periodic functions

Files: `THEOREM.md` (this), `lemmaQ_check.py` + `lemmaQ_check.json` (Lemma Q by exact linear algebra over $\mathbb Q$ and $\mathbb F_2$), `bound_table.py` + `bound_table.json` (the bound against h155 and the hull counts). Loops 1001–1006. Written 04:05–04:20 UTC, 26 Dec 2026. Inputs: h105 `THEOREM.md` (section 138 of the log: Lemma 1, Lemma 2, the theorem), h107 (section 142, coset extension), h155 `THEOREM.md` (section 190: model $M_q$, Theorem 1 with the constant $16\sqrt L + 2L$, $L = \mathrm{lcm}$ of the moduli, and the two gaps of the residue-covering mechanism).

## 0. Statement

Notation as in h105: $Y \ge 1$, $A = \lfloor\sqrt Y\rfloor$, band $(z, A]$, $R_Y = \{(x, y) \in \mathbb Z^2 : z < x \le A,\ 1 \le y \le Y/x\}$, $F(x) = \lfloor Y/x\rfloor$, $w(x) = \min(1, \sqrt Y\,x^{-3/2})$.

**Model $M_q$ (h155).** $\sum_i\varepsilon_i\,\mathbf 1[Q_i \cap (\Lambda_i + v_i)] = \mathbf 1[R_Y]$ on $\mathbb Z^2$, exactly or mod 2; $Q_i$ polygons as in h105 (boundary in a union of $k_i$ segments), $\Lambda_i \subseteq \mathbb Z^2$ sublattices of index $m_i \le q$, $v_i \in \mathbb Z^2$, $\varepsilon_i \in \mathbb Z \setminus \{0\}$. Cost $E = \sum_ik_i$. No common sublattice assumed. For a sublattice $\Lambda$ let $t(\Lambda) = \min\{t \ge 1 : (0, t) \in \Lambda\}$ be its **vertical period**; $t(\Lambda_i) \mid m_i$, so $t(\Lambda_i) \le q$.

**Theorem Q (proved).** Let $W = W_q := \tfrac12q(q + 1) + 1$ and $Y > 4096\,W^2$. Every representation in $M_q$, exact or mod 2, has
$$E \;\ge\; \frac{1}{16\sqrt W + 2}\sum_{z < x \le A}\min\Bigl(1, \frac{\sqrt Y}{x^{3/2}}\Bigr),$$
so for $z = Y^{1/3}$: $E \ge (1 + o(1))\,Y^{1/3}/(8\sqrt{W_q} + 1)$, and for every $q \ge 1$
$$E \;\ge\; (1 + o(1))\,\frac{Y^{1/3}}{4\sqrt2\,q + 4\sqrt2 + 1}\ \ \text{(since } 8\sqrt{W_q} \le 4\sqrt2\,(q + 1)\text{)}.$$
The constant is **linear in $q$**, with no lcm: for $q = 7$ it is $44$ against $16\sqrt{420} + 840 = 1168$ in h155. The bound is non-trivial for $q$ up to a power of $Y$ ($q < Y^{1/4}/6$ keeps $Y > 4096W^2$), against $q < 0.32\ln Y$ in h155.

**Theorem Q$'$ (proved, same proof).** The same bound holds in the larger model $M'$ of pieces on cosets of arbitrary sublattices, with $W = 1 + \sum_{t \in T}t$ where $T$ is the set of distinct vertical periods $t(\Lambda_i)$ that occur. In particular congruence conditions on $x$ alone (vertical period $1$) cost nothing beyond the constant $16\sqrt2 + 2$, and a single modulus $q$ in $y$ gives $W = q + 1$, constant $16\sqrt{q + 1} + 2$, the $\sqrt q$ growth measured for the natural coset constructions in h107.

**Corollary (proved).** For every $Y$ and every $q \le Y^{1/4}/6$: no exact or mod-2 lattice-count representation of $R_Y$ (hence of $D_{\rm half}(Y)$ over the band) with congruence pieces of index $\le q$ has fewer than $Y^{1/3}/(5.7q + 7)$ edges. Congruence pieces of polynomial size $q = Y^{\varepsilon}$ cannot bring a piecewise-linear method below $Y^{1/3 - \varepsilon}$, for every $Y$. This closes the open item of section 190 (a polynomial constant for mixed moduli) and removes its restriction $q < 0.32\ln Y$.

## 1. The lemma on sums of periodic functions

**Lemma Q (proved).** Let $f = \sum_{j=1}^kf_j$ be a function $\mathbb Z \to \mathbb Z$ (or $\to \mathbb Z/2$) with $f_j$ periodic of period $d_j \ge 1$, the $d_j$ distinct. Let $W \ge 1 + \sum_jd_j$. Then $f$ cannot satisfy
$$f(y) = 1 \ (1 \le y \le W), \qquad f(y) = 0 \ (W < y \le 2W).$$

*Proof.* Write $(\Delta_dh)(y) = h(y + d) - h(y)$; these operators commute, $\Delta_{d_j}f_j = 0$, and $\Delta_d$ maps $d_j$-periodic functions to $d_j$-periodic functions. Put $D = \sum_{j < k}d_j$ and $g = \Delta_{d_1}\cdots\Delta_{d_{k-1}}\Delta_1f = \Delta_{d_1}\cdots\Delta_{d_{k-1}}\Delta_1f_k$, which is $d_k$-periodic. Suppose $f$ has the stated values. On $[1, 2W - 1]$, $\Delta_1f = -\delta_W$ (the point mass at $W$). Since $\Delta_d\delta_c = \delta_{c-d} - \delta_c$, on the window $[1, 2W - 1 - D]$ the function $g$ is a signed sum of point masses $\delta_{W - d_S}$, $S \subseteq \{1, \dots, k - 1\}$, $d_S = \sum_{j \in S}d_j$; the coefficient at $W$ itself comes only from $S = \emptyset$ (all $d_j \ge 1$) and is $\pm1 \ne 0$. So $g(W) \ne 0$ (also mod 2). On the other hand $g = 0$ on $[W + 1, 2W - 1 - D]$, an interval of $W - 1 - D \ge d_k$ consecutive integers; a $d_k$-periodic function vanishing on $d_k$ consecutive integers vanishes identically, so $g(W) = 0$. Contradiction. $\square$

Only the distinct periods count: pieces with the same vertical period are first summed into one periodic function. For periods $\le q$: $W = 1 + \sum_{t \le q}t = \tfrac12q(q + 1) + 1$. Computed (`lemmaQ_check.py`, exact rank over $\mathbb Q$ and over $\mathbb F_2$, period sets $\{1\}, \{2\}, \{3\}, \{2, 3\}, \{2, 4\}, \{3, 4\}, \{2, 3, 4\}, \{2, 3, 5\}, \{3, 5\}, \{4, 6\}, \{2, 3, 4, 5\}, \{5, 7\}, \{2, \dots, 6\}, \{3, \dots, 7\}$): the step pattern is unrepresentable at $W = 1 + \sum d$ in every case, and the true threshold is smaller (for $\{2, 3, 4, 5, 6\}$: impossible from $W = 7$ on, bound $21$; for $\{3, \dots, 7\}$: $W = 10$ over $\mathbb Q$, $12$ over $\mathbb F_2$, bound $26$). The lemma is not sharp; the exponent of $q$ in $W$ might be $1$ rather than $2$ (open, not needed).

## 2. The two lemmas with slack $W$

**Lemma 1$_W$ (proved).** In $M_q$ (or $M'$ with $W = 1 + \sum_{t \in T}t$), assume $Y \ge W^2$ so that $F(x) \ge \lfloor\sqrt Y\rfloor \ge W$ on the band. For every integer $x \in (z, A]$ some edge meets the closed vertical segment $\sigma_x = \{x\} \times [Y/x - W,\ Y/x + W]$.

*Proof.* Suppose no edge meets $\sigma_x$. Then $\sigma_x \cap \partial Q_i = \emptyset$ for every $i$ ($\partial Q_i$ lies in the union of the edges), and $\sigma_x$ is connected, so $\sigma_x \subseteq \operatorname{int}Q_i$ or $\sigma_x \cap \overline{Q_i} = \emptyset$. Let $I = \{i : \sigma_x \subseteq Q_i\}$. For every lattice point $(x, y) \in \sigma_x$ the identity reads
$$\mathbf 1_{R_Y}(x, y) = \sum_{i \in I}\varepsilon_i\,\mathbf 1[(x, y) \in \Lambda_i + v_i] =: f(y).$$
For fixed $x$, $y \mapsto \mathbf 1[(x, y) \in \Lambda_i + v_i]$ is periodic with period $t(\Lambda_i) \le q$; grouping the $i \in I$ by vertical period, $f$ is a sum of periodic functions with distinct periods in $T$. The lattice points of $\sigma_x$ include $y \in [F(x) - W + 1, F(x) + W]$ (as $F(x) \le Y/x < F(x) + 1$), on which $\mathbf 1_{R_Y}(x, y) = 1$ for $y \le F(x)$ (here $y \ge F(x) - W + 1 \ge 1$) and $0$ for $y > F(x)$. After the shift $y \mapsto y - F(x) + W$ this is the pattern of Lemma Q with $W \ge 1 + \sum_{t \in T}t$: impossible, exactly and mod 2. $\square$

The edge of Lemma 1$_W$ is vertical at abscissa $x$, or lies on a line $\ell$ with $|\ell(x) - Y/x| \le W$.

**Lemma 2$_W$ (proved; h105's Lemma 2 with slack $W$).** Let $Y > 4096W^2$, $\ell$ affine, $\varphi(t) = Y/t - \ell(t)$. The set $\{t \in (z, A] : |\varphi(t)| \le W\}$ lies in at most two intervals $I = [a, b]$, each with $b - a \le 8\sqrt W\,a^{3/2}/\sqrt Y$.

*Proof.* As in h105: $\varphi$ convex, $\varphi'' = 2Y/t^3$; $\{|\varphi| \le W\} = \{\varphi \le W\} \setminus \{\varphi < -W\}$ is at most two intervals on each of which $\varphi \ge -W$. On $I = [a, b]$ with midpoint $m$ and $\varphi'' \ge c$: $\varphi(a) + \varphi(b) \ge 2\varphi(m) + c(b - a)^2/4$, with $\varphi(a), \varphi(b) \le W$, $\varphi(m) \ge -W$, so $(b - a)^2 \le 16W/c$. If $b \le 2a$, $c = 2Y/b^3 \ge Y/(4a^3)$ gives $b - a \le 8\sqrt W a^{3/2}/\sqrt Y$. If $b > 2a$, apply this to $[a, 2a]$: $a \le 8\sqrt Wa^{3/2}/\sqrt Y$, i.e. $a \ge Y/(64W)$, impossible for $a \le \sqrt Y$ when $Y > 4096W^2$. $\square$

## 3. Proof of Theorem Q

By Lemma 1$_W$ every integer $x \in (z, A]$ lies in the support of some edge: the abscissa of a vertical edge, or the integers of $\{t : |\varphi(t)| \le W\}$ for the line of a non-vertical edge. Hence $\sum_xw(x) \le \sum_{\text{edges}}\sum_{x \in \mathrm{supp}}w(x)$. A vertical edge carries weight $\le 1$. A non-vertical edge has support in at most two intervals $[a, b]$ with at most $8\sqrt Wa^{3/2}/\sqrt Y + 1$ integers each, all of weight $\le w(a)$. If $a \ge Y^{1/3}$: $\sum_Iw \le (8\sqrt Wa^{3/2}/\sqrt Y + 1)\sqrt Y/a^{3/2} = 8\sqrt W + \sqrt Y/a^{3/2} \le 8\sqrt W + 1$. If $a < Y^{1/3}$: $w \le 1$ and the interval has fewer than $8\sqrt W + 1$ integers. So each edge carries at most $16\sqrt W + 2$, and $E \ge \sum_xw(x)/(16\sqrt W + 2)$. For $z = Y^{1/3}$, $\sum_xw(x) = (2 + o(1))Y^{1/3}$ (h105, section 3). $\square$

The mod-2 identity is used in exactly one place, Lemma 1$_W$, where Lemma Q holds over $\mathbb Z/2$ as well.

## 4. What became of the stretch mechanism of the brief (approach 1)

The brief proposed to charge edge-free *stretches* of columns through the residues $F(x) \bmod L$ in one class $x \bmod L$ ($L$ = lcm of the alive moduli). Carried out with the strip $|y - Y/t| \le 1$ over real $t$ (which closes gap (G1) of h155: an edge separating $b(x)$ from $b(x + 1)$ must cross the connected strip), the rule is: two columns $x \equiv x' \pmod L$ of one stretch cannot have $F(x) \equiv F(x') \pm 1 \pmod L$. Deterministic control of this needs the first differences $d_t = F(x_{t-1}) - F(x_t)$, $x_t = x_0 + Lt$, to realise a value $\equiv \pm1 \pmod L$; since $d_t \in \{\lfloor\delta_t\rfloor, \lceil\delta_t\rceil\}$ with $\delta_t \approx LY/x^2$ decreasing by $\sigma_t \asymp L^2Y/x^3$ per step, this is forced within $\asymp L/\sigma_t$ steps when $\sigma_t \le 1/3$ (three consecutive $\delta_t$ in a unit window around a target value force one $d_t$ equal to it, by counting the wraps of $\{Y/x_t\}$), and the better pairs $(t, t + j)$ with $j \asymp \sqrt{L/\sigma}$ give stretches of length $\asymp\sqrt L\,X^{3/2}/\sqrt Y$: the slack-$\sqrt L$ support of h107 again, constant of order $L$, not better than h155. Below $X \asymp LY^{1/3}$ (the "fast" regime $\sigma > 1/3$) no deterministic statement is available: the needed equidistribution of $\lfloor Y/x\rfloor \bmod L$ along progressions at $x \asymp Y^{1/3}$ is the behaviour of the lattice points at the critical scale of the hyperbola, where the second derivative of $Y/x$ is of order one and van der Corput gives nothing; this is the same place where the $Y^{1/3}$ hull vertices live. So the stretch route reproduces the order $L$ and cannot reach a polynomial in $q$. Lemma Q sidesteps it: it uses the identity on $2W$ lattice points of one column instead of on two points of many columns, and the period structure of the alive pieces instead of their common period.

## 5. Numerics

`bound_table.py` (band $z = Y^{1/3}$, exact $\sum_xw(x)$, hull edge counts $V^+$ from h105):

| $Y$ | $\sum_xw$ | $V^+$ | $q$ | $W_q$ | $L_q$ | Theorem Q | h155 Theorem 1 |
|---|---|---|---|---|---|---|---|
| $10^8$ | $727$ | $998$ | $1$ | $2$ | $1$ | $29.6$ | $40.4$ |
| $10^8$ | | | $3$ | $7$ | $6$ | $16.4$ | $14.2$ |
| $10^8$ | | | $5$ | $16$ | $60$ | $11.0$ | $3.0$ |
| $10^8$ | | | $7$ | $29$ | $420$ | $8.3$ | $0.6$ |
| $10^8$ | | | $10$ | $56$ | $2520$ | $6.0$ | $0.1$ |
| $10^{10}$ | $3676$ | $6068$ | $1$ | $2$ | $1$ | $149$ | $204$ |
| $10^{10}$ | | | $5$ | $16$ | $60$ | $56$ | $15$ |
| $10^{10}$ | | | $10$ | $56$ | $2520$ | $30$ | $0.6$ |
| $10^{12}$ | $18\,000$ | $33\,013$ | $1$ | $2$ | $1$ | $731$ | $1000$ |
| $10^{12}$ | | | $5$ | $16$ | $60$ | $273$ | $74$ |
| $10^{12}$ | | | $10$ | $56$ | $2520$ | $148$ | $3$ |

For $q = 1$ Theorem Q is slightly weaker than h105 ($W = 2$ against the two-point Lemma 1); from $q = 3$ on it is stronger than h155, and from $q = 5$ by a factor growing like $e^{q}/q$. Against the hull ($E \le V^+$), the ratio is $34$–$45$ at $q = 1$ and $\asymp q\ln Y$ in general; the logarithm and the constant are open as in h105.

## 6. Labels

| item | label |
|---|---|
| Lemma Q (sum of periodic functions with distinct periods $d_j$ is not the $W$-step for $W \ge 1 + \sum d_j$; over $\mathbb Z$ and $\mathbb Z/2$) | proved; checked by exact linear algebra on 14 period sets, true thresholds smaller |
| Lemma 1$_W$ (an edge through $\{x\} \times [Y/x - W, Y/x + W]$ at every column) | proved |
| Lemma 2$_W$ (two intervals of length $8\sqrt Wa^{3/2}/\sqrt Y$) | proved |
| Theorem Q, $E \ge \sum_xw/(16\sqrt{W_q} + 2) \ge Y^{1/3}/(8\sqrt{W_q} + 1)$, constant linear in $q$, every $Y > 4096W_q^2$ | proved |
| Theorem Q$'$ (vertical-period model, $W = 1 + \sum$ distinct vertical periods) | proved |
| Corollary ($q \le Y^{1/4}/6$ non-trivial; $q = Y^{\varepsilon}$ cannot beat $Y^{1/3 - \varepsilon}$) | proved |
| stretch mechanism: order $L$ at best, fast regime uncontrolled | derived (section 4), not needed |
| sharpness of Lemma Q in $q$ (threshold $\asymp q$ or $\asymp q^2$) | open |

**Consequence for the plan.** The $x^{1/3}$ wall for piecewise-linear lattice counting now holds for every $Y$ against congruence pieces of any mixed moduli up to $Y^{1/4}/6$, with a constant linear in the modulus bound: arithmetic (residue-class and character) tricks of polynomial size cannot bring the hull method below $Y^{1/3 - o(1)}$. What remains outside every lower bound: pieces bounded by curves other than lines, analytic (Voronoi) representations, and the uniform computation model with floor.
