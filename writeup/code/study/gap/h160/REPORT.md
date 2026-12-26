# gapH160: referee of h158 (Theorem Q: polynomial constant for the $Y^{1/3}$ lower bound with congruence pieces)

Loops 1013–1016, 04:17–04:22 UTC, 26 Dec 2026. Reviewed: `gap/h158/THEOREM.md` with its inputs `h105/THEOREM.md` (section 138), `h107/REPORT.md` (section 142), `h155/THEOREM.md` (section 190). Own code: `lemmaQ_ref.py` (+ `lemmaQ_ref.json`): Lemma Q by exact linear algebra over $\mathbb Q$ and $\mathbb F_2$ for all 370 sets of distinct periods with $\sum d_j \le 20$; `lemma2W_ref.py` (+ `lemma2W_ref.json`): Lemma 2$_W$ on 400 random lines per $(Y, W)$, $Y = 10^8, 10^{10}$, $W \in \{1, 2, 7, 16, 56, 200\}$.

## Verdicts

| item | verdict |
|---|---|
| 1. Lemma Q (sum of periodic functions with distinct periods, $W \ge 1 + \sum d_j$) | **holds**, exactly and mod 2; proof correct; 0 failures on 370 period sets; true thresholds at most $2/3$ of $W_0$ |
| 2. Lemma 1$_W$ (an edge meets $\{x\} \times [Y/x - W, Y/x + W]$ in every band column) | **holds**; cost convention of h105 (a point or segment piece costs $k_i = 1$) makes degenerate pieces edges |
| 3. Lemma 2$_W$ (two intervals, length $8\sqrt W a^{3/2}/\sqrt Y$) | **holds**; never more than two intervals, measured length $\le 0.46$ of the bound; the case $b > 2a$ needs only $Y > 1024W^2$ |
| 4. Weight per edge $16\sqrt W + 2$, $E \ge \sum w/(16\sqrt W + 2) \ge Y^{1/3}/(8\sqrt{W_q} + 1)$, $5.7q + 7$ | **holds** |
| 5. Range of validity | **holds after fix**: the stated $q < Y^{1/4}/6$ comes from $Y > 4096W_q^2$ (Lemma 2$_W$, case $b > 2a$), not from the size of the bound; with the sharper $1024W^2$ it is $q < Y^{1/4}/4$; the bound itself stays $\ge 1$ up to $q \approx Y^{1/3}/5.7$, so Lemma 2$_W$'s Taylor range is the binding constraint |
| 6. Theorem Q$'$ (vertical-period model, $x$-congruences free) | **holds** |
| 7. Comparison with h155 and h107; labels | **holds**; one label to add (sharpness data below) |

**Overall: Theorem Q holds as stated**, exactly and mod 2, every $Y > 4096W_q^2$, with the constant linear in $q$. No statement is wrong. Two small fixes (items 5 and the sharpness remark) and one wording point.

## 1. Lemma Q

Reproved. $\Delta_1$ first turns the step into $-\delta_W$ on $[1, 2W - 1]$ (values $0$ on $[1, W - 1]$, $-1$ at $W$, $0$ on $[W + 1, 2W - 1]$). Each $\Delta_{d_j}$ maps $\delta_c \mapsto \delta_{c - d_j} - \delta_c$ and shortens the known window on the right by $d_j$. After $\Delta_{d_1} \cdots \Delta_{d_{k-1}}$ the function $g$ is $d_k$-periodic (it equals the same operator applied to $f_k$ alone), known on $[1, 2W - 1 - D]$, $D = \sum_{j < k}d_j$, and there equals $\pm\sum_S(\pm)\delta_{W - d_S}$ over subsets $S$ of $\{1, \dots, k - 1\}$. The brief's worry (coinciding subset sums cancelling the spike) is harmless: cancellation can only happen among the masses at $W - d_S$ with $S \ne \emptyset$, all strictly left of $W$ since every $d_j \ge 1$; the mass at $W$ comes from $S = \emptyset$ alone and is $\pm1$, also mod 2. On $[W + 1, 2W - 1 - D]$ all masses are absent, so $g = 0$ on $W - 1 - D \ge d_k$ consecutive integers, hence everywhere, against $g(W) = \pm1$. Correct over $\mathbb Z$ and over $\mathbb Z/2$. The left end is fine too: $W - d_S \ge W - D \ge d_k + 1 \ge 2$.

Grouping: the application sums the alive pieces with the same vertical period into one function; the periods used are the vertical periods $t(\Lambda_i) \mid m_i \le q$ (period, not necessarily minimal period: the lemma only needs $\Delta_{d_j}f_j = 0$), so $\sum_{t \in T}t \le q(q + 1)/2 = W_q - 1$. Fine.

Computed (`lemmaQ_ref.py`, $\sum d_j \le 20$, 370 sets, both fields, $W$ from $1$ to $W_0 + 2$): the step is unrepresentable at $W_0 = 1 + \sum d_j$ in every case; representability is monotone in $W$ (never representable again after the first impossible $W$); the first impossible $W$ is at most $\tfrac23W_0$. Named cases: $\{1, 2, 3\}$: impossible from $W = 3$ ($\mathbb Q$), $4$ ($\mathbb F_2$), bound $7$; $\{2, 3, 4, 5, 6\}$: $7$, bound $21$ (h158's figures reproduced); $\{5, 6, 7\}$: $9$ over $\mathbb Q$, $12$ over $\mathbb F_2$, bound $19$; single period $d$: $\lfloor d/2\rfloor + 1$.

**Sharpness data (new, computed).** For the natural sets $\{1, \dots, q\}$ the true threshold is $2, 3, 4, 6$ at $q = 2, 3, 4, 5$ (both fields), against $W_0 = 4, 7, 11, 16$: the threshold grows like $q$, not $q^2$. If a lemma with $W \asymp q$ holds in general (open; the $\mathbb F_2$ thresholds can exceed the $\mathbb Q$ ones, e.g. $\{5, 6, 7\}$, so the two fields need separate treatment), the constant of Theorem Q would improve from $\asymp q$ to $\asymp\sqrt q$, which is h107's measured growth for the natural coset constructions. Suggest adding this as the sharpness remark in h158 section 1 and the status table.

## 2. Lemma 1$_W$

Reproved. If no edge meets the closed segment $\sigma_x$, then $\sigma_x \cap \partial Q_i = \emptyset$ for every $i$, and as $\sigma_x$ is connected it lies in $\operatorname{int}Q_i$ or in $\mathbb R^2 \setminus \overline{Q_i}$ (wording in h158: "$\sigma_x \cap \overline{Q_i} = \emptyset$": the same thing; a boundary point of $Q_i$ on $\sigma_x$ would be a point of an edge). Degenerate pieces: in h105's model a segment or point piece has $k_i = 1$ and its boundary is itself, so a point piece on $\sigma_x$ is "an edge meeting $\sigma_x$" and is charged weight $\le 1$ as a vertical edge; h158 uses the same convention (it refers to h105's definition), so point pieces are not free. The lattice points of $\sigma_x$ include $y \in [F(x) - W + 1, F(x) + W]$: $W$ values $\le F(x)$ (all $\ge 1$ since $F(x) \ge \lfloor\sqrt Y\rfloor \ge W$ for $Y \ge W^2$, implied by $Y > 4096W^2$) and $W$ values $> F(x)$. On them the identity gives the $W$-step as a sum of the alive pieces' coset indicators, each $t(\Lambda_i)$-periodic in $y$ because $(0, t(\Lambda_i)) \in \Lambda_i$. Lemma Q applies with $W = W_q$. Correct, exact and mod 2.

## 3. Lemma 2$_W$

Reproved: $\varphi$ convex, $\{|\varphi| \le W\} = \{\varphi \le W\} \setminus \{\varphi < -W\}$ is at most two intervals with $\varphi \ge -W$ on each; Taylor at the midpoint with $\varphi'' \ge c$: $\varphi(a) + \varphi(b) \ge 2\varphi(m) + c(b - a)^2/4$, so $2W + 2W \ge c(b - a)^2/4$, $(b - a)^2 \le 16W/c$; for $b \le 2a$, $c = 2Y/b^3 \ge Y/(4a^3)$ gives $b - a \le 8\sqrt W a^{3/2}/\sqrt Y$. Case $b > 2a$: $[a, 2a] \subseteq I \subseteq (z, A]$ forces $a \le \sqrt Y/2$ and $a \le 8\sqrt Wa^{3/2}/\sqrt Y$, i.e. $a \ge Y/(64W)$; impossible when $Y/(64W) > \sqrt Y/2$, i.e. $Y > 1024W^2$. So $4096W^2$ is sufficient but not needed (fix for item 5). Computed: 400 random lines per cell (tangents with offsets in $[-W, W]$ and slope perturbations), never more than two intervals, maximal length $0.354$–$0.46$ of the bound (the sharp tangency constant $2\sqrt2/8 = 0.354$ at small $W$; the growth with $W$ at $Y = 10^8$ is the finite-$Y$ effect of $W$ approaching $\sqrt Y/32$).

## 4. Weights and the constant

Two intervals per edge, each with at most $8\sqrt Wa^{3/2}/\sqrt Y + 1$ integers of weight $\le w(a)$: for $a \ge Y^{1/3}$ the sum is $\le 8\sqrt W + \sqrt Y/a^{3/2} \le 8\sqrt W + 1$; for $a < Y^{1/3}$ the interval has fewer than $8\sqrt W + 1$ integers of weight $\le 1$. Vertical edge: $\le 1$. Per edge $\le 16\sqrt W + 2$. With $\sum_xw(x) = (2 + o(1))Y^{1/3}$ at $z = Y^{1/3}$: $E \ge Y^{1/3}/(8\sqrt{W_q} + 1)$, and $8\sqrt{q(q + 1)/2 + 1} + 1 \le 4\sqrt2(q + 1) + 1 = 5.66q + 6.66$. Holds.

## 5. Range

The claim "non-trivial up to $q = Y^{1/4}/6$" is the range where the proof's hypothesis $Y > 4096W_q^2$ holds ($W_q \approx q^2/2$ gives $q < (Y/1024)^{1/4} = Y^{1/4}/5.66$); with $1024W^2$ it becomes $q < Y^{1/4}/4$. The bound is $\ge 1$ up to $q \approx Y^{1/3}/5.7$, so the binding constraint is Lemma 2$_W$'s Taylor range, not the size of the bound. Replace "non-trivial for $q < Y^{1/4}/6$ (keeps $Y > 4096W^2$)" by "proved for $q < Y^{1/4}/4$ (the range of Lemma 2$_W$); the bound itself is $\ge 1$ up to $q \approx Y^{1/3}/5.7$".

## 6. Theorem Q$'$

A coset with vertical period $1$ contributes a function constant in $y$ along the column; Lemma Q with the period set $\{1\}$ alone gives $W = 2$, constant $16\sqrt2 + 2$ (slightly weaker than h105's $18$, as h158 says). Thin lattices $\langle(1, s), (0, m)\rangle$ have vertical period $m$ and are covered. Holds.

## 7. Comparison, labels, fixes

Against h155 (section 190): same model, constant $16\sqrt{W_q} + 2$ linear in $q$ against $16\sqrt L + 2L$ exponential in $q$; the table in h158 section 5 is consistent with the formulas (checked $q = 5$, $Y = 10^{10}$: $3676/(16\sqrt{16} + 2) = 55.7$). Against h107: its measured $\sqrt q$ growth for the natural coset constructions is the shape the sharpness data of section 1 above point to.

Fixes for h158: (a) item 5 wording and the constant $1024$; (b) add the sharpness data ($\{1..q\}$ thresholds $2, 3, 4, 6$, linear in $q$; $\mathbb F_2$ thresholds can exceed $\mathbb Q$ ones) to the open item; (c) state explicitly that degenerate pieces cost $1$ (h105's convention), since Lemma 1$_W$ relies on it. Labels in h158 are right: Theorem Q proved, Lemma Q proved and checked, sharpness open.

Not in scope, noted: the logarithm $\ln(A/z)$ between the hull and every bound of this family remains open, as in h105.
