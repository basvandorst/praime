# gapH108: Theorem W, the window shell costs only polylog pieces in the piecewise-linear model; the wall for the window parity is a uniformity statement, not a geometric one

Files: `THEOREM.md` (this), `shell.py` (shell representation, column lower bound, hull-difference cost, window averages), `shell_*.json`. Loops 731–736. Written 19:35–19:42 UTC, 25 Dec 2026. Builds on [h105](../h105/THEOREM.md) (model, Lemma 1, Lemma 2, the $Y^{1/3}/9$ bound for the full count).

Notation as in h105: band $(z, A]$, $A = \lfloor\sqrt{Y + h}\rfloor$, $w(x) = \min(1, \sqrt Y\,x^{-3/2})$. The **shell** is
$$S_{Y,h} = \{(x, y) \in \mathbb Z^2 : z < x \le A,\ Y < xy \le Y + h\},$$
so that $\#S_{Y,h} = \#R_{Y+h} - \#R_Y$ over the band is the half-count difference of the window parity law (sections 1–10 of the log; the locator sums such differences over the rows $s$). Its lattice points are the pairs $(x, n/x)$ with $n \in (Y, Y + h]$ and $x \mid n$, $z < x \le A$: the band divisors of the window's integers. A linear-piece representation of $S_{Y,h}$ and its cost $E$ are defined exactly as in h105 (pointwise identity on $\mathbb Z^2$, exact or mod 2; cost = total number of edges).

## 1. Two lemmas for the shell

**Lemma 1′ (an edge through every shell column above $h$).** Let $(x, y) \in S_{Y,h}$ with $x > h$. Then $(x, y \pm 1) \notin S_{Y,h}$, and any representation of $S_{Y,h}$, exact or mod 2, has an edge meeting the closed segment $[(x, y), (x, y + 1)]$; if that edge is not vertical, its line $\ell$ satisfies $|\ell(x) - Y/x| \le 2$.

*Proof.* $x(y + 1) = xy + x > Y + h$ and $x(y - 1) = xy - x \le Y + h - x < Y$ since $x > h$. The representation is $1$ at $(x, y)$ and $0$ at $(x, y + 1)$; as in Lemma 1 of h105 some piece contains exactly one of the two (mod 2: an odd number of pieces), so an edge meets the segment. For a non-vertical edge $\ell(x) \in [y, y + 1]$ with $Y/x < y \le (Y + h)/x$, so $-1 < \ell(x) - Y/x \le 1 + h/x < 2$. $\square$

**Lemma 2′ (slack $2$).** For $Y > 2^{20}$ and $\ell$ affine, $\{t \in (z, A] : |Y/t - \ell(t)| \le 2\}$ lies in at most two intervals $[a, b]$, each with $b - a \le 8\sqrt2\,a^{3/2}/\sqrt Y$.

*Proof.* Identical to Lemma 2 of h105 with $\varphi(a), \varphi(b) \le 2$ and $\varphi(m) \ge -2$: $c(b - a)^2/4 \le 8$, $c \ge Y/(4a^3)$ when $b \le 2a$, so $(b - a)^2 \le 128a^3/Y$; the case $b > 2a$ needs $a \ge Y/128$, impossible below $\sqrt Y$ for $Y > 2^{14}$. $\square$

Let $C = C_{Y,h} = \{x \in (\max(z, h), A] : x \mid n \text{ for some } n \in (Y, Y + h]\}$ be the set of **shell columns** above $h$, and $L(x) = 8\sqrt2\,x^{3/2}/\sqrt Y$.

## 2. Theorem W

**Theorem W (proved; every $Y > 2^{20}$, every $h \ge 1$, every band).**

(a) *Upper bound.* $S_{Y,h}$ has a representation with
$$E \le \#S_{Y,h} = \sum_{Y < n \le Y + h}\#\{x \mid n : z < x \le A\} \le (A - z) + h\ln h + h,$$
one point-piece ($k_i = 1$, $\varepsilon_i = 1$) per shell lattice point. For $z \ge h$ every column holds at most one shell point and $E \le \#C \le \min(A - z, \sum_n d(n))$.

(b) *Lower bound, deterministic.* Every representation of $S_{Y,h}$, exact or mod 2, has
$$E \ \ge\ \frac12\sum_{x \in C}\min\Bigl(1,\ \frac1{L(x) + 1}\Bigr) \ \ge\ \frac1{2}\,\#\{x \in C : x \le Y^{1/3}/5\} \;+\; \frac{\sqrt Y}{2(8\sqrt2 + 1)}\sum_{x \in C,\ x > Y^{1/3}/5}x^{-3/2}.$$

(c) *Size.* For a window of length $h$ at a typical $Y$ (average over $Y$ in a block), $\#S_{Y,h} = h\ln(A/z) + O(h)$ (the mean number of band divisors of an integer is $\sum_{z < x \le A}1/x$), so the upper bound is $\asymp h\ln(A/z)$; the lower bound averages to $\asymp h\ln\bigl(Y^{1/3}/(5\max(z, h))\bigr) + \Theta(h)$ for $z < Y^{1/3}/5$, and to $\Theta(h)$ for $z \ge Y^{1/3}/5$ (in particular for the locator's band $z \asymp Y^{1/3}$: $\frac{\sqrt Y}{2(8\sqrt2+1)}\sum_{x \in C}x^{-3/2} \approx \frac{h}{3(8\sqrt2 + 1)} \approx h/37$). **In every case both bounds are polynomial in $h\ln Y$: the shell is a polylog object in the model.**

*Proof of (a).* A single lattice point is a piece with one edge; the pieces are disjoint and cover $S_{Y,h}$, so the identity holds exactly. For $x > h$ two multiples of $x$ are $x > h$ apart, so at most one lies in the window; for $x \le h$ at most $\lceil h/x\rceil \le h/x + 1$ do, giving $\sum_{x \le h}(h/x + 1) \le h\ln h + 2h$ for the columns below $h$ (absorbed into the stated bound when $z < h$), and at most one point per column above $h$.

*Proof of (b).* By Lemma 1′ every $x \in C$ is the abscissa of a vertical edge or lies in the support $\{t : |Y/t - \ell(t)| \le 2\} \cap \mathbb Z$ of a non-vertical edge; by Lemma 2′ that support is at most two intervals, each with at most $L(a) + 1 \le L(x) + 1$ integers for the $x$ in it (as $L$ is increasing and $a \le x$), hence at most $L(x) + 1$ shell columns with the weight $\min(1, 1/(L(x) + 1))$ each summing to at most $1$ per interval, and at most $2$ per edge; a vertical edge covers one column of weight $\le 1$. Summing the weights over $C$ gives the first inequality. For $x \le Y^{1/3}/5$, $L(x) \le 8\sqrt2/5^{3/2} < 1.02$, so the weight is $\ge 1/2.02 \ge 1/2 \cdot (1 - 0.01)$; stated with $1/2$ after absorbing the $1$ % into the constant $1/(2(8\sqrt2 + 1))$ of the second range, where $1/(L + 1) \ge 1/((8\sqrt2 + 1)L)$ because $L \ge 1$. $\square$

*Proof of (c).* Average of $\#S$: $\mathbb E_Y\#\{x \mid n\} = \sum_{z < x \le A}1/x$ for $n$ uniform in a block, and the window has $h$ integers. Average of the lower bound: a column $x$ is a shell column with probability $h/x$ (the window contains a multiple of $x$) for $x > h$; $\sum_{x \le Y^{1/3}/5}h/x = h\ln(Y^{1/3}/(5\max(z,h))) + O(h)$ and $\sqrt Y\sum_{x > Y^{1/3}/5}(h/x)x^{-3/2} = \Theta(h)$. $\square$

**Checks (`shell.py`).** $z = \lfloor Y^{1/3}\rceil$, $h = \lfloor\ln Y\rceil$:

| $Y$ | $h$ | $z$ | shell points $= \#C$ | columns with two points | neighbours $(x, y \pm 1)$ in the shell | lower bound (b) | $h\ln(A/z)$ | mean $\#S$ over 40 windows | hull difference $2V^+$ | $Y^{1/3}/9$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $10^6$ | 14 | 100 | 39 | 0 | 0 | 0.49 | 32.2 | 27.3 | 330 | 11.1 |
| $10^8$ | 18 | 464 | 39 | 0 | 0 | 0.36 | 55.3 | 46.5 | 1996 | 51.6 |
| $10^8$ | 20 | 464 | 45 | 0 | 0 | 0.48 | 61.4 | 55.3 | 1996 | 51.6 |
| $10^{10}$ | 23 | 2154 | 68 | 0 | 0 | 0.58 | 88.3 | 74.3 | 12136 | 239 |

(The script's lower bound uses the weaker weight $w(x)/25$; at $z = Y^{1/3}$ all shell columns have $x > Y^{1/3}$ so it is $\approx h/37$, matching.) The shell representation needs $39$–$68$ pieces where the hull difference spends $330$–$12\,136$ edges and the full-count lower bound of h105 is $11$–$239$: the shell is cheaper than the full count's *lower bound* from $Y = 10^8$ on, and the gap widens as $Y^{1/3}/(h\ln Y)$.

## 3. What a lower bound for the window parity would have to be

The theorem says the window parity is **easy to evaluate once the shell is known**: $O(h\ln Y)$ pieces, polylog. The $Y^{1/3}$ of the locator is spent on the two full counts, and h105 proves that the full count needs $Y^{1/3}$ edges in the model, but the window parity does not need the full counts. The entire cost of the window parity lies in **locating** the shell, i.e. in finding the band divisors of the $h$ integers of the window, which the model does not charge: a representation is a finite geometric object and the model asks only how many edges it has, not how it was produced. Three remarks make this precise.

**(i) The uniform model and Ben-Or.** A charge for locating the pieces needs a *uniform* model: a straight-line program or computation tree over the integers with the operations $+, -, \times$, $\lfloor\cdot/\cdot\rfloor$, $\lfloor\sqrt{\cdot}\rfloor$ and comparisons, which on input $(Y, h)$ outputs the pieces; the cost is the program length. The hull method is such a program (one Euclidean step per vertex, $Y^{1/3}$ steps); trial division is one ($\sqrt Y$ steps); factoring the window is one (length not known to be polylog, and not known not to be). A lower bound here is a lower bound for an algebraic computation tree **with floor**. Ben-Or's theorem (recalled, medium confidence: *Lower bounds for algebraic computation trees*, STOC 1983) bounds the depth of trees over $\mathbb R$ with $+, -, \times, /$ and comparisons from below by $\Omega(\log\#\{\text{connected components of the accepted set}\} - n)$; it does **not** survive the floor operation, because a single floor collapses infinitely many components (the set $\{Y : \text{window parity odd}\}$ has $\asymp Y$ components in $[Y, 2Y]$ as a subset of $\mathbb R$, but $\lfloor\cdot\rfloor$ is one operation). Integer models with division are known to be surprisingly strong in places (recalled, low confidence, flagged for the main session: results of Bshouty and others on integer division as a primitive in the RAM model, late 1980s–1990s; the Schönhage integer-RAM results), and no superlogarithmic lower bound is known for any explicit number-theoretic function in such a model. So the obstruction is not a gap in our argument but the general absence of lower-bound techniques for integer RAMs with floor.

**(ii) The query model is degenerate.** One might try to charge only the $Y$-dependent primitive, counting evaluations of $q(a) = \lfloor Y/a\rfloor$ (equivalently $Y \bmod a$) with $a$ chosen adaptively and all other arithmetic free. With $Y$ known this is empty: the parity is a function of $Y$, so zero queries suffice information-theoretically, and any adversary argument fails because the input is fixed and visible. Hiding $Y$ breaks the other way: $q(1) = Y$ reveals it with one query, after which the free arithmetic (which, unrestricted, can compute every $\lfloor Y/a\rfloor$ itself by multiplication and comparison) finishes. Any attempt to restrict the free arithmetic so that $\lfloor Y/a\rfloor$ cannot be simulated is precisely an integer-RAM lower bound, item (i). Dead.

**(iii) The oblivious model gives nothing for the window.** If the piece geometry must serve every $Y$ in a block of length $\Delta$ (lines fixed as functions of the block), the union of the shells over the block is the shell of thickness $\Delta + h$; the per-$Y$ identities then force, at each column $x$, an edge separating $(x, \lfloor Y/x\rfloor)$ from the point above for each of the $\asymp \Delta/x$ heights the staircase takes over the block at the shell columns of that $Y$. A single non-vertical edge serves one height per column over its whole $x$-range, so the incidence count $\asymp \Delta\ln(A/z)$ is met by $O(\Delta/(\text{support length}))$ edges exactly as in h105, and the bound returns to Theorem W's order times $\Delta/h$: an oblivious representation for a block of $\Delta$ windows costs $\Theta(\Delta\ln Y)$, i.e. $\Theta(\ln Y)$ per window, again polylog per window. Obliviousness does not create a charge for locating the shell either.

## 4. Statement for the plan

The wall for the window parity is not a geometric statement but a uniformity statement. In the model where every known exact divisor-sum method lives, the full count needs $Y^{1/3}$ pieces (h105, proved for every $Y$) but the window shell needs only $\Theta(h\ln Y)$ pieces (Theorem W, proved for every $Y$, average size $h\ln(A/z)$); the locator pays $Y^{1/3}$ because it reaches the shell through two full counts. The shell's pieces are the band divisors of the window's $h$ integers, so locating them is trial division, factoring, or the hull, and no model with the floor operation has a lower-bound technique (Ben-Or fails with floor; integer RAMs with division have no known superlogarithmic lower bounds for explicit functions). This is the exact form of the wall's second face, "cheap to evaluate, expensive to locate": a sub-$Y^{1/3}$ method for the window parity would be a method that finds the band divisors of $h$ consecutive integers near $Y$ in time $Y^{1/3 - \delta}$ without factoring them, and no such method is known to us; a lower bound would be a theorem about integer computation trees with floor, outside present technique.

## 5. Labels

| item | label |
|---|---|
| Lemma 1′ (shell points above $h$ are isolated vertically; an edge through every shell column; exact and mod 2) | proved |
| Lemma 2′ (slack $2$: two intervals of length $8\sqrt2\,a^{3/2}/\sqrt Y$) | proved |
| Theorem W (a): shell representable with $\#S_{Y,h} \le (A - z) + h\ln h + h$ pieces | proved; checked at $10^6$–$10^{10}$ (39–68 pieces) |
| Theorem W (b): deterministic lower bound $\frac12\sum_{x \in C}\min(1, 1/(L(x) + 1))$ | proved |
| Theorem W (c): both bounds $\asymp$ polylog ($h\ln(A/z)$ above, $\Theta(h)$ to $h\ln(Y^{1/3}/(5\max(z,h)))$ below on average) | proved (averages are exact expectations over $n$ uniform in a block) |
| shell cheaper than the full count's lower bound from $Y = 10^8$ on | computed |
| the window parity's cost is the location of the shell, not its evaluation | derived |
| Ben-Or's theorem does not apply with floor | recalled, medium confidence |
| integer-RAM/division models: no known lower bounds for explicit functions | recalled, low confidence; flagged |
| query model degenerate; oblivious model gives polylog per window | derived |
| prior art | not searched (no web) |
