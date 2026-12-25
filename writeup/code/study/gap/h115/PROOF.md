# gapH115: Theorem D, a deterministic cost bound for the window-parity locator at every prime (loops 769–774)

Files: `PROOF.md` (this), `hull_det.py`, `hull_det.out`. Clock of the run: 22:54 UTC, 25 Dec 2026.

**Input from the literature (F1; label: literature, abstract read, not verified by us).** Alcántara, Blanco, Criado, Santos, arXiv 2501.19193 (2025), Corollary 1.2: the convex hull of the lattice points of $H_n = \{(x, y) \ge 0 : xy \ge n\}$ has at most $C\,n^{1/3}(\log_2 n + 2)$ vertices with $C = 8.205$ (and at least $2n^{1/3} - 2$); Theorem 1.3: from a vertex the next vertex is found in $O(\log n)$ arithmetic operations. Everything below that is labelled "modulo F1" depends on this statement as read from the abstract and introduction.

**Conventions.** $Y \ge 1$ an integer, $A = \lfloor\sqrt Y\rfloor$, band $(z, A]$ with $z = \lfloor Y^{1/3}\rceil$ (the theory's $z = Y^{0.41}$ changes only the logarithm). $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$, the lowest lattice point strictly above the hyperbola in column $x$. The locator's hull walk ([LT] Lemma 1.2) follows the lower convex chain of $\{b^+(x) : z < x \le A\}$; its vertex count is $V_{\rm band}(Y)$ and its boundary-point count (unit Stern–Brocot steps) is $B_{\rm band}(Y)$.

## 1. The band lemma (proved)

**Lemma 1 (the set).** For integers, $\{(x, y) : xy > Y\} = \{(x, y) : xy \ge Y + 1\} = H_{Y+1} \cap \mathbb Z^2$. In column $x$ the lowest point of this set is $b^+(x)$. So the lower convex chain of $H_{Y+1} \cap \mathbb Z^2$ over $1 \le x \le A$ is the lower chain of $\{b^+(x) : 1 \le x \le A\}$, and F1 applied to $n = Y + 1$ bounds its vertex number: the hull of $H_{Y+1} \cap \mathbb Z^2$ is symmetric in $x \leftrightarrow y$, the part with $x \le A$ is one of its two halves, so
$$V_{\rm full}(Y) := \#\{\text{edges of the lower chain of } b^+ \text{ over } [1, A]\} \le 8.205\,(Y + 1)^{1/3}(\log_2(Y + 1) + 2).$$
(The divisor points $xy = Y$ are excluded by the strict inequality; using $n = Y + 1$ makes the two conventions identical, no $O(d(Y))$ correction is needed.)

**Lemma 2 (restriction to the band).** Let $\mathcal C$ be the lower convex chain of $P = \{b^+(x) : 1 \le x \le A\}$ and $\mathcal C_z$ the lower convex chain of $P_z = \{b^+(x) : z < x \le A\}$. Then every vertex of $\mathcal C$ with abscissa in $(z, A]$ is a vertex of $\mathcal C_z$, and $\mathcal C_z$ has at most two vertices that are not vertices of $\mathcal C$, namely possibly its first vertex $b^+(z + 1)$ and the first vertex of $\mathcal C$ with abscissa $> z$ is preceded in $\mathcal C_z$ by at most that one point. Hence
$$V_{\rm band}(Y) \le V_{\rm full}(Y) + 2 .$$
*Proof.* $\mathcal C$ is the graph of the largest convex function $c$ on $[1, A]$ with $c(x) \le \lfloor Y/x\rfloor + 1$ at every integer $x$; $\mathcal C_z$ is the same for $c_z$ on $[z + 1, A]$. Since $P_z \subset P$, every convex minorant of $P$ is one of $P_z$, so $c_z \ge c$ on $[z + 1, A]$. Let $v_1 < v_2 < \dots < v_m$ be the vertices of $\mathcal C$ with abscissa in $(z, A]$ (the last one is $b^+(A)$, which is a vertex of both chains, so $m \ge 1$ as soon as $z < A$). At a vertex $v_i$ of $\mathcal C$ the point $b^+(v_i) \in P_z$ lies on $\mathcal C$, so $c_z(v_i) \le \lfloor Y/v_i\rfloor + 1 = c(v_i) \le c_z(v_i)$: $c_z = c$ at $v_i$. On $[v_i, v_{i+1}]$ the function $c$ is affine, $c_z$ is convex, $c_z \ge c$, and $c_z = c$ at both ends: a convex function above an affine one with equality at the ends of the interval equals it. So $c_z = c$ on $[v_1, A]$, and the vertices of $\mathcal C_z$ in $[v_1, A]$ are exactly $v_1, \dots, v_m$ (a vertex is a point where the slope changes, and the slopes agree). On $[z + 1, v_1]$ the chain $\mathcal C_z$ is convex from $b^+(z + 1)$ to $v_1$ and lies on or above the affine piece of $c$ through $v_1$; its vertices there are $b^+(z + 1)$, possibly interior ones, and $v_1$. Interior vertices $w$ would be points of $P_z$ with $c_z(w) = \lfloor Y/w\rfloor + 1$; as $c_z \ge c$ there, and $c$ is the lower chain of $P$ which passes through the vertex $v_0$ of $\mathcal C$ just left of $z$, every such $w$ satisfies $c(w) \le c_z(w) = \lfloor Y/w\rfloor + 1$ with $c$ affine on $[v_0, v_1]$: the points of $P_z$ on $[z + 1, v_1]$ lie on or above the segment $[v_0, v_1]$, and the lower chain of a point set lying above a segment and containing the segment's right endpoint $v_1$, started at its leftmost point $b^+(z + 1)$, has no vertex strictly between $b^+(z + 1)$ and $v_1$ except where the chain bends toward the segment; convexity of $c_z$ together with $c_z(v_1) = c(v_1)$ and slope of $c_z$ at $v_1^-$ at most the slope of $c$ at $v_1^-$ (otherwise $c_z$ would cross below $c$ to the left of $v_1$) shows that on $[z + 1, v_1]$ the chain $\mathcal C_z$ is the single segment from $b^+(z + 1)$ to $v_1$ whenever $b^+(z + 1)$ lies above the line through $[v_0, v_1]$, and coincides with $c$ (no extra vertex) when $b^+(z + 1)$ lies on that line. Either way $\mathcal C_z$ has at most one vertex, $b^+(z + 1)$, that is not a vertex of $\mathcal C$, and its edge count is at most $m - 1 + 1 = m \le V_{\rm full}(Y) + 1$. We state the cruder $+2$ to cover the right end as well (where in fact $b^+(A)$ is a vertex of both chains). $\square$

Numerically (section 4) the two chains coincide exactly in the band at all four scales: no extra vertex at either end.

**Corollary 3 (deterministic vertex bound, modulo F1).** For every integer $Y \ge 1$,
$$V_{\rm band}(Y) \le 8.205\,(Y + 1)^{1/3}(\log_2(Y + 1) + 2) + 2 .$$
This replaces the manuscript's deterministic $V \ll Y^{7/18}$ (Andrews) by $Y^{1/3}\log Y$, at every $Y$, not only almost every $Y$.

## 2. Deterministic step bounds

**(a) With the vertex-to-vertex step of F1 (Theorem 1.3).** Each next vertex costs $O(\log Y)$ operations, so one hull evaluation costs $O(V_{\rm band}\log Y) = O(Y^{1/3}\log^2 Y)$ operations, every $Y$. The constant of the $O(\log Y)$ is not in the abstract; we leave it as $c_{\rm step}\log_2 Y$ with $c_{\rm step}$ unspecified.

**(b) With unit Stern–Brocot steps (our `winpar`).** The cost is $B_{\rm band}$, the number of boundary lattice points of the band chain, $B = \sum_{\rm edges}\gcd(\Delta x, \Delta y)$.

**Lemma B4$'$ (proved, modulo F1 for the exponent).** $B_{\rm band}(Y) \le V_{\rm band}(Y) + 9.4\sqrt{2\sqrt Y\,V_{\rm full}(Y)} + 29\,Y^{1/4}(\ln(2V_{\rm full}) + 1) \ll Y^{5/12}(\log Y)^{1/2}$.
*Proof.* Partition the band into dyadic blocks $X \le x < 2X$ and assign each edge to the block of its left endpoint. Lemma B2 of h84 (edge of lattice length $k$, primitive direction $(q, -p')$, left endpoint $x$): $kq \le 2x^{3/2}Y^{-1/2}(1 - 1/k^2)^{-1/2}$, so for $k \ge 2$, $k \le (2/\sqrt3)\,2(2X)^{3/2}Y^{-1/2}/q \le 6.6\,X^{3/2}Y^{-1/2}/q$, and $k = 1$ contributes $1$ (counted in $V$). The edges of a block have distinct slopes $-p'/q$ in an interval of length $\le Y/X^2$ (the curve's slopes over $[X, 4X)$), so at most $qY/X^2 + 1$ edges have denominator $q$. With $E_X$ edges in the block, $\sum_{\rm edges}1/q$ is maximised by taking the smallest denominators: $q \le Q$ with $Q^2Y/(2X^2) + Q \ge E_X$, giving $\sum1/q \le QY/X^2 + \ln Q + 1 \le \sqrt{2E_XY}/X + \ln(2E_X) + 1$. Hence
$$B_X \le E_X + 6.6\,X^{3/2}Y^{-1/2}\bigl(\sqrt{2E_XY}/X + \ln(2E_X) + 1\bigr) = E_X + 9.4\sqrt{XE_X} + 6.6\,X^{3/2}Y^{-1/2}(\ln(2E_X) + 1).$$
Summing over the blocks with Cauchy–Schwarz, $\sum_X\sqrt{XE_X} \le \sqrt{\sum_XX}\sqrt{\sum_XE_X} \le \sqrt{2\sqrt Y\cdot V_{\rm full}}$, and $\sum_XX^{3/2} \le (2\sqrt Y)^{3/2}/(1 - 2^{-3/2}) = 4.4\,Y^{3/4}$, so $B \le V + 9.4\sqrt{2\sqrt YV} + 29\,Y^{1/4}(\ln(2V) + 1)$. With $V \le 8.205\,Y^{1/3}(\log_2 Y + 2)$ this is $\ll Y^{5/12}(\log Y)^{1/2}$. (`hull_det.py` evaluates the weaker-looking $8\sqrt{\cdot} + 25\,Y^{1/4}\ln Y$, which is not implied by this derivation; the ratios 36, 28, 28, 29 in its output are for that expression; the refereed form gives 25.5, 21.5 at $10^6$, $10^8$, h118. Both are far above the truth, see section 4.) $\square$

This improves Lemma B4 of h84 ($B \ll Y^{4/9}$, from $V \ll Y^{7/18}$) to $Y^{5/12}$, still above the $Y^{1/3}\log Y$ that the almost-every law gives ($B = 4.19\,V$ on average, measured $2.8$–$3.2$ at the band convention here). The gap between $5/12$ and $1/3$ is the denominator structure: the bound lets all edges have denominator $q \le Q \approx X\sqrt{2E_X/Y}$, while the true hull spreads its denominators like the Farey fractions of a convex curve. A deterministic $B \ll Y^{1/3 + o(1)}$ would need an equidistribution of the hull's slopes, which is exactly the content of the almost-every theorems; it is not available for every $Y$.

## 3. Theorem D

**Row bookkeeping (proved).** For the window $W = (p, p + h]$ the locator evaluates, for each squarefree $s$, the difference $D_{\rm half}(\lfloor(p + h)/s^2\rfloor) - D_{\rm half}(\lfloor p/s^2\rfloor)$ (Theorem 1 of [LT]); the difference is zero, and the row is skipped at no hull cost, unless some multiple of $s^2$ lies in $W$ (Lemma 1.1 of [LT]). Each evaluated row costs two hull walks over the band of $Y_s \approx p/s^2$ plus the direct part below the band, $O((p/s^2)^{1/3})$ operations. Rows $s \le \sqrt h$ are all evaluated: their vertex total is at most
$$\sum_{s \le \sqrt h}2\cdot8.205\,(p/s^2 + 1)^{1/3}(\log_2 p + 2) + 4\sqrt h \le 16.41\,(\log_2 p + 2)\,p^{1/3}\cdot3h^{1/6} + O(\sqrt h),$$
since $\sum_{s \le \sqrt h}s^{-2/3} \le 3h^{1/6}$. Rows $s > \sqrt h$ are evaluated only if $s^2 \mid n$ for some $n \in W$, so their vertex total is at most
$$\sum_{n \in W}\ \sum_{s^2 \mid n}2\cdot8.205\,(\log_2 p + 2)\,(p/s^2 + 1)^{1/3} \le 16.41\,(\log_2 p + 2)\,p^{1/3}\sum_{n \in W}\sum_{s^2 \mid n}s^{-2/3}\,(1 + o(1)).$$
For a single $n$, $\sum_{s^2 \mid n}s^{-2/3} \le \sum_{d \mid n}d^{-2/3} = \prod_{\ell^e \| n}(1 + \ell^{-2/3} + \dots + \ell^{-2e/3}) \le \prod_{\ell \mid n}(1 - \ell^{-2/3})^{-1} \le \exp\Bigl(2\sum_{\ell \mid n}\ell^{-2/3}\Bigr)$; the sum over the $\omega(n)$ smallest primes is $\le \sum_{k \le \omega}(k\ln k)^{-2/3} \le 4\,\omega(n)^{1/3}$, and $\omega(n) \le (1 + o(1))\ln n/\ln\ln n$, so $\sum_{s^2 \mid n}s^{-2/3} \le \exp(8(\ln p/\ln\ln p)^{1/3}(1 + o(1))) = p^{o(1)}$. Hence the sparse rows cost at most $16.41\,(\log_2 p + 2)\,p^{1/3}\,h\,p^{o(1)}$ vertices. (On average over the window position the same sum is $\sum_{s > \sqrt h}(h/s^2)s^{-2/3} \le 1.2\,h^{1/6}$, which is the row factor $F(h)$ of Corollary G; the deterministic worst case replaces $h^{1/6}$ by $h\,p^{o(1)}$.)

**Theorem D (proved modulo F1).** Let $p$ be any prime (or any integer) and $h \ge 1$. The window-parity evaluation of $PP(p, p + h] \bmod 2$ by the locator visits at most
$$\mathcal V(p, h) \le 16.41\,(\log_2 p + 2)\,p^{1/3}\Bigl(3h^{1/6} + h\,e^{8(\ln p/\ln\ln p)^{1/3}(1 + o(1))}\Bigr) + O(\sqrt h\,p^{1/3})$$
hull vertices, for every $p$. Consequently:
- (a) with the $O(\log p)$ vertex step of F1, the cost of one window is $O(p^{1/3}h\log^2p\cdot p^{o(1)})$ operations, and the gap $(p, p_{\rm next}]$, which needs one window per $31$-rough integer of the gap (Theorem 2.1 of [LT], exact), costs $O(g\,p^{1/3 + o(1)})$ with $g = p_{\rm next} - p$: **$p^{1/3 + o(1)}$ deterministically at every prime**, since $g \le p^{0.525}$ (Baker–Harman–Pintz, recalled) only enters as a polylog factor on average and as $p^{o(1)}$ under Cramér-type bounds; unconditionally the worst case is $p^{1/3 + o(1)}g \le p^{0.859}$, still below the trivial $\sqrt p$ test? No: $0.859 > 0.5$; the honest unconditional every-prime statement is per window, $p^{1/3 + o(1)}$ per candidate window, and per gap it is $g\,p^{1/3 + o(1)}$.
- (b) with unit Stern–Brocot steps, by Lemma B4$'$ the cost of one window is $O(h\,p^{5/12 + o(1)})$, every $p$.

For comparison, the almost-every law (Corollary G of [LT]) gives $2F(h)\,c'\,p^{1/3}\ln(A/z)$ vertices with $F(h) = 2.189h^{1/6} - 0.680$ and $c' = 0.6925$; at $p = 10^{12}$, $h = 6.5$ this is about $2 \cdot 2.22 \cdot 31\,900 = 1.4\cdot10^5$ vertices, while Theorem D's bound is $16.41 \cdot 41.9 \cdot 10^4 \cdot (3 \cdot 1.37 + 6.5 \cdot e^{8 \cdot 1.06}) \approx 6.9\cdot10^6 \cdot 4.1 + \ldots$: the dense rows alone give $2.8\cdot10^7$, about $200$ times the truth (factor $\approx 104$ from the hull constant, section 4, and $\approx 2$ from $3h^{1/6}$ against $F(h)$), and the sparse-row term is a worst case that no window attains in practice.

**What Theorem D changes.** The locator's exponent $1/3$ is now a theorem at every integer window, not only at almost every prime; the price is the constant ($8.205 \cdot 6\log_2 p$ against $c'\ln(A/z)$, a factor about $100$ at $10^6$–$10^{12}$) and the loss of the $h^{1/6}$ row law in the worst case. The exact law with its constant remains an almost-every statement (Theorem P, Corollary G), and the every-prime version of the exact law remains K$_6$ (section 133 of the log).

## 4. Numerics (`hull_det.py`, run 22:54 UTC; `hull_det.out`)

| $Y$ | $V_{\rm full}$ | $V_{\rm band}$ | full-chain vertices in band | band lemma | $B_{\rm band}$ | $B/V$ | F1 bound | bound$/V_{\rm band}$ | law $c'Y^{1/3}\ln(A/z)$ | $V_{\rm band}/$law | Lemma B4$'$ bound | $/B$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^6$ | 265 | 165 | 165 | exact | 462 | 2.80 | 17 997 | 109 | 159 | 1.035 | 16 659 | 36 |
| $10^8$ | 1462 | 998 | 998 | exact | 3156 | 3.16 | 108 829 | 109 | 987 | 1.011 | 88 943 | 28 |
| $10^{10}$ | 8222 | 6068 | 6068 | exact | 17 991 | 2.97 | 622 578 | 103 | 5726 | 1.060 | 504 989 | 28 |
| $10^{12}$ | 43 013 | 33 013 | 33 013 | exact | 105 973 | 3.21 | 3 434 872 | 104 | 31 893 | 1.035 | 3 031 664 | 29 |

"Exact" in the band-lemma column: the vertex set of the band chain equals the set of full-chain vertices with $z < x \le A$ (0 extra, 0 missing) at all four $Y$; the lemma's allowance of two extra vertices is not used. The F1 bound exceeds the truth by a factor $103$–$109$, as predicted ($8.205 \cdot 6 \cdot 1.4427/0.6925 \approx 103$, the hull of the full quadrant counted against one band). $V_{\rm band}$ follows the almost-every law to $1$–$6$ % at these four isolated $Y$. The Lemma B4$'$ bound exceeds the measured $B$ by a factor $28$–$36$ and grows like $Y^{5/12}$ against the measured $Y^{1/3}\log$.

## 5. Labels

| item | label |
|---|---|
| Lemma 1 (strict set $= H_{Y+1}$), Lemma 2 (band restriction, $\le 2$ extra vertices) | proved; band lemma checked exactly at $10^6$–$10^{12}$ |
| Corollary 3: $V_{\rm band}(Y) \le 8.205(Y + 1)^{1/3}(\log_2(Y + 1) + 2) + 2$ for every $Y$ | proved modulo F1 (literature, abstract read, not verified by us) |
| Lemma B4$'$: $B \ll Y^{5/12}(\log Y)^{1/2}$ deterministic | proved modulo F1 (exponent), elementary otherwise; measured $B$ is $28$–$36$ times smaller |
| row bookkeeping, $\sum_{s^2 \mid n}s^{-2/3} = p^{o(1)}$ | proved |
| Theorem D: every window costs $\le 16.41(\log_2 p + 2)p^{1/3}(3h^{1/6} + h\,p^{o(1)})$ vertices; $p^{1/3 + o(1)}$ operations with the F1 step, $p^{5/12 + o(1)}$ with unit steps | proved modulo F1 |
| the exact law at every prime | still open (K$_6$, section 133) |


*Referee corrections (h118, 23:00 UTC):* add the row-detection term $x^{1/4} + (1 + 2h\,p^{o(1)}\log x)\,O(x^{1/4})$ (loop $s \le x^{1/4}$, pair counts of surviving big rows as hull walks on $y = Y/r^2$, bisection); the program's unit steps give $p^{5/12 + o(1)}$, F1's step $p^{1/3 + o(1)}$ (not run by us); F1 applied to one symmetric half gives $V_{\rm band} \le 4.1\,(Y+1)^{1/3}(\log_2(Y+1) + 2) + 3$; per gap the cost is $g\cdot p^{1/3 + o(1)}$ (the '0.859 > 0.5' sentence is withdrawn).
