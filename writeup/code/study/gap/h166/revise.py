import re, sys
src = open('/home/bas/praime/writeup/code/study/notes/THEOREM_K_26DEC.md', encoding='utf-8').read()
out = src
def rep(old, new, count=1):
    global out
    n = out.count(old)
    assert n == count, (n, old[:80])
    out = out.replace(old, new)

# 1. header: sources and revision
rep(r"""[`../gap/h137/NOTE.md`](../gap/h137/NOTE.md) (the edge identity, context only). First version 26 December 2026, 00:22 UTC (loops 909–912); this revision 03:30 UTC (h146), after the referee h142 and the forks h138, h139.""",
    r"""[`../gap/h137/NOTE.md`](../gap/h137/NOTE.md) (the edge identity, context only), [`../gap/h159/PROOF.md`](../gap/h159/PROOF.md) (the Farey route: the vertex event as a bounded-depth union of untilted triangles, range $\eta < 1/27$), [`../gap/h164/REPORT.md`](../gap/h164/REPORT.md) (referee of h159: depth lemma proved, three constants fixed, measures reproduced). First version 26 December 2026, 00:22 UTC (loops 909–912); second version 03:30 UTC (h146), after the referee h142 and the forks h138, h139; this revision 04:50 UTC (h166, loops 1039–1042), after the Farey route (section 197 of the log) and its referee (section 200).""")

# 2. ranges paragraph
rep(r"""Two ranges are therefore stated throughout. The *refereed range* $\eta < 2/135$ uses only inputs read by two forks (h134, h142). The *extended range* $\eta < 1/51$ uses in addition Lemma D of h139 (a Minkowski argument, reproduced in full in Section 4), refereed by h147 (section 181 of the log; see the Addendum), so both ranges now rest on refereed inputs and the two-range wording is kept only as a record of the order in which the inputs were checked.""",
    r"""Three ranges are stated. The *refereed range* $\eta < 2/135$ uses only inputs read by two forks (h134, h142). The *extended range* $\eta < 1/51$ uses in addition Lemma D of h139 (a Minkowski argument, reproduced in full in Section 4), refereed by h147 (section 181 of the log; see Addendum 1), so both rest on refereed inputs and the two-range wording is kept only as a record of the order in which the inputs were checked. Both are obtained by the *discrepancy route* (Sections 6–7.5: Erdős–Turán–Koksma plus Bound A). The *Farey range* $\eta < 1/27$ (Section 7.6; h159, refereed h164, sections 197 and 200 of the log) is obtained by a different assembly, the *Farey route*: the complement of the vertex event is written exactly as a union of at most three untilted triangles indexed by primitive Farey points, each triangle is bracketed by Vaaler polynomials, and the exponential sums are paid at full strength through an $L^1$ norm instead of twice through a square root. The Farey range is the current range of Theorem K; its only recalled inputs are the exponent pair $(1/6, 2/3)$ and Vaaler's construction, and one $L^2$ step is written in outline only (Addendum 2). The vertex law is *not* an input of the Farey route: its main term is the exact integral $\rho(\gamma)$ of Theorem 1.""")

# 3. statement
rep(r"""**Theorem K (block law at every integer $Y$; proved modulo the exponent pair $(1/6, 2/3)$ and the vertex law in its affine-invariant form).** Let $X = Y^{1/3 + \eta}$. Then for every integer $Y$ and every $\varepsilon > 0$,""",
    r"""**Theorem K (block law at every integer $Y$; proved modulo the exponent pair $(1/6, 2/3)$, and in the first two ranges also modulo the vertex law in its affine-invariant form).** Let $X = Y^{1/3 + \eta}$. Then for every integer $Y$ and every $\varepsilon > 0$,""")
rep(r"""with an implied constant depending on $\varepsilon$ only, in each of the two ranges:""",
    r"""with an implied constant depending on $\varepsilon$ only, in each of the three ranges:""")
rep(r"""- *(extended range; with Lemma D of h139, refereed [h147](../gap/h147/REPORT.md))* $0 \le \eta < 7/357 = 1/51$, with $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$.

Since $\rho(\gamma_x)/(c'\gamma_x^{1/3}) \to 1$ uniformly on the block when $\eta > 0$, this is the exact constant $c'$ of the vertex law at every $Y$, with no exceptional set, on the band segment $Y^{1/3 + \varepsilon} < x \le Y^{1/3 + 2/135}$ (refereed) or $x \le Y^{1/3 + 1/51}$ (extended). With Bourgain's exponent pair in place of $(1/6, 2/3)$ the ranges are $1/58.8$ and $1/44$.""",
    r"""- *(extended range; with Lemma D of h139, refereed [h147](../gap/h147/REPORT.md))* $0 \le \eta < 7/357 = 1/51$, with $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$;
- *(Farey range; Section 7.6, [h159](../gap/h159/PROOF.md), refereed [h164](../gap/h164/REPORT.md); inputs: Theorem 1 and Lemma D, the pair $(1/6, 2/3)$, Vaaler's majorant and minorant, and the $L^2$ step of Addendum 2; the vertex law is not used)* $0 \le \eta < 1/27$, with $\delta' = \tfrac1{45} - \tfrac{3\eta}5 - \varepsilon$.

Since $\rho(\gamma_x)/(c'\gamma_x^{1/3}) \to 1$ uniformly on the block when $\eta > 0$, this is the exact constant $c'$ of the vertex law at every $Y$, with no exceptional set, on the band segment $Y^{1/3 + \varepsilon} < x \le Y^{1/3 + 1/27}$ (Farey range; $x \le Y^{1/3 + 2/135}$ and $x \le Y^{1/3 + 1/51}$ by the discrepancy route). With Bourgain's exponent pair $(13/84, 55/84)$ in place of $(1/6, 2/3)$ the ranges are $1/58.8$, $1/44$ and $8/189 = 1/23.6$; Huxley's $(32/205, 269/410)$ gives $0.0417$ in the Farey range. For a general exponent pair $(k, l)$ the Farey route gives $\eta < (1 - k - l)/(3(1 - k + l))$ (`h159/ranges.py`, `h164/ref_body.py`).""")

# 4. what Theorem K is not
rep(r"""**What Theorem K is not.** It is not the constant on the whole band: in the logarithmic measure of the band ($\ln x$ from $\tfrac13\ln Y$ to $\tfrac12\ln Y$, total length $\tfrac16\ln Y$) the refereed range covers a share $6\cdot2/135 = 8.9$ % of $\mu$ and the extended range $6/51 = 11.8$ %. The method has a ceiling: with the piece count $P \asymp R^{4/3}$ (h138, computed; h139, proved modulo Davenport–Schinzel) it cannot reach past $X = Y^{2/5}$ even under the exponent-pair conjecture (Section 7.4), so everything above $X = Y^{2/5}$, three fifths of the band in log measure (and in particular the top third, $x > Y^{4/9}$), is outside its reach even under the exponent-pair conjecture. The constant at every $Y$ on the whole band, hence at every prime, remains open; the complementary tool there is the depth channel (Theorem H, sections 159, 162, 168 of the log), see Section 10.""",
    r"""**What Theorem K is not.** It is not the constant on the whole band: in the logarithmic measure of the band ($\ln x$ from $\tfrac13\ln Y$ to $\tfrac12\ln Y$, total length $\tfrac16\ln Y$) the refereed range covers a share $6\cdot2/135 = 8.9$ % of $\mu$, the extended range $6/51 = 11.8$ % and the Farey range $6/27 = 22.2$ %. Each route has a ceiling. The discrepancy route pays for the boundary of the vertex region (a power of $R$, Section 7.4) and cannot reach past $X = Y^{2/5}$ even under the exponent-pair conjecture $(\varepsilon, 1/2 + \varepsilon)$. The Farey route pays no boundary term but an intrinsic $L^1$ factor $K_0 \asymp X/Y^{1/3}$ (Section 7.6.6); with $(1/6, 2/3)$ it stops at $\eta = 1/27$, with Bourgain's pair at $8/189$, and under the exponent-pair conjecture at $\eta = 1/9$, i.e. $X \le Y^{4/9 - \varepsilon}$, two thirds of the band. The top third of the band, $x > Y^{4/9}$, is outside the reach of both routes even under the conjecture. The constant at every $Y$ on the whole band, hence at every prime, remains open; the complementary tool there is the depth channel (Theorem H, sections 159, 162, 168 of the log), see Section 10.""")

# 5. ceiling paragraph of 7.4
rep(r"""So $X \le Y^{2/5}$: no exponent pair reaches past $X = Y^{2/5}$ by this route; the top third ($X > Y^{4/9}$) is out in any case.""",
    r"""So $X \le Y^{2/5}$: no exponent pair reaches past $X = Y^{2/5}$ by the discrepancy route. The Farey route of Section 7.6 has no boundary term and a higher ceiling, $Y^{4/9}$; the top third ($X > Y^{4/9}$) is out for both.""")

# 6. 7.5 assembled: add pointer
rep(r"""the extended range adds Lemma D (proved in Section 4.3, unrefereed). $\square$""",
    r"""the extended range adds Lemma D (proved in Section 4.3, refereed h147). $\square$

The Farey range is assembled in Section 7.6.5 by a different argument that bypasses Bound A, Bound B, the discrepancy $D_N$ and Proposition M.""")

# 7. new section 7.6 inserted before "## 8. Numerics"
farey = r"""### 7.6 The Farey route (h159, refereed h164): range $\eta < 1/27$

This assembly starts again from Theorem 1 and uses neither the discrepancy $D_N$ nor the strips of Bound A nor the pieces of Bound B. Write $t = 1 - \alpha_x$, so that by Theorem 1 the vertex event is $t \le m(\beta'_x)$ with $m(\beta) = \min_{k \ge 1}(k^2\gamma + \|k\beta\|)$ (the restriction $k \le W$ is immaterial: $k^2\gamma > 9 > t$ beyond $W$). Labels follow the referee: every step below is *proved* unless marked otherwise; the recalled inputs are the exponent pair $(1/6, 2/3)$ with its derivative conditions and Vaaler's majorant and minorant.

#### 7.6.1 The exact decomposition (proved)

By Lemma D, $m(\beta') \le T_0 := (3/2)^{2/3}\gamma^{1/3}$, so $L_x = 1$ forces $t \le T_0$ and
$$L_x = \mathbf 1[t \le T_0] - \mathbf 1\bigl[t \le T_0,\ t > m(\beta')\bigr],\qquad \{t > m(\beta')\} = \bigcup_{k \ge 1}\bigcup_{j}E_{k,j},\quad E_{k,j} = \{\lvert k\beta' - j\rvert < t - k^2\gamma\}.$$
$E_{k,j}$ is non-empty only for $k < K_0 := (3/2)^{1/3}\gamma^{-1/3}$; in the $(\beta', t)$-plane it is a triangle with apex at the Farey point $(j/k, k^2\gamma)$, width $2(t - k^2\gamma)/k$ at level $t$, cut off at $t = T_0$.

**Lemma F1 (multiples are redundant).** If $(k, j) = (dk', dj')$ with $d \ge 2$ then $E_{k,j} \subset E_{k',j'}$: from $d\lvert k'\beta' - j'\rvert < t - d^2k'^2\gamma$ follows $\lvert k'\beta' - j'\rvert < t/d - dk'^2\gamma \le t - k'^2\gamma$. So the union may be taken over primitive $(k, j)$, $\gcd(k, j) = 1$, $k \ge 1$.

**Lemma F2 (depth at most $3$).** The primitive $(k, j)$ with $(t, \beta') \in E_{k,j}$ are the primitive lattice points with $k \ge 1$ of the open convex symmetric body $B_t = \{(k, n) : k^2\gamma + \lvert n - k\beta'\rvert < t\}$ of area $\tfrac83t^{3/2}\gamma^{-1/2} \le 4$ for $t \le T_0$ (the body of Lemma D). *Claim: an open symmetric convex body of area $\le 4$ contains at most three pairs $\pm v$ of primitive lattice points.* Proof (h164): if it contained four pairs $\pm v_1, \dots, \pm v_4$, order the $v_i$ by angle in a half-plane; the consecutive determinants $\det(v_i, v_{i+1})$ and $\det(v_4, -v_1)$ are positive integers, hence $\ge 1$. If the octagon $\pm v_1, \dots, \pm v_4$ is convex its area is the sum of the four determinants, $\ge 4$. If some $v_i$ lies in the hull of the others, $v_i = av_{i-1} + bv_{i+1}$ with $a, b > 0$, $a + b \le 1$, and $\det(v_{i-1}, v_{i+1})(a + b) = \det(v_{i-1}, v_i) + \det(v_i, v_{i+1}) \ge 2$ gives $\det(v_{i-1}, v_{i+1}) \ge 2$, so the remaining hexagon again has area $\ge 4$. The open body contains the hull of its points, so its area exceeds $4$: contradiction. Hence the number $N(t, \beta')$ of primitive events is at most $3$ and
$$\mathbf 1[N \ge 1] = N - \binom N2 + \binom N3\qquad\text{exactly.}$$
Checked: $7000$ random symmetric convex polygons of area $< 4$, maximum $3$ primitive pairs (`h164/ref_body.py`); grids of $4\cdot10^6$ (h159) and $3\cdot10^6$ (h164) points, maximal primitive depth $3$ at $\gamma = 10^{-6}, 10^{-8}$. Without primitivity the depth is unbounded (at $\beta' = 0$ every $k < K_0$ fires: measured $114$ and $525$ against $K_0 = 115, 532$).

**Lemma F3 (overlaps are Farey neighbours).** Two primitive events overlap at level $t$ only if $D := \lvert kj' - k'j\rvert < (k + k')(t - \gamma kk') \le (k + k')(T_0 - \gamma kk')$. In units $\gamma^{1/3}$ the right side, on $0 < k, k' < K_0$, has supremum $K_0T_0 = (3/2)^{1/3}(3/2)^{2/3} = 3/2$, approached as $k = 1$, $k' \to K_0$ (h164; h159's value $1.155$ was the interior critical value at $k = k'$, not the supremum). Since $3/2 < 2$, $D \in \{0, 1\}$, and $D = 0$ is the same primitive point: every overlapping pair is a pair of Farey neighbours, with $k + k' > 1/t \ge 1/T_0 = 0.763\,\gamma^{-1/3}$. Pairs with $k = k'$ are impossible (two integers within $1/2$ of $k\beta'$). Checked: all $818\,813$ (h159) and $409\,431$ (h164) depth-$2$ grid points at $\gamma = 10^{-6}$ have $D = 1$; $\min(k + k') = 77, 355$ against $1/T_0 = 76.3, 354.2$.

#### 7.6.2 The measures (computed, two independent codes)

In units of $\gamma^{1/3}$, integrated over $t \in [0, T_0]$ and $\beta' \in [0, 1)$ (h159 `farey_ie.py`, $4\cdot10^6$ points; h164 `ref_farey.py`, $2\cdot10^6$ and $10^6$ points, own seed):

| quantity | $\gamma = 10^{-6}$ (h164) | $\gamma = 10^{-8}$ (h164) | h159 | exact or limit |
|---|---|---|---|---|
| $\rho = T_0 - \lvert\bigcup E\rvert$ | $0.692555$ | $0.692540$ | $0.69256$, $0.69254$ | $c' = 0.692543$ |
| union $\lvert\bigcup E\rvert$ | $0.617815$ | $0.617831$ | $0.61782$, $0.61783$ | $T_0 - c' = 0.617828$ |
| singles $\int N$ (primitive) | $0.637266$ | $0.637288$ | $0.63727$, $0.63729$ | $\sum_k\frac{\varphi(k)}k(T_0 - k^2\gamma)_+^2$; limit $\frac6{\pi^2}\frac8{15}(3/2)^{5/3} = 0.637288$ |
| pairs $\int\binom N2$ | $0.019743$ | $0.019750$ | $0.01974$, $0.01975$ | |
| triples $\int\binom N3$ | $0.000292$ | $0.000293$ | $0.00029$ | |
| singles $-$ pairs $+$ triples $-$ union | $0$ | $0$ | $0$ | identity |

The singles integral is elementary: each primitive $j$ (there are $\varphi(k)$) gives width $2(t - k^2\gamma)/k$, and $\int_{k^2\gamma}^{T_0}$ gives $(T_0 - k^2\gamma)^2/k$; the limit constant is $\frac6{\pi^2}\int_0^{K_0}(T_0 - k^2\gamma)^2\,dk = \frac6{\pi^2}\cdot\frac8{15}T_0^2K_0$. The overlap correction pairs $-$ triples $= 0.0195\,\gamma^{1/3}$ is $2.8$ % of $\rho$: the pair and triple terms must be carried, a single-term approximation is not the exact constant. The main term of the block law is therefore $\sum_x\rho(\gamma_x)$ with $\rho$ the exact integral of Theorem 1, and Proposition M is not needed.

#### 7.6.3 The band-limited approximation (proved modulo Vaaler's construction and the $L^2$ step of Addendum 2)

Fix $\varepsilon \in (0, 1)$, $\delta = \varepsilon\rho$. Cut the dyadic block into sub-blocks of relative length $\varepsilon/6$ and freeze $\gamma$ at each sub-block's centre: $k^2\gamma$ moves by at most $\varepsilon T_0/2 \le 0.95\,\delta$ and $T_0$ by $0.3\,\delta$, the same order as the smoothing scale (h164 fix of h159's "$\ll\delta$"; constants only), absorbed by smoothing at scale $3\delta$.

*Singles.* With $\mathbf 1[\gcd(j, k) = 1] = \sum_{d \mid (j, k)}\mu(d)$ and $j = dj'$, the $(k, d)$ term is the region $\{d\lvert u\rvert < t - k^2\gamma,\ t \le T_0\}$ in $u = (k/d)\beta' - j'$: three half-planes in the linear forms $t$, $du \mp t$. Majorant: the product of the three one-dimensional Vaaler majorants, each band-limited to $\lvert\xi\rvert \le 1/\delta$ in its own form; minorant: $V_1^- + V_2^- + V_3^- - 2$ (for $\mu(d) = -1$ terms the roles of majorant and minorant are exchanged in the upper bound, and conversely). Periodising in $j'$ gives trigonometric polynomials in $(t, \beta')$ with $\lvert r\rvert \le 3/\delta$ and $\lvert R\rvert \le 2k/\delta$. Smoothing error per $(k, d)$: the bands $\lvert du \mp t\rvert < \delta$ have $(t, u)$-area $\approx 2\delta(T_0 - k^2\gamma)/d$ per slanted edge, so the error is $\propto 1/d$, and $\sum_{d \mid k}\lvert\mu(d)\rvert/d \le \sigma(k)/k$ gives a total $\ll \varepsilon\rho^2K_0 \asymp \varepsilon\rho$ (using $\rho K_0 = 0.79$). $L^1$ norm of the coefficients: for one triangle it is independent of the side and grows like $2.4\ln(1/\varepsilon) + 0.3$ (computed, `h159/l1_triangle.py`: $3.2, 5.3, 8.4$ at $\varepsilon = 0.3, 0.1, 0.03$); the tilt $d$ does not change it. Total over the singles: $\sum_{k < K_0}2^{\omega(k)}O(\log(1/\varepsilon)) \ll K_0\log K_0\log(1/\varepsilon)$.

*Pairs and triples.* By Lemma F3 a pair is $(k, j), (k', j')$ with $kj' - k'j = \pm1$; in $u = k\beta' - j$, $u' = k'\beta' - j'$ the pair event is $\{\lvert u\rvert < t - k^2\gamma,\ \lvert u'\rvert < t - k'^2\gamma,\ t \le T_0\}$: five half-spaces in the forms $u \mp t$, $u' \mp t$, $t$, all with unit coefficients, no tilt. Product of five Vaaler majorants, sum minus $4$ for the minorant; periodising over all $(j, j')$ reproduces the pair indicator exactly because the widths are below $1/2$ and no non-neighbour pairs overlap. Frequencies $\lvert r\rvert \le 5/\delta$, $\lvert R\rvert \le 2(k + k')/\delta \le 4K_0/\delta$. Triples likewise with seven forms. Smoothing error $\asymp 2\varepsilon\rho$. $L^1$ norm, bounded in total rather than termwise: the sum $\tilde P$ of the pair polynomials has frequencies in the box $B = \{\lvert r\rvert \le 5/\delta, \lvert R\rvert \le 4K_0/\delta\}$, $\lvert B\rvert = 80K_0/(\varepsilon\rho)^2$ (h164; h159 wrote $26K_0^3/\varepsilon^2$), and $\|\tilde P\|_2^2 \le 2\cdot3\cdot0.0197\,\gamma^{1/3} + C\varepsilon\rho$, so by Cauchy–Schwarz
$$L^1(\tilde P) \le \sqrt{\lvert B\rvert\,\|\tilde P\|_2^2} \le 4.2\,K_0/\varepsilon$$
(h164 `ref_farey.json`, `pairL1`; h159's $0.9$ understated the constant, the order $K_0/\varepsilon$ is unchanged). The bound on $\|\tilde P - \binom N2\|_2^2$ uses the sup-norm of $\sum(V^+ - \mathbf 1)$ over the $K_0^2$ pair regions at spacing $\asymp 1/K_0^2$ in $\beta'$; this is the one step written in outline only (Addendum 2). Altogether
$$L^1_{\rm total} \ll K_0\bigl(\log K_0\log(1/\varepsilon) + 1/\varepsilon\bigr),$$
and the term $\sum_x\mathbf 1[t_x \le T_0]$ is one-dimensional with $L^1 = O(\log(1/\varepsilon))$.

#### 7.6.4 The exponential sums (proved modulo the pair $(1/6, 2/3)$)

Every fluctuation term is a combination of $S(r, R) = \sum_{x \in \text{sub-block}}e(rY/x + RY/x^2)$, $(r, R) \ne (0, 0)$, $\lvert r\rvert \le 5/(\varepsilon\rho) \approx 7K_0/\varepsilon$, $\lvert R\rvert \le 4K_0/(\varepsilon\rho) \approx 5K_0^2/\varepsilon$. With $f(x) = rY/x + RY/x^2$, $f^{(j)}(x) = (-1)^jj!\,rYx^{-j-1}[1 + (j + 1)R/(rx)]$. Three ranges:

- (i) $\lvert r\rvert \ge 8\lvert R\rvert/X$: the bracket lies in $[1/2, 3/2]$ for $j \le 3$ and is $\ge 3/8$ for $j = 4$, so the $A$- and $B$-process conditions of $(1/6, 2/3) = A(1/2, 1/2)$ hold with constants; $F = \lvert r\rvert Y/X \ge X$; $\lvert S\rvert \ll (\lvert r\rvert Y/X^2)^{1/6}X^{2/3} \le 1.4\,\varepsilon^{-1/6}Y^{1/9}X^{1/2}$, using $K_0 = 1.145\,X/Y^{1/3}$.
- (ii) $\lvert R\rvert \ge 8\lvert r\rvert X$: $F = \lvert R\rvert Y/X^2$, $F/X \le 6.6\,Y^{1/3}/(\varepsilon X)$, $\lvert S\rvert \ll 1.4\,\varepsilon^{-1/6}Y^{1/18}X^{1/2}$; when $\lvert f'\rvert < 1/2$ Kusmin–Landau gives $\ll 4X^3/(\lvert R\rvert Y) \le Y^{1/9}X^{1/2}$ for $X \le Y^{4/9}/1.7$.
- (iii) mixed, $\lvert R\rvert/(8X) < \lvert r\rvert < 8\lvert R\rvert/X$: $f'' = 2rYx^{-3}(1 - x_0/x)$ vanishes only at $x_0 = -3R/r$, and $f''' = -6rYx^{-4}(1 - \tfrac43x_0/x)$ vanishes at $4x_0/3$, outside $\lvert x - x_0\rvert \le X/4$ (there $\lvert 1 - \tfrac43x_0/x\rvert \ge 1/15$), so $f''' \asymp \lambda := \lvert R\rvert Y/X^5$ near $x_0$ and $\lvert f''\rvert \asymp F/X^2$ away from it. Excise $\lvert x - x_0\rvert \le \Delta = \lambda^{-1/3}$ and apply the second-derivative test on dyadic shells: $\lvert S\rvert \ll \Delta + (\lambda\Delta)^{-1/2} + X^{3/2}\lambda^{1/2} \le 2(8X^4/Y)^{1/3} + 2.6\,Y^{1/6}\varepsilon^{-1/2}$, both $\le Y^{1/9}X^{1/2}$ for $Y^{1/3} \le X \le Y^{4/9}$ and $\varepsilon \ge Y^{-2/9}$.

So $\max\lvert S\rvert \ll \varepsilon^{-1/6}Y^{1/9}X^{1/2}$ per sub-block, and summing the $6/\varepsilon$ sub-blocks of a dyadic block costs a factor $(6/\varepsilon)^{1/3}$.

#### 7.6.5 The range (derived from 7.6.3 and 7.6.4)

Fluctuation $\le L^1_{\rm total}\max\lvert S\rvert \ll (K_0/\varepsilon)\varepsilon^{-1/2}Y^{1/9}X^{1/2}$, main term $\asymp c'Y^{1/3}\ln2$, smoothing error $\ll \varepsilon\rho X \asymp \varepsilon Y^{1/3}$. With $X = Y^{1/3 + \eta}$, $K_0 \asymp Y^\eta$:
$$\frac{\text{error}}{\text{main}} \ll \varepsilon + \varepsilon^{-3/2}Y^{\eta + 1/9 + 1/6 + \eta/2 - 1/3} = \varepsilon + \varepsilon^{-3/2}Y^{3\eta/2 - 1/18}.$$
With $\varepsilon = Y^{-(1/18 - 3\eta/2)/(5/2)}$ the relative error is $Y^{-\delta'}$, $\delta' = 1/45 - 3\eta/5$, positive iff $\eta < 1/27$. For a general pair $(k, l)$ the requirement $K_0(Y^{2/3}/X)^kX^l \ll Y^{1/3}$ gives $\eta < (1 - k - l)/(3(1 - k + l))$: $1/27$ for $(1/6, 2/3)$, $8/189$ for Bourgain, $0.0417$ for Huxley, $1/9$ for the conjectural $(0, 1/2)$ (`h159/ranges.py`, `h164/ref_body.py`). Against the discrepancy route: Bound A pays $\sqrt{\mathrm{Var}(a)D_N} \asymp \sqrt{K_0}\sqrt{D_N}$, a square root twice (relative error $Y^{17\eta/14 - 1/42}$); the Farey route pays $K_0$ once and the exponential sums at full strength ($Y^{3\eta/2 - 1/18}$). $\square$

#### 7.6.6 The obstruction at $4/9$ (derived)

The factor $K_0 \asymp X/Y^{1/3}$ in the $L^1$ norm is intrinsic to any band-limited treatment of the vertex region: the boundary $t = m(\beta')$ has about $K_0^2$ local minima (the Farey points with $k < K_0$), any approximation at the resolution the triangles need has $\lvert B\rvert \gg K_0^3$ frequencies and $\|\Phi\|_2^2 = \rho \asymp 1/K_0$, and the decomposition realises the Cauchy–Schwarz value $\sqrt{\lvert B\rvert\rho} \asymp K_0$ up to powers of $\varepsilon$ (a direct de la Vallée-Poussin approximation in $\beta'$ would cost $K_0^{3/2}$, since $m$ is Lipschitz with constant $K_0$). With $L^1 \asymp K_0$ the requirement is $\max\lvert S\rvert \ll Y^{2/3}/X$, and the exponent-pair bound $(Y^{2/3}/X)^kX^l$ meets it iff $\eta < (1 - k - l)/(3(1 - k + l))$. The $K_0$ values of $k$ have distinct frequency supports ($R$ divisible by $k$), and a mean-value estimate over $k$ saves at most $\sqrt{K_0}$ while losing the cancellation in $x$. So the piece count $P \asymp R^{4/3}$ plays no role, the ceiling of the Fourier route is $Y^{4/9}$ (conjectural pair), and what stops $(1/6, 2/3)$ at $1/27$ is the product $k/3 + l/3$ of the pair against the factor $Y^\eta$. The first two versions' statement that no exponent pair reaches past $Y^{2/5}$ referred to the discrepancy route only and is superseded.

"""
rep("## 8. Numerics (computed)\n", farey + "## 8. Numerics (computed)\n""")

# 8. status table
rep(r"""| **Theorem K**, every $Y$, $0 \le \eta < 1/51$ ($1/44$ Bourgain), $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$ | proved modulo the same two inputs plus Lemma D (refereed h147, section 181); $11.8$ % of $\mu$ |""",
    r"""| **Theorem K**, every $Y$, $0 \le \eta < 1/51$ ($1/44$ Bourgain), $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$ | proved modulo the same two inputs plus Lemma D (refereed h147, section 181); $11.8$ % of $\mu$ |
| Lemmas F1–F3 (multiples redundant; primitive depth $\le 3$; overlaps are Farey neighbours, $\sup = 3/2$) | proved ([h159](../gap/h159/PROOF.md), refereed [h164](../gap/h164/REPORT.md), depth lemma and constant $3/2$ supplied by h164); depth $3$ and $D = 1$ on $10^7$ grid points |
| Measures: singles $0.637288$, pairs $0.019750$, triples $0.000293$, union $T_0 - c'$ | computed, two codes agree to $10^{-5}$; singles limit $\frac6{\pi^2}\frac8{15}(3/2)^{5/3}$ exact |
| Farey route $L^1$ bookkeeping: singles $\ll K_0\log K_0\log(1/\varepsilon)$, pairs $\le 4.2K_0/\varepsilon$ | proved modulo Vaaler (recalled) and the $L^2$ sup-norm step (outline, Addendum 2); constants fixed by h164 |
| Exponential sums $S(r, R)$, three ranges, $\max\lvert S\rvert \ll \varepsilon^{-1/6}Y^{1/9}X^{1/2}$ | proved modulo the pair $(1/6, 2/3)$; excision in range (iii) with $c = 1/4$ checked by h164 |
| **Theorem K**, every $Y$, $0 \le \eta < 1/27$ ($8/189$ Bourgain, $0.0417$ Huxley), $\delta' = \tfrac1{45} - \tfrac{3\eta}5 - \varepsilon$ (Farey route) | proved modulo the pair $(1/6, 2/3)$, Vaaler's construction and the written form of the $L^2$ step; the vertex law is not an input; refereed h164 (section 200); $22.2$ % of $\mu$ |""")
rep(r"""| Ceiling $X \le Y^{2/5}$ under the exponent-pair conjecture | derived; the top third of the band is out of reach of this route |""",
    r"""| Ceiling of the discrepancy route $X \le Y^{2/5}$ under the exponent-pair conjecture | derived; superseded as the ceiling of Theorem K |
| Ceiling of the Farey route $X \le Y^{4/9 - \varepsilon}$ ($\eta < 1/9$) under the conjectural pair $(0, 1/2)$; the $L^1$ factor $K_0$ is intrinsic | derived (7.6.6); the top third of the band is out of reach of both routes |""")

# 9. open items
rep(r"""3. *The ceiling.* Both bounds pay a power of $R$ against a discrepancy saving that itself fails above $\eta = 1/9$. A route that uses the exact formula without paying for the boundary (a direct exponential-sum treatment of $\mathbf 1[\{Y/x\} \ge 1 - \min_k(k^2\gamma_x + \|k\beta'_x\|)]$ in which the deciding offset is summed over as a variable, i.e. a sum over $(x, k)$ of a carry indicator with the smooth phase $Y/x - kY/x^2 + k^2Y/x^3$) is the natural next attempt; Theorem 1 makes the integrand explicit for the first time; it is open.""",
    r"""3. *The ceiling.* Both bounds of the discrepancy route pay a power of $R$ against a discrepancy saving that itself fails above $\eta = 1/9$. The route anticipated here in the second version (a direct exponential-sum treatment of $\mathbf 1[\{Y/x\} \ge 1 - \min_k(k^2\gamma_x + \|k\beta'_x\|)]$ with the offset $k$ summed as a variable) is the Farey route of Section 7.6: done, range $1/27$, ceiling $4/9$. What remains above $1/27$ is exponent-pair progress for the sums $S(r, R)$ of 7.6.4 with $\lvert r\rvert \le Y^{\eta}$, $\lvert R\rvert \le Y^{2\eta}$, or an estimate that beats the $L^1$ factor $K_0$ by using the arithmetic of the Farey points (7.6.6 shows a mean value over $k$ alone does not).""")
rep(r"""4. *The top of the band and the depth channel.* Above $X = Y^{2/5}$ the residue route cannot work even conjecturally.""",
    r"""4. *The top of the band and the depth channel.* Above $X = Y^{4/9}$ the residue route cannot work even conjecturally (above $Y^{1/3 + 1/27}$ it is conditional on better exponent pairs).""")
rep(r"""and the band between $Y^{2/5}$ and $Y^{4/9}$ is covered by neither route at present.""",
    r"""and the band between $Y^{1/3 + 1/27}$ and $Y^{4/9}$ is covered only conditionally (exponent pairs), the top third by neither route.""")
rep(r"""5. *Independence of the pair.* Both ranges depend on the exponent pair;""",
    r"""5. *Independence of the pair.* All three ranges depend on the exponent pair;""")
rep(r"""Open: a referee, and a closed form of the $[1, T]$ integral.""",
    r"""Then proved by [h154](../gap/h154/PROOF.md) (refereed [h156](../gap/h156/REPORT.md)) modulo the routine assembly of the vertex manuscript restricted to one arc and the recalled horocycle equidistribution, with a tent weight in statement (a); open: a closed form of the $[1, T]$ integral.
8. *The $L^2$ step of the Farey route* (item (c) of h159, Section 7.6.3): the bound $\|\tilde P - \binom N2\|_2^2 \ll \varepsilon\rho$ through the sup-norm of $\sum(V^+ - \mathbf 1)$ over the $K_0^2$ pair regions; h164 calls it plausible (Vaaler tails decay like $\delta^2/\mathrm{dist}^2$, the regions sit at spacing $\asymp 1/K_0^2$ in $\beta'$, the off-band sum is $O(\varepsilon^2)$) and asks for it in writing. Once written, the Farey range is proved modulo the pair and Vaaler alone.
9. *Second code for the pair measure and the triple majorant.* The pair measure $0.019750$ was reproduced by h164 with own code; a treatment of the triple term with its own majorant (seven forms) is routine and not written; Bourgain's pair constants are not worked out.""")

# 10. addendum
rep(r"""*Addendum (03:36 UTC).* Section 177's results""",
    r"""*Addendum 1 (03:36 UTC).* Section 177's results""")
out = out.rstrip('\n') + r"""

*Addendum 2 (04:50 UTC, h166).* The Farey route of [h159](../gap/h159/PROOF.md) (section 197 of the log) was refereed by [h164](../gap/h164/REPORT.md) (section 200) with independent code: the decomposition, the measures, the smoothing bookkeeping, the exponential sums and the range arithmetic all hold; the depth lemma, recalled by h159 from h149, is proved in h164 by angular ordering (reproduced in Lemma F2); three constants were corrected (Lemma F3's supremum $3/2$ for $1.155$, the frequency box $80K_0/(\varepsilon\rho)^2$ and the pair $L^1$ constant $4.2$ for $0.9$, the freezing shift $1.9\delta$ for "$\ll\delta$"), none changing the range. Theorem K's range is $\eta < 1/27$, proved modulo the pair $(1/6, 2/3)$, Vaaler's construction and the written form of the $L^2$ step (open item 8); the vertex law is not an input of this route. The ceiling statements $Y^{2/5}$ of the earlier versions refer to the discrepancy route only; the ceiling of Theorem K is now $Y^{4/9}$ under the conjectural pair, and the top third of the band remains out of reach.
"""
open('/tmp/claude-1000/s/369893850648/scratchpad/gapH166/THEOREM_K_26DEC.md', 'w', encoding='utf-8').write(out)
print(len(src.splitlines()), '->', len(out.splitlines()))
