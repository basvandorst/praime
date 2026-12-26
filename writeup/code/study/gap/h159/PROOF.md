# Theorem K by the Farey route: the vertex event as a bounded-depth union of untilted triangles, and the range $\eta < 1/27$

Fork h159, loops 1007–1012, 26 Dec 2026, 04:22–04:35 UTC. Unrefereed. Files: `farey_ie.py` (+ `.json`, `.log`), `l1_triangle.py` (+ `.json`, `.log`), `ranges.py` (+ `.json`, `.log`).

Labels: *proved* (complete here or in the cited file), *recalled* (literature), *computed* (numerics here), *sketched* (argument given, constants and routine steps not written out).

## 0. Result

Setting as in THEOREM_K_26DEC.md: $Y$ any integer, block $X < x \le 2X$ with $X = Y^{1/3 + \eta}$, $\gamma = Y/x^3$, $\rho(\gamma) = \int_0^1 m(\beta)\,d\beta$, $m(\beta) = \min_{k \ge 1}(k^2\gamma + \|k\beta\|)$, and (h133, h139/h147) $L_x = 1$ iff $t_x := 1 - \{Y/x\} \le m(\{Y/x^2\})$.

**Theorem (sketched; proved modulo the lemmas listed in section 7).** For $0 \le \eta < 1/27$,
$$\sum_{X < x \le 2X}L_x(Y) = \sum_{X < x \le 2X}\rho(\gamma_x)\,\bigl(1 + O(Y^{-\delta^{\prime} + \varepsilon})\bigr), \qquad \delta^{\prime} = \frac1{45} - \frac{3\eta}{5},$$
for every integer $Y$, with van der Corput's exponent pair $(1/6, 2/3)$ as the only analytic input. With Bourgain's pair $(13/84, 55/84)$ the range is $\eta < 8/189 = 0.0423$; with the conjectural pair $(\varepsilon, 1/2 + \varepsilon)$ it is $\eta < 1/9$, i.e. $X \le Y^{4/9 - \varepsilon}$, the ceiling of this route.

Against the manuscript: the range grows from $\eta < 1/51$ ($11.8$ % of the band in log measure) to $\eta < 1/27$ ($22.2$ %); the piece count $P \ll R^{4/3}$ and Bound B no longer enter, so the ceiling moves from $Y^{2/5}$ to $Y^{4/9}$. The target $X \le Y^{4/9 - \varepsilon}$ of the brief is reached only with the conjectural pair: the reason is in section 6.

## 1. The exact decomposition (proved)

Write $t = 1 - \alpha$, $\alpha = \{Y/x\}$, $\beta^{\prime} = \{Y/x^2\}$. By Lemma D (h139, refereed h147) $m(\beta^{\prime}) \le T_0 := (3/2)^{2/3}\gamma^{1/3}$, so $L_x = 1$ forces $t \le T_0$ and
$$L_x = \mathbf 1[t \le T_0] - \mathbf 1[t \le T_0,\ t > m(\beta^{\prime})], \qquad \{t > m(\beta^{\prime})\} = \bigcup_{k \ge 1}E_k, \quad E_k = \{\|k\beta^{\prime}\| < t - k^2\gamma\}.$$
$E_k$ is non-empty only for $k < K_0 := (3/2)^{1/3}\gamma^{-1/3}$. Each $E_k$ is the union over $j$ of the events $E_{k,j} = \{|k\beta^{\prime} - j| < t - k^2\gamma\}$, an interval of width $2(t - k^2\gamma)/k$ around the Farey point $j/k$.

**Lemma 1 (multiples are redundant; proved).** If $(k, j) = (dk^{\prime}, dj^{\prime})$ with $d \ge 2$ then $E_{k,j} \subset E_{k^{\prime}, j^{\prime}}$: from $d|k^{\prime}\beta^{\prime} - j^{\prime}| < t - d^2k^{\prime 2}\gamma$ follows $|k^{\prime}\beta^{\prime} - j^{\prime}| < t/d - dk^{\prime 2}\gamma \le t - k^{\prime 2}\gamma$. Hence the union over all $(k, j)$ equals the union over primitive $(k, j)$, $\gcd(k, j) = 1$, $k \ge 1$.

**Lemma 2 (depth at most 3; proved modulo a recalled lemma).** The primitive $(k, j)$ with $(t, \beta^{\prime}) \in E_{k,j}$ are the primitive lattice points with $k \ge 1$ in the convex symmetric body $B_t = \{(k, n): k^2\gamma + |n - k\beta^{\prime}| < t\}$ of area $\frac83t^{3/2}\gamma^{-1/2} < 4$ for $t < T_0$. A convex symmetric body of area $< 4$ contains at most $3$ pairs $\pm v$ of primitive points (h149, verdict 3: the extremal case is the octagon of area $4$; recalled). So the number $N(t, \beta^{\prime})$ of primitive $(k, j)$ with the event is at most $3$, and
$$\mathbf 1[N \ge 1] = N - \binom N2 + \binom N3 \quad\text{exactly.}$$
Note that without primitivity the depth is unbounded: at $\beta^{\prime} = 0$ every $k < K_0$ has the event (measured maximal all-$(k,j)$ depth $114$ and $525$ against $K_0 = 115, 532$; `farey_ie.json`).

**Lemma 3 (overlaps are Farey neighbours; proved).** Two primitive events $E_{k,j}$, $E_{k^{\prime}, j^{\prime}}$ overlap at level $t$ only if $D := |kj^{\prime} - k^{\prime}j|$ satisfies $D/(kk^{\prime}) < (t - k^2\gamma)/k + (t - k^{\prime 2}\gamma)/k^{\prime}$, i.e. $D < (k + k^{\prime})\,t - \gamma kk^{\prime}(k + k^{\prime}) \le (k + k^{\prime})(T_0 - \gamma kk^{\prime})$. For $k = k^{\prime} = K$ the right side is $2K(T_0 - \gamma K^2) \le \frac{4}{3\sqrt3}K_0T_0 = 1.155$; the general case is no larger (the bound is increasing in each variable until the same turning point), so $D = 1$: every overlapping pair is a pair of Farey neighbours, and $k + k^{\prime} > 1/t \ge 1/T_0 = 0.763\,\gamma^{-1/3}$. Measured: all $818\,813$ ($818\,423$) overlapping pairs on the grid have $D = 1$, and $\min(k + k^{\prime}) = 77, 355$ against $1/T_0 = 76.3, 354.2$ at $\gamma = 10^{-6}, 10^{-8}$.

## 2. The measures (computed, with the exact values)

Grid of $4\cdot10^6$ points $\beta^{\prime}$ (random offset), exact algebra in $t$: with $m_{(1)} \le m_{(2)} \le m_{(3)}$ the primitive values $k^2\gamma + \|k\beta^{\prime}\|$ below $T_0$, $\int_0^{T_0}N\,dt = \sum_i(T_0 - m_{(i)})$, $\int\binom N2 = (T_0 - m_{(2)}) + 2(T_0 - m_{(3)})$, $\int\binom N3 = T_0 - m_{(3)}$, $\int\mathbf 1[N \ge 1] = T_0 - m_{(1)}$. All in units of $\gamma^{1/3}$:

| quantity | $\gamma = 10^{-6}$ | $\gamma = 10^{-8}$ | exact / asymptotic |
|---|---|---|---|
| $\rho = T_0 - \mid\bigcup E\mid$ | $0.69256$ | $0.69254$ | $c^{\prime} = 0.69254$ |
| union $\mid\bigcup E\mid$ | $0.61782$ | $0.61783$ | $T_0 - c^{\prime} = 0.61783$ |
| singles $\int N$ (primitive) | $0.63727$ | $0.63729$ | $\sum_k\frac{\varphi(k)}{k}(T_0 - k^2\gamma)_+^2 = 0.63727, 0.63729$; limit $\frac6{\pi^2}\cdot\frac8{15}(3/2)^{5/3} = 0.63729$ |
| pairs $\int\binom N2$ | $0.01974$ | $0.01975$ | |
| triples $\int\binom N3$ | $0.00029$ | $0.00029$ | |
| singles over all $(k, j)$ | $1.0397$ | $1.0464$ | $\sum_k(T_0 - k^2\gamma)_+^2 \to \frac8{15}(3/2)^{5/3} = 1.0485$ |
| max primitive depth | $3$ | $3$ | Lemma 2 |
| $\beta^{\prime}$-fraction with depth $\ge 2$ ($\ge 3$) at $t = T_0$ | $0.205$ ($0.011$) | $0.205$ ($0.011$) | |

The pointwise identity singles $-$ pairs $+$ triples $=$ union holds to machine precision (`identity_check` $= 0$), so the main term of the block law is $\sum_x\rho(\gamma_x)$ exactly as in Theorem K. The overlap correction pairs $-$ triples $= 0.0195\,\gamma^{1/3}$ is $3.1$ % of the singles and $2.8$ % of $\rho$. (h149's $0.0168/0.676 = 2.5$ % is a different quantity, $\mathbb E\max(F - 1, 0)$, the tail of the complement; both say the same: overlaps live only at $t > \gamma^{1/3}$, the top $24$ % of the strip.) The brief's "$1.05\,\gamma^{1/3}$ for the parts" is the all-$(k, j)$ sum; with primitivity the parts are $0.637$ and the overlaps small but not negligible: a $3$ % error is not the exact constant, so the pair and triple terms must be carried.

## 3. The band-limited approximation (sketched; standard lemmas)

Fix $\varepsilon \in (0, 1)$ and set $\delta = \varepsilon\rho$. Work on sub-blocks of relative length $\varepsilon/3$ in $x$, on which $\gamma$ varies by a relative $\varepsilon$ and $k^2\gamma$ by at most $\varepsilon T_0 \ll \delta$: freeze $\gamma$ at the sub-block centre; the change of each event is inside the smoothing error below. ($3/\varepsilon$ sub-blocks per dyadic block.)

**Singles.** For $k < K_0$ and $d \mid k$ (Möbius for primitivity, $\mathbf 1[\gcd(j, k) = 1] = \sum_{d \mid (j, k)}\mu(d)$):
$$N(t, \beta^{\prime}) = \sum_{k < K_0}\sum_{d \mid k}\mu(d)\sum_{j^{\prime}}\mathbf 1\bigl[\,|(k/d)\beta^{\prime} - j^{\prime}| < (t - k^2\gamma)/d,\ t \le T_0\bigr].$$
In the coordinates $(t, u)$, $u = (k/d)\beta^{\prime} - j^{\prime}$, the $(k, d)$ region is $\{d|u| < t - k^2\gamma,\ t \le T_0\}$: the intersection of three half-planes in the linear forms $w_\pm = du \mp t$ and $t$. Majorant: product of the three one-dimensional Vaaler majorants (each $\ge 0$, band-limited to $|\xi| \le 1/\delta$ in its own form); minorant: $V^-_1 + V^-_2 + V^-_3 - 2$. Both are trigonometric polynomials in $(t, u)$ with $|r| \le 3/\delta$, $|r^{\prime}| \le 2d/\delta$. Periodising in $j^{\prime}$ (Poisson) keeps the coefficients and turns $u$ into $(k/d)\beta^{\prime}$: the frequency in $\beta^{\prime}$ is $R = (k/d)r^{\prime}$, $|R| \le 2k/\delta \le 2K_0/(\varepsilon\rho)$. Error (majorant minus minorant, integrated over $(t, \beta^{\prime})$): $\delta\times$(edge lengths)$/k \times (k/d)$ Farey points $\asymp \varepsilon\rho^2/d$ per $(k, d)$; summed, $\le 2\varepsilon\rho^2K_0\zeta(2)\cdot\frac{6}{\pi^2} \approx 1.6\,\varepsilon\rho$ (using $\rho K_0 = 0.79$). $L^1$ norm: for a triangle the $L^1$ norm of the coefficients in the box is independent of the side and grows like $\log(1/\varepsilon)$: measured $3.2, 5.3, 8.4$ at $\varepsilon = 0.3, 0.1, 0.03$ for sides $0.04$ and $0.02$, and $3.2, 5.7$ for side $0.01$ (`l1_triangle.json`), i.e. $\approx 2.4\ln(1/\varepsilon) + 0.3$ (computed; the Vaaler version adds a constant). The tilt $d$ does not change this (the forms $du \mp t$ are smoothed at scale $\delta$ in their own variable). Total $L^1$ of the singles: $\sum_{k < K_0}2^{\omega(k)}\cdot O(\log(1/\varepsilon)) \ll K_0\log K_0\log(1/\varepsilon)$.

**Pairs and triples.** By Lemma 3 a pair is $(k, j), (k^{\prime}, j^{\prime})$ with $kj^{\prime} - k^{\prime}j = \pm1$. In the coordinates $(t, u, u^{\prime})$, $u = k\beta^{\prime} - j$, $u^{\prime} = k^{\prime}\beta^{\prime} - j^{\prime}$, the pair event is $\{|u| < t - k^2\gamma,\ |u^{\prime}| < t - k^{\prime 2}\gamma,\ t \le T_0\}$: five half-spaces in the linear forms $u \mp t$, $u^{\prime} \mp t$, $t$, all with unit coefficients, no tilt. Majorant: product of the five Vaaler majorants; minorant: sum minus $4$. Substituting and periodising in $(j, j^{\prime})$ gives trigonometric polynomials in $(t, \beta^{\prime})$ with $|r| \le 5/\delta$, $|R| \le 2(k + k^{\prime})/\delta \le 4K_0/(\varepsilon\rho)$. (Primitivity of each point by Möbius as above; the periodisation over all $(j, j^{\prime})$ reproduces exactly the pair indicator because the widths are below $1/2$, so the nearest integers are unique.) The same for triples with seven forms. Error: per pair piece $\asymp \delta\rho/k_{\min} \asymp \varepsilon\rho^2/K_0$ (edges of slope $k \approx K_0$), times about $0.3K_0^2$ pieces: $\asymp 2\varepsilon\rho$.

$L^1$ of the pair and triple terms. Termwise the pieces number $\asymp K_0^2$ and would cost $K_0^2\log^3$; instead bound the total: the sum $\tilde P$ of the pair majorants is a trigonometric polynomial with frequencies in the box $B = \{|r| \le 5/\delta,\ |R| \le 4K_0/(\varepsilon\rho)\}$, $|B| \approx 26\,K_0^3/\varepsilon^2$ (with $\rho K_0 = 0.79$), and $\|\tilde P\|_2^2 \le 2\int\binom N2{}^2 + 2\|\tilde P - \binom N2\|_2^2 \le 2\cdot3\cdot0.0197\rho + C\varepsilon\rho$ (the second by $\|V^+ - \mathbf 1\|_\infty\int(V^+ - \mathbf 1)$). Cauchy–Schwarz: $L^1(\tilde P) \le \sqrt{|B|\,\|\tilde P\|_2^2} \approx 0.9\,K_0/\varepsilon$. Triples likewise, smaller. So
$$L^1_{\rm total} \ll K_0\bigl(\log K_0\log(1/\varepsilon) + 1/\varepsilon\bigr).$$
The term $\sum_x\mathbf 1[t_x \le T_0]$ is a one-dimensional count with phase $rY/x$ only, $L^1 = O(\log(1/\varepsilon))$, and is dominated by everything below.

## 4. The exponential sums (sketched; standard)

Every fluctuation term is a combination of $S(r, R) = \sum_{x \in \text{sub-block}}e(rY/x + RY/x^2)$, $(r, R) \ne (0, 0)$, $|r| \le 5/(\varepsilon\rho) \approx 7K_0/\varepsilon$, $|R| \le 4K_0/(\varepsilon\rho) \approx 5K_0^2/\varepsilon$. With $f(x) = rY/x + RY/x^2$, $f^{(j)}(x) = (-1)^jj!\,rYx^{-j-1}\bigl[1 + (j + 1)R/(rx)\bigr]$. Three ranges:

(i) $|r| \ge 8|R|/X$: for $j \le 3$ the bracket lies in $[1/2, 3/2]$, so $f^{(j)} \asymp F/X^j$ with $F = |r|Y/X \ge Y/X \ge X$. The pair $(1/6, 2/3) = A(1/2, 1/2)$ needs exactly this control up to the third derivative: $|S| \ll (F/X)^{1/6}X^{2/3} = (|r|Y/X^2)^{1/6}X^{2/3} \le (7K_0Y/(\varepsilon X^2))^{1/6}X^{2/3} = (8/\varepsilon)^{1/6}\,Y^{1/9}X^{1/2}$, using $K_0 = 1.145\,X/Y^{1/3}$.

(ii) $|R| \ge 8|r|X$: $f^{(j)} \asymp |R|Y/X^{j+2}$, $F = |R|Y/X^2$, $F/X \le 5K_0^2Y/(\varepsilon X^3) \approx 6.6\,Y^{1/3}/(\varepsilon X)$: $|S| \ll (7/\varepsilon)^{1/6}Y^{1/18}X^{1/2}$, smaller than (i). When $F/X < 1/2$ (small $R$) Kusmin–Landau gives $|S| \ll X^3/(|R|Y) \le X^{1/2}$ for $X \le Y^{2/5}$, and for $X \le Y^{4/9}$ the bound $X^3/Y \le Y^{1/9}X^{1/2}$ still holds.

(iii) $|R|/(8X) < |r| < 8|R|/X$: $f^{\prime\prime}$ may vanish at $x_0 = -3R/r$ inside the block, where $f^{\prime\prime\prime}(x_0) = 2rY/x_0^4 \asymp \lambda := |R|Y/X^5 \ne 0$. Excise $|x - x_0| \le \Delta$ (cost $\Delta$), use the second-derivative test on dyadic shells $|x - x_0| \asymp 2^i\Delta$ where $|f^{\prime\prime}| \gg \lambda\,2^i\Delta$: $|S| \ll X^{3/2}\lambda^{1/2} + \lambda^{-1/3} \le 1.9\,Y^{1/6}/\varepsilon^{1/2} + \varepsilon^{1/3}X/Y^{1/9}$, both $\le Y^{1/9}X^{1/2}$ for $Y^{1/9} \le X \le Y^{4/9}$.

So $\max|S| \ll \varepsilon^{-1/6}Y^{1/9}X^{1/2}$ over a sub-block; summing the $3/\varepsilon$ sub-blocks of a dyadic block costs a factor $(3/\varepsilon)^{1/3}$ (the bound for a sub-block of length $\varepsilon X/3$ is $(F/X)^{1/6}(\varepsilon X/3)^{2/3}$).

## 5. The range (derived from sections 3 and 4)

Fluctuation of the block count $\le L^1_{\rm total}\cdot\max|S| \ll (K_0/\varepsilon)\,\varepsilon^{-1/2}\,Y^{1/9}X^{1/2}$, main term $\sum_x\rho(\gamma_x) \approx c^{\prime}Y^{1/3}\ln2$, smoothing error $\ll \varepsilon\rho X \asymp \varepsilon Y^{1/3}$. With $X = Y^{1/3 + \eta}$, $K_0 \asymp Y^{\eta}$:
$$\frac{\text{error}}{\text{main}} \ll \varepsilon + \varepsilon^{-3/2}\,Y^{\eta + 1/9 + 1/6 + \eta/2 - 1/3} = \varepsilon + \varepsilon^{-3/2}\,Y^{3\eta/2 - 1/18}.$$
Choosing $\varepsilon = Y^{-(1/18 - 3\eta/2)/(5/2)}$ gives relative error $Y^{-\delta^{\prime}}$ with $\delta^{\prime} = 1/45 - 3\eta/5$, positive iff $\eta < 1/27$. (`ranges.py`: for a pair $(k, l)$ the range is $\eta < (1 - k - l)/(3(1 - k + l))$: $1/27$ for $(1/6, 2/3)$, $8/189$ for $(13/84, 55/84)$, $1/9$ for $(0, 1/2)$; Theorem K's Bound A with Lemma D: $1/51$.)

Comparison with the discrepancy route of the manuscript: Bound A pays $\sqrt{\mathrm{Var}(a)\,D_N} \asymp \sqrt{K_0}\,\sqrt{D_N}$ with $D_N$ from Erdős–Turán–Koksma, which loses a square root twice; the Farey route pays the $L^1$ norm $K_0$ once and the exponential sums at full strength: relative error $Y^{3\eta/2 - 1/18}$ against $Y^{17\eta/14 - 1/42}$.

## 6. Why not $Y^{4/9}$ with $(1/6, 2/3)$: the obstruction (derived)

The factor $K_0 = 1.145\,X/Y^{1/3}$ in the $L^1$ norm is intrinsic, not an artefact of the decomposition: the boundary $t = m(\beta^{\prime})$ has about $K_0^2$ local minima (the Farey points with $k < K_0$), and the Fourier $L^1$ norm of a function with $N$ features at generic positions is of order $\sqrt N$ times that of one feature, here $K_0$. (Any band-limited approximation of $\Phi$ at the resolution the pieces need has $|B| \gg K_0^3$ frequencies and $\|\Phi\|_2^2 = \rho \asymp 1/K_0$; the decomposition realises the Cauchy–Schwarz value $\sqrt{|B|\rho} \asymp K_0$ up to $\varepsilon$-powers, while a direct de la Vallée-Poussin approximation in $\beta^{\prime}$ needs resolution $\varepsilon/K_0^2$ because $m$ is Lipschitz with constant $K_0$, and costs $K_0^{3/2}$.) With $L^1 \asymp K_0$ the requirement is $K_0\max|S| \ll Y^{1/3}$, i.e. $\max|S| \ll Y^{2/3}/X$: the exponent-pair bound $(Y^{2/3}/X)^kX^l$ meets it iff $\eta < (1 - k - l)/(3(1 - k + l))$. The brief's $L^1 = O(\log^2)$ for a single $k$ is right, but there are $K_0$ values of $k$ with distinct frequency supports ($R$ divisible by $k$), and no mean-value estimate over $k$ (large sieve in $k$) saves more than $\sqrt{K_0}$ while losing the $x$-cancellation (the off-diagonal in $x$ gives $X^2$). Section 7 of THEOREM_K_26DEC.md ("the exponent pair cannot equidistribute above $Y^{2/5}$") is thus superseded: the ceiling of the Fourier route is $Y^{4/9}$ (conjectural pair), the piece count plays no role, and what stops $(1/6, 2/3)$ at $1/27$ is the product of the two exponents $k/3 + l/3$ against the $L^1$ factor $Y^{\eta}$.

## 7. What is proved, what a referee must check

Proved here: Lemma 1 (multiples redundant), Lemma 3 (overlaps are Farey neighbours, $D = 1$, $k + k^{\prime} > 1/t$), the inclusion–exclusion identity for depth $\le 3$, the mean identity singles $-$ pairs $+$ triples $= T_0 - \rho$ (pointwise algebra, checked), the exponent arithmetic of section 5.
Recalled: Lemma D and Theorem 1 of h139 (refereed h147); at most $3$ primitive pairs in a convex symmetric body of area $< 4$ (h149, verdict 3); Vaaler's majorant/minorant; the exponent pair $(1/6, 2/3)$ with its derivative conditions; the second-derivative test.
Computed: the measures of section 2 at two $\gamma$; the $L^1$ norms of section 3 for triangles; the depth check on $8\cdot10^6$ points.
Sketched, to be written out for "proved": (a) the Vaaler construction for the tilted Möbius terms (forms $du \mp t$) with its error constant; (b) the periodisation step for pairs over all $(j, j^{\prime})$ including the Möbius factors for both points; (c) the $L^2$ error bound used in the Cauchy–Schwarz step, with the pointwise bound on majorant minus indicator; (d) the excision in range (iii), in particular that $f^{\prime\prime\prime} \asymp \lambda$ on $|x - x_0| \le cX$; (e) the sub-block freezing of $\gamma$ (its effect is a shift of each region by at most $\varepsilon T_0$, inside the smoothing error); (f) the constants in the exponent-pair bound for the perturbed monomial class of ranges (i) and (ii).
Not done: a second-independent computation of the pair measure; the triple term's own majorant (treated like the pairs); Bourgain's pair constants.

Honest label for the theorem of section 0: derived (every step standard or checked, none written to referee standard); if the six items above hold as stated, proved modulo $(1/6, 2/3)$ and the recalled convex-body lemma, for every integer $Y$ and $0 \le \eta < 1/27$.
