# gapH130: the increment structure of $V(Y)$ in $Y$ (loops 851–856, hand-off)

Object: $V(Y)$ = vertices of the lower hull of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$, $z < x \le A$ with $z = \mathrm{round}(Y_0^{1/3})$, $A = \lfloor\sqrt{Y_0}\rfloor$ **fixed within a run** ($z = 464, A = 10^4$ at $Y_0 = 10^8$; $z = 1000, A = 31622$ at $10^9$), so the band does not move. Files: `PREDICTION.txt` (sha256 in `REGISTERED.sha256`, 23:48 UTC, before any run), `incr.py` (sequential hits, 3000 consecutive $Y$ at $10^8$ and $10^9$, `incr_*.json`, `run_*.log`), `analyze.py` (`ana_*.json`), `classify.py` (`class_*.json`, `class_*.log`).

## 1. Lemma 1 (proved): hits are the band divisors of $Y + 1$, and they sit on the curve

$\lfloor (Y + 1)/x\rfloor = \lfloor Y/x\rfloor + [x \mid Y + 1]$, so $b^+(x)$ moves (up by $1$) iff $x \mid Y + 1$. When $x \mid m := Y + 1$, before the raise $b^+(x) = (x, m/x)$ lies **on** the curve $xy = m = Y + 1$, the lowest lattice point of the region $xy > Y$ in its column, and a lattice point on a strictly convex curve bounding the region is a vertex of the hull. Checked: $9024/9024$ hits on the curve at $10^8$, $6688/6688$ at $10^9$; every hit was at a vertex (`frac_vertex = 1.0` in every octave).

Hence
$$V(Y) - V(Y_0) = \sum_{Y_0 < m \le Y}\ \sum_{x \mid m,\ z < x \le A} c(x, m),$$
with $c(x, m)$ the change of the vertex count when $b^+(x)$ is raised by $1$, the raises of one $m$ applied sequentially in increasing $x$. The total for one $m$ is order-free (the hull after all raises is the hull at $Y = m$); only the attribution to the individual divisors depends on the order. Mean hits per integer: $3.008$ vs $\ln(A/z) = 3.070$ at $10^8$, $3.336$ vs $3.454$ at $10^9$ (2 % and 3.4 % low; the sample of 3000 integers has standard error about $0.04$).

## 2. Lemma 2 (proved): a raise never destroys another vertex; it destroys itself and creates $0$–$3$ neighbours

Let $f$ be the lower envelope before the raise and $f'$ after. Raising one point gives $f' \ge f$ pointwise. If $q \ne x$ is a vertex of $f$, then $f'(q) \le$ the height of $q$ $= f(q) \le f'(q)$, so $q$ is on $f'$; and from $f' \ge f$ with equality at $q$, the left derivative of $f'$ at $q$ is $\le$ that of $f$ and the right derivative is $\ge$, so the corner at $q$ is preserved. **Proved.** The raised point can stop being a vertex (it does in 97 % of hits), and new vertices can appear only among points that lie on the new envelope between the hull neighbours of $x$. Classes $(\text{stayed}, \#\text{new}, \#\text{lost others})$:

| class | $10^8$ (9024 hits) | $10^9$ (6688 hits) | change |
|---|---|---|---|
| left, 1 new | 4722 (52.3 %) | 3557 (53.2 %) | $0$ |
| left, 0 new | 2088 (23.1 %) | 1526 (22.8 %) | $-1$ |
| left, 2 new | 1903 (21.1 %) | 1399 (20.9 %) | $+1$ |
| stayed, 0 new | 137 | 93 | $0$ |
| stayed, 1 new | 101 | 64 | $+1$ |
| stayed, 2 new | 69 | 46 | $+2$ |
| left, 3 new | 4 | 3 | $+2$ |
| any other vertex lost | 0 | 0 | |

So $c(x, m) = N_x - 1 + S_x$ with $N_x \in \{0, 1, 2, 3\}$ the number of new vertices and $S_x \in \{0, 1\}$ the survival of $x$; values $\{-1, 0, +1, +2\}$ with frequencies $0.23, 0.54, 0.22, 0.008$ at both scales. New vertices appear at relative distance $|x' - x|/x$ of median $0.0010$ ($10^8$) and $0.00048$ ($10^9$), i.e. about one local edge length ($\asymp x^{1/2}Y^{-1/2}\cdot$const in relative terms), left and right equally ($51$ %, $50$ % right).

## 3. Registered predictions and outcomes

| | prediction | outcome |
|---|---|---|
| P1 | hits/integer within 3 % of $\ln(A/z)$ | $-2.0$ %, $-3.4$ %: borderline |
| P2 | changes in $\{-1, 0, 1\}$ in $\ge 99$ %; zero fraction 50–80 % | $99.2$ %, $99.3$ %; zeros $53.8$ %, $54.7$ %: **holds** |
| P3 | mean change per hit $\lvert\cdot\rvert \le 0.02$ | $0.0069 \pm 0.0073$, $0.0033 \pm 0.0069$: **holds** (exact constraint: $\mathbb E[\text{hits}]\,\mathbb E[c] = d\mu/dY = \mu/(3Y) \approx 2.5\cdot10^{-6}$) |
| P4 | vertex hits negative-biased, non-vertex hits positive | vacuous: every hit is a vertex (Lemma 1); the per-octave mean is $0.000$–$0.010$ everywhere |
| P5 | increments negatively autocorrelated at lags 1–100 | **refuted**: $\sum_{k \le 100}\rho_k = +0.44$ ($10^8$), $+0.58$ ($10^9$); $\sum_{k \le 10} = +0.02, +0.05$; individual $\rho_k$ for $k \le 10$ all within $\pm 0.05$ |
| P6 | increment variance 0.7–0.9 | **refuted**: $1.72$, $1.74$ (per hit $\approx 0.45$–$0.5$ times $3.0$–$3.3$ hits; the variance of $\Delta V$ given $k$ hits grows as $0.55, 1.05, 1.39, 2.16$ for $k = 1..4$: hits within one integer act independently) |
| P7 | sign of a nonzero change not predictable from $m \bmod (x \pm 1)$ above 55 % | $0.564, 0.549$ ($x + 1$), $0.549, 0.549$ ($x - 1$) with the best of 19 thresholds: **essentially holds** (base rate $0.50$); from "was a vertex": $0.50$ (vacuous) |

Random-walk test, $\mathrm{Var}(V(Y + L) - V(Y))/L$: at $10^8$: $1.72, 1.70, 1.72, 1.96, 2.64, 2.43, 0.98$ for $L = 1, 3, 10, 30, 100, 300, 1000$; at $10^9$: $1.74, 1.74, 1.78, 2.04, 2.81, 3.86, 4.53$. So the increments are **positively** correlated out to lags of order $0.3\,Y^{1/3}$ (the ratio grows by $1.5$–$2.6$) and the mean reversion of section 154 sets in only beyond that ($10^8$: ratio back to $0.98$ at $L = 1000 \approx 2Y^{1/3}$; at $10^9$ the run of 3000 is too short to see it). Memory at the same position: for a nonzero change $c$ at $x$, the mean of $c \cdot c'$ over later nonzero changes within $|x' - x| \le 0.002x$ is $+0.83$ ($10^8$) and $+0.31$ ($10^9$) at lag $\le 10$, $+0.32$, $+0.21$ at lag $\le 100$, and $+0.07$, $-0.36$ at lag $\le 1000$; at $|x' - x| \le 0.05x$ all these are within $\pm 0.08$. **Mechanism (computed, not derived):** a hit that creates two vertices leaves a locally tight hull where the next hit nearby again tends to create two (and a hit that creates none leaves a slack hull where the next creates none): short-range positive memory in the local geometry; mean reversion is the long-range effect that the local hull cannot stay tight or slack forever (the mean number of vertices per unit $\ln x$ is fixed).

Discrepancy to resolve (outside my scope): section 154 (h119) reports step sd $0.85$–$0.90$ and "step variance about $0.75$"; here the per-integer increment variance is $1.72$–$1.74$ at a fixed band, with exact sequential hulls (the incremental $b$ equals $\lfloor m/x\rfloor + 1$ exactly). One of the two uses a different step definition; the random-walk ratio here starts at $1.7$ and grows, while h119 reports saturation at lag 300.

## 4. Task C: $V - \mu$ as a signed, hull-weighted divisor sum (derived)

$$V(Y) - V(Y_0) = \sum_{z < x \le A}\ \sum_{Y_0 < m \le Y,\ x \mid m} c(x, m),\qquad c(x, m) = N_x(m) - 1 + S_x(m) \in \{-1, 0, 1, 2\},$$
against $D(Y) - D(Y_0) = \sum_x \sum_{x \mid m} 1$ for the Dirichlet divisor problem (restricted to the band). Both are divisor sums over consecutive integers; the divisor problem has weight $1$ on every hit and its fluctuation $\Delta(Y) \ll Y^{\theta}$ ($\theta = 131/416$, recalled) comes from the lattice-point geometry of the hyperbola alone. Here the weight has mean $\approx 0$ (the hull replaces each destroyed vertex by $0.98$ new ones on average), and $V - \mu$ is the accumulated sum of the zero-mean weights: $\mathrm{Var}(V - \mu) \asymp T^2 = Y^{1/3}$ requires that the $\asymp Y^{1/3}\ln$ weights $c - \bar c$ along a window of length $Y^{1/3}$ behave like a correlated random walk with $\sum_k \rho_k$ of order one (measured $+0.5$ out to $0.3\,Y^{1/3}$ and negative beyond), not like the divisor problem's structured oscillation.

What a pointwise bound $|V(Y) - \mu(Y)| = o(\mu)$ for every $Y$ would need in this formulation: for every $Y$ and every $L \asymp Y^{1/3}$, cancellation of $\sum_{Y - L < m \le Y}\sum_{x \mid m} (c(x, m) - \bar c)$ to $o(Y^{1/3}\ln Y)$, where $c(x, m)$ is a function of the local hull at $x$, i.e. of the residues $m \bmod x'$ for $|x' - x| \lesssim$ a few edge lengths ($\asymp x^{3/2}Y^{-1/2}$ in absolute terms, median relative distance $0.001$ at $10^8$). The known structure of $\Delta(Y)$ does not transfer: its weights are constant, ours are hull-dependent signs that the residues $m \bmod (x \pm 1)$ do not predict (55 %), and a transfer would need $c(x, m)$ to be a function of $m$ modulo small quantities, which the data refute at the first order. The every-$Y$ constant is therefore a statement about a weighted divisor sum whose weights are determined by the joint residues of $m$ modulo a short window of consecutive moduli near each divisor $x$ of $m$: the natural tool is the joint equidistribution of $(m \bmod x')_{x' \approx x}$ for the integers $m$ in a window that are divisible by $x$, i.e. of $(jx \bmod x')$ for $j$ in a short range, which is a Beatty/Kronecker question in the ratios $x/x'$ with $x' - x$ small: $jx \bmod (x + d) \equiv -jd \bmod (x + d)$, so for $|d| \le D$ the residues are the linear sequences $-jd$ modulo $x + d$, structured (not random) and periodic in $j$ with period $(x + d)/\gcd(d, x + d)$. This is the exact object; whether it carries a proof is open. Label: derived (the representation), computed (all numbers), proved (Lemmas 1 and 2).

Clock at the end of the work: 23:54 UTC.
