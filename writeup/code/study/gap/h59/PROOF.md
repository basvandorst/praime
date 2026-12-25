# gapH59: the hull law at integer and at prime $Y$ (loops 507–511, fork, hand-off)

Object (h36/h57 convention): $P(Y)$ = lower convex hull of $S(Y) = \{(a, \lfloor Y/a\rfloor + 1) : a \in (z, A]\}$, $z = Y^{0.41}$, $A = \sqrt Y$; $V(Y)$ its number of vertices; law $\mu(Y) = c'Y^{1/3}\ln(A/z)$, $c' = 2^{1/3}\cdot 2I/\pi^2 = 0.6925$. Direction $(q, p')$, $n = qp'$, $h_v = 2\sqrt n$, $r = \sqrt Y$, tangent value $G_v = rh_v = 2\sqrt{nY}$, $\lambda_v = 2n^{3/2}/\sqrt Y = \kappa_v|u_v|^3$, $s_v = (p'^{-1} \bmod q)/q$, $T := Y^{1/6}$, $D := \#\{\text{directions with } \lambda \in [\varepsilon_0, \Lambda]\} \asymp Y^{1/3}\ln(A/z)$.

Status of the inputs used: the real-$Y$ mean theorem (sections 70, 72, 73, 89) and the real-$Y$ almost-all theorem (section 89 = h49 with the hyperbola substitutions) are "proved modulo routine assembly"; everything below inherits that label where it uses them.

## 1. Integer $Y$: the same theorems, two substitutions (proved modulo routine assembly)

Section 89 excluded integer $Y$ by analogy with section 79. The analogy is wrong for the hyperbola: section 79's obstruction is the integer *radius*, where one step moves $G_v = r|v|$ by $|v| \gg 1$ (a Kronecker rotation at scale $n^{-1/2}$). For the hyperbola a step $Y \to Y + 1$ moves
$$\Delta G_v = 2\sqrt n\,(\sqrt{Y + 1} - \sqrt Y) = \frac{h_v}{2r}\,(1 + O(1/Y)) =: \delta_v \asymp \frac{T}{R} \asymp Y^{-1/3} \ll 1,$$
the $N = r^2$ situation of section 79, which was there "covered by the real theorem". The two places where the parameter enters are the per-direction equidistribution (mean theorem) and the pair phases (second moment).

**Window.** Integers $Y \in [Y_0, Y_0 + H_Y]$, $R = \sqrt{Y_0}$, $H := H_Y/(2R)$. The real theorems need $H \to \infty$, $H = o(R^{1/3})$, i.e.
$$H_Y/\sqrt{Y_0} \to \infty, \qquad H_Y = o(Y_0^{2/3}).$$

**Lemma 1 (sampled Riemann sum; replaces h41 Lemma 3 for integer $Y$).** Fix a direction $v$ with $\lambda_v \in [\varepsilon_0, \Lambda]$. The pair $(\varphi, \theta_0) = (\{G_v\}, \{\lfloor G_v\rfloor s_v + \text{drift}\})$ over the integers $Y$ of the window is equidistributed on $\mathbb T^2$ with discrepancy
$$\ll \frac{q}{h_vH} + \delta_v + \frac{1}{M}, \qquad M = \#\{\text{integers in the window}\} = H_Y,$$
uniformly in $v$. *Proof.* Over real $r$ the pair is a function of $G$ alone (the drift $G/(2n) = \sqrt{Y/n}$ moves by $O(H/T) = o(1)$ over the window and is frozen, as in h57 §1); as $G$ runs over an interval of length $\Lambda_G = h_vH$, $\lfloor G\rfloor$ runs over $\Lambda_G$ consecutive integers and $\lfloor G\rfloor s_v \bmod 1$ has exact period $q$ (denominator of $s_v$), so the real-parameter measure of $\{G : (\varphi, \theta_0) \in B\}$ is $\Lambda_G|B| + O(q + 1)$ for every box $B$ (h41 Lemma 3 for the hyperbola; $q \le \sqrt n \ll h_v$, so the error is $O(q/\Lambda_G) = O(q/(h_vH))$ relative). The integer parameter samples $G$ at a mesh $\delta_v(Y)$ that varies by a factor $1 + O(H_Y/Y_0)$ over the window, with $G$ monotone in $Y$ and $\delta_v < 1$: in each unit interval of $G$ the samples number $1/\delta_v + O(1)$, $\lfloor G\rfloor$ is constant, and $\{G\}$ is sampled at mesh $\delta_v$, so the number of samples with $\{G\} \in I$ is $|I|/\delta_v + O(1)$ for every interval $I$. Summing over the $\Lambda_G$ unit intervals: $\#\{Y : (\varphi, \theta_0) \in B\} = (\Lambda_G|B| + O(q))/\delta_v + O(\Lambda_G)$, against $M = \Lambda_G/\delta_v\,(1 + o(1))$. Divide. $\square$

With $H \to \infty$, $\delta_v \asymp Y^{-1/3}$ and $q/h_v \le 1/2$ the discrepancy is $o(1)$ uniformly over the $\lambda$-range, and h41's Lemmas 1, 2, 4, 5, 6 do not see the parameter. Hence:

**Theorem 1a (mean over integers).** For $H_Y/\sqrt{Y_0} \to \infty$, $H_Y = o(Y_0^{2/3})$: $\frac1{H_Y}\sum_{Y_0 \le Y < Y_0 + H_Y} V(Y) = \mu(Y_0)(1 + o(1))$. [proved modulo routine assembly]

**Lemma 2 (pair phases; replaces the window integral of h49 Lemma 2).** For two modes $(v, k)$, $(w, l)$ with $|k|, |l| \le Q$, the integer-window average of $e\bigl(k\cdot(G_v, s_vG_v) - l\cdot(G_w, s_wG_w)\bigr) = e(2c\sqrt Y)$, $c := (k_1 + k_2s_v)\sqrt n - (l_1 + l_2s_w)\sqrt{n'}$, is $\ll \min(1, 1/(H|c|))$, the same bound as for the real window. *Proof.* $f(Y) = 2c\sqrt Y$ has $f'(Y) = c/\sqrt Y$ monotone with $|f'| \le 8QT/\sqrt{Y_0} \le 1/2$ for $Q \le T^2/16$, so $\|f'\| = |c|/\sqrt Y \ge |c|/(2R)$ on the window and Kusmin–Landau gives $|\sum_Y e(f(Y))| \ll R/|c|$; a smooth window weight is removed by partial summation (bounded variation). Divide by $H_Y = 2RH$. $\square$

Since h49 Lemma 2 (resonance condition) and Lemma 3 (resonant pairs are $o(D^2)$: a count over frequencies, blind to the parameter; for the hyperbola the substitutions of section 89) are untouched, h49's proof runs verbatim with Lemma 2 in place of the window integral:

**Theorem 1b (almost all integers).** For $H_Y/\sqrt{Y_0} \to \infty$, $H_Y = o(Y_0^{2/3})$ and every $\delta > 0$: $\#\{Y \in [Y_0, Y_0 + H_Y] \cap \mathbb Z : |V(Y)/\mu(Y) - 1| > \delta\} = o(H_Y)$; equivalently $\operatorname{Var}_{\rm int}V := \frac1{H_Y}\sum_Y (V(Y) - \bar V)^2 = o(\mu^2)$. [proved modulo routine assembly] With h49's explicit bounds (Koksma loss $Q^{-1/4}$, resonant pairs $\ll Q^5T^{-1/12}D^2$) the variance even has a power saving, $\operatorname{Var}_{\rm int}V \ll \mu^2\,T^{-1/252}$; only $o(\mu^2)$ is used below.

## 2. Theorem L for the hyperbola arc (proved; elementary)

**Theorem L$_{\rm hyp}$.** For every $\varepsilon_0 \in (0, 1)$ there are $\eta, \Lambda, M_0$ depending only on $\varepsilon_0$ such that for all large $Y$ and all $0 < \Delta \le \Delta_0(Y) := Y^{1/3}/\mathcal D(Y)$, where $\mathcal D(Y) := \max_{m \le 2Y} d(m) = Y^{o(1)}$,
$$|V(Y + \Delta) - V(Y)| \le \varepsilon_0\,Y^{1/3}\ln Y .$$
In particular the bound holds for $\Delta = Y^{1/3 - \varepsilon}$, any fixed $\varepsilon > 0$, and $\varepsilon_0 Y^{1/3}\ln Y = (\varepsilon_0/0.09)\,\mu(Y)/c'$ is $O(\varepsilon_0)\mu(Y)$.

*Proof.* Let $K = \{(x, y) : x \in (z, A],\ xy > Y\}$ and $K' = \{xy > Y + \Delta\} \subset K$, both convex (epigraphs of $Y/x$, $(Y + \Delta)/x$); $P = P(Y)$ and $P' = P(Y + \Delta)$ are the lower hulls of $K \cap \mathbb Z^2 \supset K' \cap \mathbb Z^2$; $N := (K \setminus K') \cap \mathbb Z^2 = \{(a, m) : a \in (z, A],\ Y < am \le Y + \Delta\}$. Vertices of a lower hull $=$ edges $=$ primitive downward edge normals, so it suffices to bound the edges of $P$ not of $P'$ ("gained" in passing from $K'$ to $K$) and the edges of $P'$ not of $P$ ("lost").

*Step 0 (entering points).* Every $(a, m) \in N$ has $m' := am \in (Y, Y + \Delta]$ and $a \mid m'$, so $|N| \le \sum_{Y < m' \le Y + \Delta} d(m') \le \Delta\,\mathcal D(Y) \le Y^{1/3}$ by the choice of $\Delta_0$. (With Shiu's theorem $\sum_{Y < m \le Y + \Delta} d(m) \ll \Delta\ln Y$ for $\Delta \ge Y^{\epsilon}$ [recalled, high] one may take $\Delta = cY^{1/3}$ with $c = c(\varepsilon_0)$ instead; not needed.)

*Steps 1–2 (convexity; h51 verbatim for nested convex sets).* Gained edges $\le 2|N|$, each with a vertex of $P$ in $N$ as endpoint. A lost edge normal $u$ has $h_P(u) > h_{P'}(u)$ (else its supporting line, carrying $\ge 2$ points of $P' \subset P$, would be an edge of $P$), realised by a vertex $z$ of $P$ with $\langle u, z\rangle > h_{P'}(u)$; $z \notin P' \supseteq \operatorname{conv}(K' \cap \mathbb Z^2)$ gives $z \in N$.

*Ranges.* Split the lost normals by $\lambda_u = 2n^{3/2}/\sqrt Y$ ($n = qp'$ of the edge direction):

- *Small, $\lambda_u < 2\eta^2$, i.e. $n < \eta^{4/3}Y^{1/3}$:* at most the number of primitive $(q, p')$ with $qp' < \eta^{4/3}Y^{1/3}$ and $1 \le p'/q < Y^{0.18}$, which is $\le \sum_{n < \eta^{4/3}Y^{1/3}} d(n) \le C\eta^{4/3}Y^{1/3}\ln Y$.
- *Large, $\lambda_u > 2\Lambda$, i.e. $n > \Lambda^{2/3}Y^{1/3}$:* an edge of $P'$ with direction $(q, p')$ spans $\Delta x \ge q$. Cut the band into dyadic sub-bands $x \in (X, 2X]$; there the slope is $p'/q = Y/x_\ast^2 \in [Y/(4X^2), Y/X^2]$, so $q = \sqrt{n/(p'/q)} \ge \sqrt n\,X/\sqrt Y \ge \Lambda^{1/3}Y^{1/6}X/\sqrt Y$. The edges of the sub-band have disjoint $x$-projections inside $(X, 2X]$, so their number is $\le X/q_{\min} \le \Lambda^{-1/3}Y^{1/3}$; over the $\le \log_2(A/z) + 1 \le 0.13\ln Y$ sub-bands: $\le 0.13\,\Lambda^{-1/3}Y^{1/3}\ln Y$.
- *Middle, $2\eta^2 \le \lambda_u \le 2\Lambda$:* Steps 3–6 below.

*Step 3 (depth, local).* For a primitive normal $u$ with $|u| = t$ and tangent point $x_u$ (where the curve's normal is $u$), let $\kappa_u$ be the curvature there; the lattice lines with normal $u$ are spaced $1/t$ and the chord of $K$ at normal depth $d$ below the tangent has length $2\sqrt{2d/\kappa_u}\,(1 + o(1))$ as long as the chord is short compared with $x_u$ (curvature then varies by $1 + O(\text{chord}/x_u)$). A chord of length $\ge 2t$ on a lattice line of primitive direction $u^\perp$ holds $\ge 2$ lattice points, so the supporting line of $P$ has depth
$$d_u \le \frac{\kappa_u t^2}{2}(1 + o(1)) + \frac1t = \frac{1}{t}\Bigl(\frac{\lambda_u}{2}(1 + o(1)) + 1\Bigr), \qquad \lambda_u = \kappa_ut^3 .$$
Chord check: $\sqrt{2d_u/\kappa_u} \le t\sqrt{1 + 2/\lambda_u} \le t\,(1 + \eta^{-1})$ and $t \asymp p' = \sqrt{n\cdot p'/q} \le \sqrt{2\Lambda^{2/3}Y^{1/3}\cdot Y^{0.18}} \ll Y^{0.26} \ll Y^{0.41} \le x_u$; so the chord is $o(x_u)$ and the $1 + o(1)$ is justified.

*Step 4 (visibility, local).* $\partial K'$ lies at normal distance $\Delta_\perp(x) = \Delta/|\nabla(xy)| = \Delta/\sqrt{x^2 + y^2} \le \Delta x/Y$ inside $\partial K$. A point $z \in N$ beyond the supporting line of $P'$ in direction $u$ (depth $d_u'$ of $P'$) lies within normal depth $\Delta_\perp + d_u'$ of the tangent to $\partial K$ at $x_u$, so the normal angle $\alpha$ between $u$ and the curve normal at $z$'s foot satisfies, by the local parabola comparison (h51 Step 4 with $1/r \to \kappa_u$),
$$\alpha^2 \le C\,\kappa_u\,(\Delta_\perp + d_u')\,(1 + o(1)),$$
the arc of normal angle $\alpha$ around $x_u$ having length $\alpha/\kappa_u \ll \sqrt{d_u'/\kappa_u} \ll t(1 + \eta^{-1}) = o(x_u)$ as in Step 3, so one curvature serves.

*Affine bookkeeping.* On the arc, $\kappa_u = (2Y/x^3)(1 + Y^2/x^4)^{-3/2} = 2x^3Y^{-2}(1 + o(1))$ (slope $\ge 1$ in the band, $Y/x^2 \ge 1$; the factor is exact to $1 + O(x^4/Y^2) = 1 + O(Y^{-0.36})$... for $x \le \sqrt Y$ the factor $(1 + Y^2/x^4)^{-3/2}\cdot(Y^2/x^4)^{3/2} \in [2^{-3/2}, 1]$; it is a bounded factor, absorbed in $C$). With $\kappa_u^{1/3} \asymp x_u/Y^{2/3}$:
$$\frac{\Delta_\perp}{\kappa_u^{1/3}} \asymp \frac{\Delta x_u/Y}{x_u/Y^{2/3}} = \frac{\Delta}{Y^{1/3}} \le 1, \qquad \frac{d_u'}{\kappa_u^{1/3}} \le \frac{\lambda_u/2 + 1}{t\kappa_u^{1/3}} = \frac{\lambda_u/2 + 1}{\lambda_u^{1/3}} \le \Lambda + \eta^{-2/3}=: B .$$
For the lost normals $u$ in the middle range near $z$, $t = (\lambda_u/\kappa_u)^{1/3} \le U_z := (2\Lambda/\kappa_z)^{1/3}$ with $\kappa_z$ the curvature at $z$'s foot ($\kappa_u = \kappa_z(1 + o(1))$ by the locality of Step 4). Hence
$$\alpha\,U_z^2 \le \sqrt{C\kappa_z^{4/3}(1 + B)}\;(2\Lambda)^{2/3}\kappa_z^{-2/3}\,(1 + o(1)) = \sqrt{C(1 + B)}\,(2\Lambda)^{2/3} =: M_0(\varepsilon_0)/3,$$
independent of $z$ and $Y$: the local picture is affine-invariant, which is why no sub-band splitting is needed here.

*Step 5 (h51 verbatim).* Two distinct primitive vectors of length $\le U$ differ in direction by $\ge 1/U^2$; an arc of width $2\alpha$ holds $\le 2\alpha U^2 + 1$ of them.

*Step 6 (count).* Each $z \in N$ accounts for at most $2\alpha U_z^2 + 1 \le M_0$ lost normals of the middle range; total $\le M_0|N| \le M_0Y^{1/3}$. Gained edges $\le 2|N| \le 2Y^{1/3}$. Summing the ranges,
$$|V(Y + \Delta) - V(Y)| \le \bigl(C\eta^{4/3} + 0.13\Lambda^{-1/3}\bigr)Y^{1/3}\ln Y + (M_0 + 2)Y^{1/3} \le \varepsilon_0Y^{1/3}\ln Y$$
for $\eta, \Lambda$ chosen with $C\eta^{4/3} + 0.13\Lambda^{-1/3} \le \varepsilon_0/2$ and then $Y$ large. $\blacksquare$

Remarks. (i) The one genuinely new point against h51 is that the ranges must be cut by $\lambda$ (equivalently $n = qp'$), not by $|u|$: the hyperbola's edge normals have $|u|$ from $Y^{1/6}$ to $Y^{0.26}$ across the band while $\lambda \asymp 1$ throughout, and the perimeter bound must be taken in the $x$-projection per dyadic sub-band. (ii) With the elementary divisor bound the admissible step is $\Delta \le Y^{1/3}/\mathcal D(Y)$, which loses $Y^{o(1)}$ against h51's $cR^{-1/3}$ (i.e. $cY^{1/3}$ here); Shiu restores $cY^{1/3}$. For section 3 any $\Delta \ge Y^{\epsilon}$ suffices.

## 3. Primes: Theorem L transfers "almost all integers" to "almost all primes" at no cost

The brief proposed Chebyshev at block resolution with a variance saving $Y^{1/6}$ taken from the cluster large sieve. That is not needed, and its trivial cell bound would require an occupancy lemma for the mixed cells ($k_2 \ne 0$) that is not proved (the per-cell count of $2\sqrt{qp'}(k_1 + k_2\overline{p'}/q)$ at scale $1/H$ is a Hypothesis-M-type equidistribution with multipliers up to $HT$; section 77's non-concentration lemma works at the coarser scale $T^{-1/8}$ only). The clean route is Brun–Titchmarsh:

**Theorem P (almost all primes).** Let $\theta \in (7/12, 2/3)$ be fixed, $H_Y = Y_0^{\theta}$, and $\delta > 0$. Then
$$\#\{p \text{ prime} \in [Y_0, Y_0 + H_Y] : |V(p)/\mu(p) - 1| > \delta\} = o\bigl(\pi(Y_0 + H_Y) - \pi(Y_0)\bigr), \qquad Y_0 \to \infty .$$
Quantitatively, the exceptional fraction is $\le C\,\delta^{-2}\operatorname{Var}_{\rm int}V/\mu^2 + o(1)$, hence $\ll \delta^{-2}Y_0^{-1/1512}$ with h49's rate. The same holds for the shifted set $\{p + h\}$, $h$ fixed, and so for both endpoints of a window $(p, p + h]$ simultaneously (union bound).

*Proof.* Put $\Delta = Y_0^{1/4}$ and cut $[Y_0, Y_0 + H_Y]$ into blocks of $\Delta$ consecutive integers. Let $\varepsilon_0$ be such that Theorem L$_{\rm hyp}$ gives $|V(Y') - V(Y)| \le (\delta/2)\mu(Y_0)$ for $|Y' - Y| \le \Delta$ (possible: $\varepsilon_0 Y^{1/3}\ln Y = (\varepsilon_0/(0.09c'))\mu$; $\mu$ itself moves by $o(\mu)$ across a block).

(a) *Blocks are good or bad as a whole.* If a block contains a prime $p$ with $|V(p) - \mu(p)| > \delta\mu$, then every integer $Y$ of the block has $|V(Y) - \mu(Y)| > (\delta/2)\mu$ by Theorem L$_{\rm hyp}$ (and $|\mu(Y) - \mu(p)| = o(\mu)$). Call such blocks bad; they contain $\Delta$ bad integers each.

(b) *Few bad integers (Theorem 1b).* With $H_Y/\sqrt{Y_0} = Y_0^{\theta - 1/2} \to \infty$ and $H_Y = o(Y_0^{2/3})$, Theorem 1a centres and Theorem 1b bounds: $\#\{\text{bad integers}\} \le \#\{Y : |V(Y) - \bar V| > (\delta/4)\mu\} \le 16\,H_Y\operatorname{Var}_{\rm int}V/(\delta^2\mu^2) =: H_Y\,\beta$, $\beta = o(1)$. Hence $\#\{\text{bad blocks}\} \le H_Y\beta/\Delta$.

(c) *Brun–Titchmarsh* [Montgomery–Vaughan 1973; recalled, high]: $\pi(x + \Delta) - \pi(x) \le 2\Delta/\ln\Delta = 8\Delta/\ln Y_0$. So the bad primes number $\le (H_Y\beta/\Delta)\cdot 8\Delta/\ln Y_0 = 8\beta H_Y/\ln Y_0$.

(d) *Primes in the window* [Huxley 1972, $\pi(x + y) - \pi(x) \sim y/\ln x$ for $y \ge x^{7/12 + \epsilon}$; recalled, high; with Baker–Harman–Pintz 2001 a lower bound $\gg y/\ln x$ already for $y \ge x^{0.525}$]: the window holds $(1 + o(1))H_Y/\ln Y_0$ primes.

Dividing (c) by (d): the exceptional fraction is $\le 8\beta(1 + o(1)) = O(\delta^{-2}\operatorname{Var}_{\rm int}V/\mu^2) \to 0$. For $\{p + h\}$ replace $\pi$ by the shifted count; the block argument is unchanged. $\blacksquare$

Status of the steps: (a) proved (Theorem L$_{\rm hyp}$, section 2); (b) proved modulo routine assembly (section 1); (c), (d) classical, recalled. **No variance rate, no cluster large sieve, no (V') is used.** The exceptional fraction equals, up to the constant $8\cdot16/\delta^2$, the exceptional fraction among integers.

**What this says for the gap goal.** $V(p)$ is the hull size of the window-parity computation at $Y = p$ (section 29: cost $\asymp V\cdot\log$, i.e. $x^{1/3}h^{1/6}$ for the window $(p, p + h]$ after the $h$-scaling of section 29). Theorem P: for all but a vanishing fraction of primes $p$ in every window $[Y_0, Y_0 + Y_0^{\theta}]$, $7/12 < \theta < 2/3$, the cost is $c'p^{1/3}\ln(A/z)\,(1 + O(\delta))$ at both endpoints: **the window-parity cost law is exact for almost all primes**, not only on average or for almost all reals.

## 4. What remains for every prime

Unchanged from sections 86 and 89: the every-$Y$ theorem needs (V$'_{\rm hyp}$) (pure-norm cells: the twisted binary additive divisor problem for the band-restricted divisor function; mixed cells: $M_R^{\rm hyp}$). Theorem L$_{\rm hyp}$ is now proved, so the every-$Y$ statement is conditional on (V$'_{\rm hyp}$) alone. Note that for the pure-norm cells the trivial occupancy bound is elementary (a divisor sum over a window of $n$ of length $L \ge T^{2/3}$: $\le L\,\mathcal D(Y)$), while for the mixed cells even the occupancy bound at scale $1/H$ is a Hypothesis-M-type statement (multipliers up to $HT$); this is the honest reason the brief's "trivial cell bound $\Rightarrow$ exceptional fraction $Y^{-1/6}$" route is not available: it would give that rate for the pure-norm part only.

## 5. Numerics (`primes_vs_ints.py`; results in `pvi_*.json`, `run_*.log`)

See REPORT.md for the table: $V$ over 300 consecutive primes, the 300 integers from $Y_0$, and 300 random reals in the same range, at $Y_0 = 10^8$ and $10^9$: means, standard deviations, mean ratio $V/\mu$, fraction outside $\pm5$ % and $\pm10$ %; block constancy $\max|V(Y + \Delta) - V(Y)|$ over 150 integer $Y$ with $\Delta = \lfloor Y_0^{1/3}/4\rceil$.
