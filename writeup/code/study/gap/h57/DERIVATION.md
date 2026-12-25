# gapH57: the pointwise hull law for the hyperbola arc (the window-parity cost object), loops 496–501, fork

Object (h36 convention): $P(Y) = $ lower hull of $\{(a, \lfloor Y/a\rfloor + 1) : a \in (Y^{0.41}, \sqrt Y]\}$, $V(Y)$ its number of vertices. Direction $(q, p')$ (slope $p'/q = Y/x_{\ast}^2 \in [1, Y^{0.18})$), $n = qp'$, tangent value $G = 2\sqrt{nY}$, $\lambda = 2n^{3/2}/\sqrt Y$ ($\lambda \asymp 1 \Leftrightarrow n \asymp Y^{1/3}$), shift $s_v = (p'^{-1} \bmod q)/q$, widths $W_j = 2\sqrt{2(j + \varphi)/\lambda}$, phases $\theta_j = \theta_0 + js_v$. Average theorem (sections 61, 66, 70, 72): $V(Y) \sim c'Y^{1/3}\ln(A/z)$, $c' = 2^{1/3}C_v = 0.6925$, for the real-$Y$ average.

## 1. Set-up: the hyperbola is the disc with $n = qp'$ (derived)

Put $r = \sqrt Y$ (so $G = r\,h_v$ with $h_v = 2\sqrt n$, exactly linear in $r$; the drift $\tau_v$ of h41 is $\tau_v = -1/(2n)$-type: $\theta_0 = \{m_0 s_v - G/(2n)\}$, h36 (b)). Window $r \in [R, R + H]$, $H \to \infty$, $H = o(R^{1/3})$, i.e. $Y$-windows of length $H_Y \asymp \sqrt Y\,H$ with $\sqrt Y \ll H_Y \ll Y^{2/3}$. By h49 Lemma 1 (verbatim, $K$ replaced by the arc), $E_v(r) = \sum_k \hat c_v(k)\,e(r\,\xi_{v,k})$ with
$$\xi_{v,k} = h_v(k_1 + k_2 s_v) = 2\sqrt n\,(k_1 + k_2 s_v),$$
$\hat c_v(k) \ll (1 + |k|)^{-3/2}$. The exact second moment, the cluster large sieve (cells of length $1/H$, Taylor inside cells) and the threshold statement are h53 sections 1–2 word for word: $\mathrm{Var}_w \ll \sum_m \frac1{m!}\sum_c |A_c^{(m)}|^2$, trivial bound $\sum_c|A_c|^2 \le \max_c \#c\cdot\sum|\hat c|^2$. Directions: $D \asymp Y^{1/3}\ln(A/z)$ (the vertex count itself); frequencies $\xi \asymp \sqrt n \asymp Y^{1/6} =: T$; a cell of length $1/H$ holds $\asymp D/(TH)$ directions... more precisely for pure-norm cells ($k = (k_1, 0)$): $\xi = 2k_1\sqrt n$, a cell is a window of $n$ of length
$$L = \frac{\sqrt n}{k_1 H} \asymp \frac{T}{k_1H} \ (\ge T^{2/3}\text{ for } H \le T^{1/3} = R^{1/9}),$$
and holds $\sum_{n \in\text{cell}} a'(n)$ directions with $a'(n) = \#\{(q, p') \text{ primitive}, qp' = n, p'/q \in [1, Y^{0.18})\}$, mean $\asymp \ln(A/z)/\ln Y \cdot$const (computed: $1.14$–$1.17$ at $Y \sim 10^9$). So $\#c \asymp L$ and the trivial bound is $\asymp (T/H)\,D$, exactly the (V) threshold $\delta R/H \cdot$ (as for the disc). **(V) for the hyperbola $\Longleftarrow$ (V$'_{\rm hyp}$): any power saving $\sum_c|A_c^{(m)}(k)|^2 \le (T/H)^{1 - \delta}D$ for each fixed $k$.** (proved, given h53 section 2)

Pure-norm cell sums:
$$A_c = \sum_{n \in [n_0, n_0 + L)} a_n\,e\bigl(2k_1 R\sqrt n\bigr), \qquad a_n = \sum_{qp' = n,\ (q,p')\text{ prim. in band}} c(\lambda_n, s_{q,p'}; k_1), \quad |a_n| \le a'(n) \le d(n).$$
Taylor at $n_0$: $2k_1R\sqrt{n_0 + j} = 2k_1R\sqrt{n_0} + \alpha j - \beta j^2 + O(j^3 R n_0^{-5/2})$, $\beta = k_1R/(4n_0^{3/2}) = k_1/(2\lambda_{n_0})\asymp 1$ (with $R = \sqrt Y$: $R/n_0^{3/2} = 2/\lambda$). Same critical Gauss-sum shape as the disc (h53 section 3), with the divisor-type weights $a'(n)$ in place of $r_2^{\ast}(n)$.

## 2. Lemma SC$_d$ (twisted binary additive divisor problem in a sector): statement and status

Weyl differencing $|A_c|^2 \le L\sum_{|h| < L}|\sum_j a_{n_0 + j}\overline{a_{n_0 + j + h}}\,e(2\beta hj)|$ and the split $c = \bar c(\lambda) + \tilde c(\lambda, s)$ (h53) reduce the $\bar c$-part to

**Lemma SC$_d$.** Uniformly for $1 \le |h| < L$ and $\gamma \in \mathbb R$,
$$\sum_{j \le L} a'(j + n_0)\,a'(j + n_0 + h)\,e(\gamma j) = \mathfrak S_{\rm band}(h)\sum_{j \le L} e(\gamma j) + O(L^{1 - \delta}),$$
$\mathfrak S_{\rm band}(h) = $ the usual singular series of the binary additive divisor problem times the squared sector density ($a'$ counts coprime $(q, p')$ on the quadric $qp' = n$ in the cone $1 \le p'/q < Y^{0.18}$).

What is in print (recalled; confidence in brackets):
- Untwisted ($\gamma = 0$), full divisor function $d(n)d(n + h)$, smooth weights, power saving uniform in $h \le L^{1 - \varepsilon}$: Heath-Brown 1979 (error $L^{5/6 + \varepsilon}$) [high]; Duke–Friedlander–Iwaniec 1994 *A quadratic divisor problem* via the delta method, with general smooth weights $f(m, n)$ of controlled derivatives, uniform in the shift [high]; Motohashi 1994 spectral, error $L^{2/3 + \varepsilon}$-type [high].
- Sector restriction: the DFI delta method takes an arbitrary smooth weight in the two divisor variables, so a smooth cone cut-off in $(q, p')$ is covered as stated; the sharp cut-off at the band ends costs a boundary term $O(L^{1/2 + \varepsilon})$-type by a standard smoothing [medium: the coprimality condition and the sharp cone need the usual Möbius and smoothing steps, routine].
- Additive twist $e(\gamma j)$, real $\gamma$: **not located as a theorem for arbitrary $\gamma$** [medium]. Dichotomy sketch (ours): write $\gamma = a/c + \eta$ by Dirichlet with $c \le C$, $|\eta| \le 1/(cC)$. Major arc ($c \le L^{\epsilon}$, $|\eta| \le L^{-1 + \epsilon}$): $e(\gamma j) = e(aj/c)\,e(\eta j)$; the factor $e(aj/c)$ is a periodic weight (absorbed by splitting $j$ into residue classes mod $c$, each a shifted convolution with congruence conditions: covered by the delta method with a $c$-loss polynomial in $c$), and $e(\eta j)$ is a smooth weight with derivatives $\ll L^{-1 + \epsilon}$: within DFI's smooth-weight class. Minor arc: Cauchy–Schwarz on the $j$-sum after opening $a'(j + n_0 + h) = \sum_{q p' = j + n_0 + h}$ gives $|\cdot|^2 \le \sum_j a'(j + n_0)^2 \cdot \sum_j |\ldots|^2$ — not directly useful; instead use the **Voronoi/Poisson route**: the $m$-variable ($m = j + n_0 + h$) carries $e(\gamma m)$; $\sum_m a'(m)\,e(\gamma m)\,w(m)$ over $m \sim L$ is a divisor-weighted exponential sum, bounded on minor arcs by $\ll L^{1/2}c^{1/2 + \varepsilon} + Lc^{-1/2 + \varepsilon}$-type (the classical estimate for $\sum d(m)e(\theta m)$ via the hyperbola method, [high] for $d$; for the sector version $a'$ the same hyperbola method applies since the cone is a condition on $q/p'$) — so for $L^{\epsilon} < c < L^{1 - \epsilon}$ the inner sum saves $L^{-\epsilon/2}$ **before** the shift structure is used, and the shifted convolution inherits the saving by Cauchy–Schwarz over the shift variable after a second Weyl step (this is where a real argument is needed: the saving must survive the coupling $a'(j + n_0)$; a bilinear-form treatment of $\sum_j a'(j + n_0)\,\overline{a'(j + n_0 + h)}\,e(\gamma j)$ as a sum over the quadric pair, with the delta method on $qp' - q''p''' = h$ and the twist attached to one variable, looks standard but is **not written here**). Status: **sketch**; the major-arc half is a routine extension of DFI; the minor-arc half needs an argument (plausibly Jutila's transformation formulae for divisor-weighted exponential sums, *Lectures on a method in the theory of exponential sums*, 1987, which treat exactly $\sum d(n)e(f(n))$ with $f$ of our type [medium]).

The $\tilde c$-part needs the roots $s_{q,p'} = \overline{p'}/q$ equidistributed **inside** the same shifted convolution: Kloosterman fractions on the quadric pair; open as in h53.

## 3. Mixed cells: $M^{\rm (hyp)}_R$ (statement)

For $k_2 \ne 0$: $A_c = \sum_{v \in c}\hat c_v(k)\,e\bigl(2k_1R\sqrt{qp'} + 2k_2R\sqrt{qp'}\,\overline{p'}/q\bigr)$, $R = \sqrt Y$, $(q, p')$ primitive in the band, cell = $\{v : \xi_{v,k} \in c\}$ (a Diophantine condition mixing $\sqrt{qp'}$ with $\overline{p'}/q$). Needed: $\sum_c|A_c|^2 \le (T/H)^{1 - \delta}D$. The multiplier $2R\sqrt{qp'} = G$ is not an integer, so no reciprocity on $\overline{p'}/q$ applies; the shape is h53's $M_R$ with $|v| \to 2\sqrt{qp'}$ and $N_v/|v| \to \sqrt{qp'}\,\overline{p'}/q$. **Open**, no method known to us (same assessment as h53 section 4).

## 4. Theorem L for the hyperbola arc (sketch, with the needed localisation)

Statement to prove: for every $\varepsilon$ there is $c(\varepsilon)$ such that for all $Y$ and $0 < \Delta_Y \le c\,Y^{1/3}$: $|V(Y + \Delta_Y) - V(Y)| \le \varepsilon\,Y^{1/3}\ln(A/z)$. (In $r = \sqrt Y$: $\Delta_r \le c R^{-1/3}$ up to constants, as in h51.)

Modifications of h51's six steps:
- *Step 0 (entering points).* $N = $ lattice points between $xy = Y$ and $xy = Y + \Delta_Y$ with $x$ in the band: $|N| = \Delta_Y\ln(A/z) + O(E)$ where $E$ is the lattice remainder of the hyperbola in the band, $\ll Y^{1/3}$ (van der Corput / Voronoi for $\sum_{x}\psi(Y/x)$ over an interval: exponent $1/3$ [high]; Huxley $131/416$ [high]). So $|N| \le c\,Y^{1/3}\ln(A/z) + O(Y^{1/3})$: the remainder is $o(V)$ only by the factor $\ln(A/z) \asymp \ln Y$ unless one uses an exponent below $1/3$; with Huxley's it is a power saving. Measured: entering $= \Delta_Y\cdot 0.09\ln Y$ within $1$–$2$ % (`hyp_osc.py`).
- *Steps 1–2 (gained edges $\le 2|N|$; lost normals have support increase realised by a new vertex).* Pure convexity; unchanged.
- *Step 3 (depth bound).* The curvature of the arc varies over the band: $\kappa(x) = 2Y/x^3 \cdot (1 + Y^2/x^4)^{-3/2}$, radius of curvature $\rho$ from $\asymp Y^{0.23}$ to $\asymp Y^{1/2}$: **not a bounded ratio**, so h51's general-$K$ remark does not apply directly. Localise: split the band into $O(\ln Y)$ dyadic sub-bands in $x$; on each, $\kappa$ varies by a factor $\le 8$ and the chord formula gives $d_u \le 4\kappa_{\max}t^2/2 \cdot(\ldots) + 1/t$ in the local normal units: $d_u \le \kappa_{\rm loc}t^2/2\,(1 + o(1)) + 1/t$ (same proof: the chord at depth $d$ has length $\ge 2\sqrt{2d/\kappa_{\rm loc}}(1 - o(1))$, two lattice points once it exceeds $2t$).
- *Step 4 (visibility arc).* Local: $\alpha \le C\sqrt{\kappa_{\rm loc}(\Delta_{\perp} + d_u)}$ with $\Delta_{\perp}$ the normal displacement of the arc, $\Delta_{\perp} = \Delta_Y/|\nabla(xy)| = \Delta_Y/\sqrt{x^2 + y^2}$.
- *Step 5 (primitive vectors in an arc).* Unchanged ($|u \times u'| \ge 1$).
- *Step 6 (count).* Per sub-band, the edge normals have $n = qp' \asymp Y^{1/3}$ (since $\lambda \asymp 1$) and $|u| \asymp p' \asymp Y^{2/3}/x$; the three ranges $|u| < \eta U_{\rm loc}$, $|u| > MU_{\rm loc}$, middle, with $U_{\rm loc} = (\rho_{\rm loc})^{1/3}$-scaled: the small range is bounded by the primitive-vector count in the local normal cone (angular width of the sub-band's normals $\asymp 1$ in the slope variable... in the normal-direction measure the sub-band has width $\asymp \kappa\,\mathrm{length} \asymp 1$... each sub-band contributes $\asymp Y^{1/3}$ edges, $O(\ln Y)$ sub-bands); the large range by the perimeter of the sub-band (edge length $\ge |u|$); the middle range by Steps 3–5 as in h51 with local constants. Summing over sub-bands gives $\varepsilon Y^{1/3}\ln(A/z)$ with $c(\varepsilon)$ independent of the sub-band because every bound is affine-invariant in form (the affine perimeter $\int\kappa^{1/3}ds$ of each sub-band is $\asymp Y^{1/3}\cdot$const).

Status: **sketch** (every step is h51's with local curvature; the one real change is the localisation and the Step-0 remainder, where the divisor-problem exponent matters). Numerics (`hyp_osc.py`, 300 and 200 random real $Y$):

| $Y_0$ | $\Delta_Y/Y^{1/3}$ | $V$ mean | max $\lvert\Delta V\rvert$ | sd $\Delta V$ | max $\lvert\Delta V\rvert/V$ | entering (measured / $\Delta_Y\cdot0.09\ln Y$) |
|---|---|---|---|---|---|---|
| $10^8$ | 0.1 | 545 | 19 | 6.6 | 0.035 | 77.9 / 77.0 |
| $10^8$ | 0.5 | 545 | 42 | 15.6 | 0.077 | 392 / 385 |
| $10^8$ | 2.0 | 545 | 54 | 16.1 | 0.099 | 1551 / 1539 |
| $10^9$ | 0.1 | 1321 | 31 | 10.3 | 0.023 | 190 / 187 |
| $10^9$ | 0.5 | 1321 | 64 | 25.2 | 0.048 | 954 / 933 |
| $10^9$ | 2.0 | 1321 | 75 | 25.7 | 0.057 | 3808 / 3730 |

The oscillation over $\Delta_Y = 0.1Y^{1/3}$ is $2$–$3$ % of $V$ and falls between $10^8$ and $10^9$ (as $Y^{-1/3}$ up to the log: $0.035 \to 0.023$); at $\Delta_Y = 2Y^{1/3}$ the sd of $\Delta V$ equals the sd of $V$ (16 vs 13, 26 vs 22): full decorrelation, as for the disc (h51). Max $|\Delta V|$ per entering point $\le 0.25$.

## 5. Conclusions

**Almost-all-$Y$ theorem** (proved modulo routine assembly, by h49's proof with these substitutions): (i) h49 Lemma 1 (torus representation): the hyperbola's phase identity is h36 (b) with $\tau_v = -1/(2n)$-type drift, frozen over the window up to $O(H/t)$; (ii) h49 Lemma 2 (resonance condition): unchanged with $h_v = 2\sqrt{qp'}$ and h41 Lemma 4 (the Diophantine lemma on $s_v$) replaced by the elementary $\|k_2\overline{p'}/q\| \ge 1/q$ for $q \nmid k_2$ (here $s_v$ has denominator $q$, not $t^2$, so the lemma is trivial); (iii) h49 Lemma 3 (resonant pairs are few): $k_2 = 0$ part = non-concentration of $\sqrt{qp'}$ in windows of length $\eta$ = lattice count of primitive $(q, p')$ in the thin hyperbolic shell $\{n_1 \le qp' < n_1 + 2\sqrt n\,\eta\}$ within the cone: $\ll \eta\sqrt n\,\ln Y + n^{1/3 + \varepsilon}$ (Dirichlet hyperbola method with Möbius: [high]); $k_2 \ne 0$ part = sector equidistribution of $\overline{p'}/q$ over $p'$ in intervals of length $\gg q^{1/2 + \varepsilon}$: Weil, **proved** (this is the hyperbola case of section 72, h41 did it first). Hence: for $H \to \infty$, $H = o(R^{1/3})$, the set of $r = \sqrt Y \in [R, R + H]$ with $|V(Y)/(c'Y^{1/3}\ln(A/z)) - 1| > \delta$ has relative measure $\to 0$; the exceptional set of real $Y$ has density zero. Integer $Y$ and prime $Y$ are **not** covered (Kronecker point $Y\cdot(2\sqrt n\ldots)$, section 79's mechanism; the hyperbola analogue of Hypothesis M).

**Conditional every-$Y$ theorem.** Assume (V$'_{\rm hyp}$) for every fixed $k$ (pure-norm cells via Lemma SC$_d$ and its $\tilde c$-twin; mixed cells via $M_R^{\rm (hyp)}$) and Theorem L$_{\rm hyp}$ (section 4). Then for **every** real $Y$ (prime or not),
$$V(Y) = c'\,Y^{1/3}\ln(A/z)\,(1 + o(1)), \qquad c' = 2^{1/3}\cdot\frac{2I}{\pi^2} = 0.6925 .$$
Proof: cluster lemma (h53 §2) $+$ Theorem L$_{\rm hyp}$ $+$ average theorem, exactly as h51 §2. For the gap goal this is the statement that the window-parity cost $x^{1/3}h^{1/6}$ holds for **every** window, not only on average or for almost all.

## 6. Numerics: pure-norm cell sums (`hyp_cells.py`)

Weights $a_n = a'(n)\,\bar c(\lambda_n; 1)$ (proxy as in h53: the $s$-mean of the Fourier coefficient; $\bar c$ on a grid $\lambda \in [0.1, 6]$ by the h53 Monte Carlo, reproducing $|\bar c| = 0.12, 0.198, 0.19, 0.123, 0.047$ at $\lambda = 0.5, 1, 2, 3, 5$), phases $e(2\sqrt{nY_0})$, $n$ from $\lambda = 0.3$ to $6$:

| $Y_0$ | $L$ | cells | $\sum_c\lvert A_c\rvert^2/\sum\lvert a_n\rvert^2$ |
|---|---|---|---|
| $10^9$ | 30 | 59 | 0.96 |
| $10^9$ | 100 | 17 | 0.67 |
| $1.37\cdot10^9$ | 30 | 66 | 1.09 |
| $1.37\cdot10^9$ | 100 | 19 | 1.56 |
| $1.9\cdot10^9$ | 30 | 74 | 1.05 |
| $1.9\cdot10^9$ | 100 | 22 | 0.94 |

Ratio $\approx 1$ (square-root cancellation; the $L = 100$ rows have 17–22 cells and scatter accordingly); the trivial bound is the ratio $L$. Mean $a'(n) = 1.14$–$1.17$ in the range.

## Status table

| item | label |
|---|---|
| cell-sum reduction for the hyperbola; (V) $\Leftarrow$ (V$'_{\rm hyp}$) | proved (h53 §§1–2 with $n = qp'$) |
| pure-norm cells = critical Gauss sums with divisor weights, $\beta = k_1/(2\lambda)$ | derived |
| Lemma SC$_d$: untwisted, smooth sector weights | recalled as known (DFI 1994, Heath-Brown 1979, Motohashi 1994; high/medium) |
| Lemma SC$_d$: real additive twist | sketch (major arcs routine; minor arcs need an argument; Jutila 1987 plausible source) |
| $\tilde c$-part, mixed cells $M_R^{\rm (hyp)}$ | open |
| Theorem L$_{\rm hyp}$ | sketch (localisation in $x$; Step 0 by the divisor-problem remainder); numerics consistent |
| almost-all-$Y$ theorem | proved modulo routine assembly (substitutions listed) |
| every-$Y$ theorem | conditional on (V$'_{\rm hyp}$) and Theorem L$_{\rm hyp}$ |
| cell sums square-root cancel | computed, $Y \sim 10^9$ |
