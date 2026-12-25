# gapH84: the boundary-count (step) law as a theorem (loops 618–622)

Goal: lift $B(N)$, the number of boundary lattice points of the band hull (= hull-walk steps), from "derived and computed" to the vertex law's label, so that Corollary G's step form gets the vertex form's label. Sources: [VT] = `VERTEX_THEOREMS_25DEC.md`, [LT] = `LOCATOR_THEOREMS_25DEC.md`, h59 (Theorem P), h67 (Corollary G), h73 ($I_B$), h81 ($P_{\rm edge}$ closed form), GAP_25DEC.md 104, 109, 111–115.

## 0. Setting and the per-direction step count

Notation of [VT] section 0: primitive $v = (p', -q)$, $t = |v|$, lattice lines $L_m$ at spacing $1/t$, points on $L_m$ at spacing $t$, phases $(\varphi, \theta_0, s_v)$, $\lambda_v = \kappa_v t^3/r$, $W_j = 2\sqrt{2(j + \varphi)/\lambda}$. For the hull $P$ of the lattice points of a convex region, write $f_1(P)$ for the number of boundary lattice points, so that $f_1 = \sum_{\rm edges}(\text{lattice length}) = $ the number of primitive steps of a walk around $P$.

**Lemma B0 (step criterion; proved, exact).** For primitive $v$ let $m^\ast(v)$ be the first non-empty lattice line (as in [VT] Lemma 1) and $N_v = |L_{m^\ast} \cap P|$ its number of lattice points. Then
$$f_1(P) = \sum_{v\ \text{primitive}} (N_v - 1)^+ .$$
*Proof.* $v$ is an edge normal iff $N_v \ge 2$ ([VT] Lemma 1), and then the edge is the segment $L_{m^\ast} \cap P$, whose lattice length is $N_v - 1$; distinct edges have distinct normals, and every boundary point lies on an edge; the vertices are counted once by the convention "lattice length" (sum of lengths = number of boundary points). $\square$

**Model.** With the chord model of [VT] Lemma 2 the count on line $j$ is $N_j = \#\{k : |\theta_j + k| < W_j/2\} \in \{\lfloor W_j\rfloor, \lfloor W_j\rfloor + 1\}$, and the per-direction mean is
$$\bar E(\lambda) := \mathbb E_{\varphi, \theta_0, s}\bigl[(N_{\rm first} - 1)^+\bigr], \qquad I_B := \int_0^\infty \lambda^{-1/3}\bar E(\lambda)\,d\lambda, \qquad C_B := \frac{2I_B}{\pi^2}, \qquad c'_B := 2^{1/3}C_B .$$
Closed forms (h73, h81; proved in the model): for $\lambda \le 8$, $\bar E(\lambda) = \frac{4\sqrt2}{3}\lambda^{-1/2} - 1 + \frac{\lambda}{24} + \frac{\lambda}{8}G(8/\lambda)$ with $G$ elementary; for $\lambda > 8$ the first non-empty line holds at most two points, so $\bar E = P_{\rm edge}$, which is elementary. Values: $I_B = 11.357675$ (mpmath, `ib_check.py`; h73: $11.357673 \pm 10^{-5}$), $c'_B = 2.89974$, $I_B/I = 4.18713$. The code `ebar.py` reproduces every tabulated value of h73, h76 and h81 (12 checks, to $10^{-9}$ or the quoted digits).

**What is new relative to the vertex count.** The vertex indicator is bounded; $(N_{\rm first} - 1)^+$ is not: $\bar E(\lambda) \sim \frac{4\sqrt2}{3}\lambda^{-1/2}$ as $\lambda \to 0$, so the integrand $\lambda^{-1/3}\bar E$ behaves like $\lambda^{-5/6}$ at $0$. Two consequences: (i) the small-$\lambda$ tail of the direction sum is $O(\varepsilon^{1/6})$ instead of $O(\varepsilon^{2/3})$ and needs a deterministic bound on edge lengths (Lemma B1); (ii) for the hyperbola band the discreteness of the smallest denominators $q = 1, 2, \dots$ produces a finite-size term of order $N^{1/3}$ against the main term $N^{1/3}\ln(A/z)$, i.e. a relative correction $\asymp 1/\ln N$ (section 3): slow, visible in every experiment (0.80–0.91 at $N = 10^9$–$10^{20}$), but $o(1)$.

## 1. Deterministic edge-length bounds

**Lemma B1 (lattice-line bound; proved modulo Lemma 2 of [VT]).** For every primitive $v$ with $\lambda_v \le \Lambda$ and every $r$,
$$(N_v - 1)^+ \le W_{j^\ast}\,(1 + o(1)) \le 2\sqrt{1 + 4/\lambda_v}\,(1 + o(1)) \le \bigl(2 + 4\lambda_v^{-1/2}\bigr)(1 + o(1)),$$
where $j^\ast \le \lambda_v/2 + 1$ is the index of the first non-empty line.
*Proof.* $N_v \le W_{j^\ast} + 1$ since the points on the line are at unit spacing inside an open interval of length $W_{j^\ast}(1 + o(1))$ ([VT] Lemma 2). A line with $W_j \ge 2$ is never empty, and $W_j \ge 2$ as soon as $j + \varphi \ge \lambda/2$; hence $j^\ast \le \lambda/2 + 1$ and $W_{j^\ast}^2 = 8(j^\ast + \varphi)/\lambda \le 8(\lambda/2 + 2)/\lambda = 4 + 16/\lambda$. $\square$

**Lemma B2 (column bound for the hyperbola; proved, elementary, no model).** Let $P(N)$ be the upper hull of $\{(x, \lfloor N/x\rfloor) : z \le x \le A\}$ and let an edge run from $x_1$ to $x_2 = x_1 + kq$ with primitive direction $(q, -a)$ and lattice length $k \ge 2$. Then
$$kq \le 2\,x_2^{3/2}N^{-1/2}\,\bigl(1 - 1/k^2\bigr)^{-1/2}.$$
*Proof.* Put $f(x) = N/x$, convex with $f'' = 2N/x^3 \ge m := 2N/x_2^3$ on $[x_1, x_2]$, and let $L$ be the line of the edge. Hull condition at the endpoints: the vertices are column maxima, so $L(x_i) = \lfloor f(x_i)\rfloor \ge f(x_i) - 1$; by linearity $L \ge \operatorname{chord}_f - 1$ on $[x_1, x_2]$. The edge's interior lattice points $x_1 + jq$ ($1 \le j \le k - 1$) lie in the region, so $L(x_1 + jq) \le f(x_1 + jq) \le \operatorname{chord}_f(x_1 + jq) - \frac m2 (jq)((k - j)q)$ (Taylor with integral remainder for a function with $f'' \ge m$). Take $j = \lfloor k/2\rfloor$: $(jq)((k-j)q) \ge (kq)^2(1 - 1/k^2)/4$, so $\frac m8 (kq)^2(1 - 1/k^2) \le 1$. $\square$

*Check (`hull.py`, exact hulls):* $\max_{k \ge 2} kq\sqrt N/x_2^{3/2} = 1.983, 1.987, 1.995, 1.998, 1.998, 1.999, 1.999$ at $N = 10^{10}, \dots, 10^{16}$, approaching the constant $2$ from below; the extremal edges have $q = 1$ and $k = 121$ to $9999 \approx N^{1/4}$, at $x \approx A/\sqrt2$ to $A/2$.

**Lemma B3 (the two tails for $f_1$; proved).** (a) $\lambda \ge \Lambda$: for $\lambda > 8$ the first non-empty line holds at most two points (h73 (c): $W_{j_1}^2 < 1 + 8/\lambda < 2$), so $(N_v - 1)^+ = \mathbf 1[\text{edge}]$ there and the deterministic tail bound of [VT] Lemma 6(b) applies verbatim: contribution $\ll \Lambda^{-1/3}$ to $r^{-2/3}f_1$. (b) $\lambda \le \varepsilon$: by Lemma B1 each such direction contributes $\le 2 + 4\lambda_v^{-1/2}$ steps; the number of primitive $v$ with $\lambda_v \in [\lambda, 2\lambda]$ is $\ll (\lambda r)^{2/3}$ (Lemma 6(a), upper bound, valid down to $t = 1$ by the trivial count of lattice points in a disc); summing dyadically, the contribution to $r^{-2/3}f_1$ is $\ll \sum_{i \ge 0}(\varepsilon 2^{-i})^{2/3}(\varepsilon 2^{-i})^{-1/2} \ll \varepsilon^{1/6}$, uniformly in $r$. The model tail $\int_0^\varepsilon\lambda^{-1/3}\bar E\,d\lambda \le 6\cdot\frac{4\sqrt2}{3}\varepsilon^{1/6} + O(\varepsilon^{2/3})$ matches. $\square$

## 2. The theorems

**Theorem B1 (real dilations; proved modulo the routine assembly of [VT] Theorem 1).** Under the standing hypotheses of [VT] ($K$ strictly convex, $C^3$, $0 \in \operatorname{int}K$), with $H \to \infty$, $H = o(R^{1/3})$,
$$\lim_{R \to \infty}\frac1H\int_R^{R+H}r^{-2/3}f_1(P_r)\,dr = C_B\,\Omega(K), \qquad C_B = \frac{2I_B}{\pi^2} = 2.301546 .$$
*Proof.* Follow the proof of [VT] Theorem 1 line by line with $(N_v - 1)^+$ in place of the indicator. Fix $\varepsilon, \Lambda, \eta$; drop the directions with $\lambda_v \notin [\varepsilon, \Lambda]$ and the small-$h$ arcs: by Lemma B3 and [VT] Lemma 3(b) this changes $r^{-2/3}f_1$ by $O(\varepsilon^{1/6} + \Lambda^{-1/3} + \sqrt\eta)$, uniformly in $r$ (the small-$h$ arcs cost $\sqrt\eta$ times the per-direction bound $2 + 4\varepsilon^{-1/2}$, fine for fixed $\varepsilon$). On the remaining directions $(N_v - 1)^+ = \sum_{k=1}^{K}\mathbf 1[N_v \ge k + 1]$ with $K = K(\varepsilon) = \lceil 2 + 4\varepsilon^{-1/2}\rceil$ (Lemma B1): a finite sum of indicators of subsets of $[0, 1)^2$ in $(\varphi, \theta_0)$ bounded by finitely many smooth curves (the thresholds $|\theta_j + k| = W_j/2$, $j \le J(\Lambda)$, $|k| \le K$). Each indicator is handled exactly as $E$ in [VT]: Lemma 2 (chord geometry, exact for the disc), Lemma 3 (two-dimensional discrepancy of $(\varphi, \theta_0)$ over the $r$-window, isotropic discrepancy for sets with rectifiable boundary), Lemma 5 = Theorem S (equidistribution of $s_v$ in a $\lambda$-cell, Weil bound) for the $s$-average, Lemma 6(a) for the direction count. The number of indicators is $K(\varepsilon)$, a constant once $\varepsilon$ is fixed, so the error terms are multiplied by $K(\varepsilon)$ and still $o(1)$ as $R \to \infty$. Hence
$$\frac1H\int_R^{R+H}r^{-2/3}f_1\,dr = \frac{2}{\pi^2}\Omega(K)\int_\varepsilon^\Lambda\lambda^{-1/3}\bar E(\lambda)\,d\lambda\,(1 + O(\eta)) + O(\varepsilon^{1/6} + \Lambda^{-1/3} + \sqrt\eta) + o_{\varepsilon,\Lambda,\eta}(1),$$
and $R \to \infty$, then $\eta \to 0$, $\varepsilon \to 0$, $\Lambda \to \infty$ gives the claim. $\square$

*Where the vertex proof had to change:* only in the tails (Lemma B3(b), exponent $1/6$ instead of $2/3$, via the deterministic Lemma B1) and in the number of indicators ($K(\varepsilon)$ instead of $1$). Lemmas 2–6 of [VT] are used unchanged.

**Theorem B2 (hyperbola band, real parameter and integers; proved modulo the same assembly as [VT] Corollary 2 and [LT] Theorem 5.1).** For $B(N) = f_1(P(N))$ with the band $[z, A]$, $z = 2(2N)^{1/3} + 1$ (or $N^{0.41}$), $A = \sqrt N$:
(a) real $Y$: $\frac1H\int_{Y_0}^{Y_0+H}B(Y)\,dY = c'_B\,Y_0^{1/3}\ln(A/z)\,(1 + o(1))$ for $H \to \infty$, $H = o(Y_0^{2/3})$;
(b) integers: $\frac1{H}\sum_{Y_0 \le Y < Y_0 + H}B(Y) = c'_B\,Y_0^{1/3}\ln(A/z)\,(1 + o(1))$ for $H/\sqrt{Y_0} \to \infty$, $H = o(Y_0^{2/3})$.
*Proof.* (a) is Theorem B1 for the arc, with the band-end remark of [VT] Corollary 2: the end effects are $O(1)$ edges per end, now weighted by their lattice length, which Lemma B2 bounds by $2x^{3/2}N^{-1/2} \le 2N^{1/4}$: $O(N^{1/4}) = o(N^{1/3})$. The direction count in the band is Lemma 6(a) with $\kappa^{1/3}ds = (2Y/x^3)^{1/3}dx$ and $\Omega = (2Y)^{1/3}\ln(A/z)$, giving $c'_B = 2^{1/3}C_B$. (b): the integer-parameter argument of h59 section 1 ([LT] Theorem 5.1) uses only that the per-direction quantity is a bounded function of the phases with piecewise smooth level sets after the tails are removed; with $K(\varepsilon)$ indicators and Lemma B3 for the tails (deterministic, hence valid for every integer $Y$) it goes through unchanged. $\square$

**Theorem B3 (almost all primes; proved modulo the assembly of Theorem P, h59).** Fix $\theta \in (7/12, 2/3)$ and $\delta > 0$. For all but $o(Y^\theta/\ln Y)$ primes $p \in [Y, Y + Y^\theta]$, $|B(p)/(c'_B\,p^{1/3}\ln(A/z)) - 1| \le \delta + \delta_N$, where $\delta_N = \kappa_B/\ln(A/z) + O(N^{-1/12})$ is the explicit finite-size deficit of section 3 (so $\delta_N \to 0$).
*Proof.* Theorem P's route (h59): Theorem L$_{\rm hyp}$ blocks of length $\Delta = Y^{1/4}$ on which the hull is constant to $o(1)$ (deterministic, [LT] Theorem 4.1; for $B$ the same statement holds because the block argument controls the whole hull, not only its vertex count), the variance of the block means over the window via the cluster large sieve applied to each of the $K(\varepsilon)$ indicators (the variance of a sum of $K$ terms is at most $K^2$ times the largest variance: the exponent $T^{-1/252}$ is unchanged, the constant becomes $128K^2\delta^{-2}$), Chebyshev at $\delta/4$, Brun–Titchmarsh to pass from integers to primes, Huxley for the prime count. The tails of Lemma B3 are deterministic and hence hold at every $Y$ in the window, which is what the exceptional-set argument requires. $\square$

**Corollary (Corollary G, step form).** With Theorems B2(b) and B3 in place of "derived and computed", the step form of Corollary G ([LT], GAP 104, 113) has the vertex form's label: for almost all primes the locator visits $(1 + o(1))\,2F_p\,B_{\rm model}(p)\,Q(p)$ hull steps, $B_{\rm model}(p) = c'_B\,p^{1/3}\bigl[\ln(A/z) - \kappa_B + O(p^{-1/12})\bigr]$, modulo the assembly of Theorem P and the citations of h80 (the row tail: the integer-sum charging of h80 Lemma T3 needs the integer average of $B$, which is Theorem B2(b); the deterministic $V \ll N^{7/18}$ of h80 Lemma T2 is replaced for $B$ by the trivial $B \le \sqrt N + N/z + 2 \ll N^{2/3}$ together with Theorem B2(b) down to $s \le Y^{\theta - 1/2}/\ln Y$, and for $s$ beyond that the rows contribute $o(Y^{1/3})$ by the trivial bound exactly as in h80's last step, which needs only $\theta > 2/7$). The remaining label difference: $B_{\rm model}$'s finite-size constant $\kappa_B$ (section 3) is computed from the uniform-phase model for the directions with bounded $t$, which Theorem S does not equidistribute; the $(1 + o(1))$ statement does not need it.

## 3. The finite-size term (derived; constant computed)

For the band the per-slope picture is exact: at slope $\sigma = N/x^2$ the directions are $(q, p')$ with $p'/q = \sigma$, $\lambda_{q} = q^3\lambda_m(\sigma)$, $\lambda_m(\sigma) = 2\sigma^{3/2}/\sqrt N$, and the weight of denominator $q$ is $\varphi(q)\,d\sigma$ (the number of $p'$ coprime to $q$ with $p'/q \in d\sigma$). The continuum law replaces $\sum_{q \ge 1}\varphi(q)\bar E(q^3\lambda_m)$ by $\frac{6}{\pi^2}\int_0^\infty q\,\bar E(q^3\lambda_m)\,dq = \frac{2}{\pi^2}\lambda_m^{-2/3}I_B$. The difference per slope,
$$D_B(\lambda_m) := \frac{2}{\pi^2}\lambda_m^{-2/3}I_B - \sum_{q \ge 1}\varphi(q)\bar E(q^3\lambda_m),$$
has the small-$\lambda_m$ law $D_B \sim C_H\lambda_m^{-1/2}$ with $C_H = \frac{4\sqrt2}{3}\cdot\bigl(-\zeta(1/2)/\zeta(3/2)\bigr) = 1.05409$ (the regularised constant of $\sum\varphi(q)q^{-3/2}$; checked: $D_B(10^{-6}) = 1054.25$, $D_B(10^{-8}) - C_H\cdot10^4 = 0.03$) and stays positive and bounded for $\lambda_m \le 1/8$ ($D_B(1/8) = 3.16$). Integrating over the band, $d\sigma = \frac23(N/4)^{1/3}\lambda_m^{-1/3}d\lambda_m$, from $\lambda_m(\sigma_{\min}) = 2/\sqrt N$ to $\lambda_m(\sigma_{\max}) = 2N/z^3 \to 1/8$:
$$B_{\rm model}(N) = c'_B\,N^{1/3}\ln(A/z) - \kappa_B\,N^{1/3} + 2.656\,(2/\sqrt N)^{1/6}N^{1/3} + o(N^{1/3}), \qquad \kappa_B = \frac{2}{3}4^{-1/3}\int_0^{1/8}\lambda^{-1/3}D_B(\lambda)\,d\lambda = 1.905 .$$
The same for $V$ with $P_{\rm edge}$: $D_V$ is bounded ($-0.13$ to $-0.18$), $\kappa_V = -0.029$ (a slight excess), no $N^{-1/12}$ head. So the finite-size factor of the step count is
$$\frac{B_{\rm model}}{c'_BN^{1/3}\ln(A/z)} = 1 - \frac{1.905 - 2.656(2/\sqrt N)^{1/6}}{\ln(A/z)}, $$
which tends to $1$ like $1/\ln N$: the slow approach seen in h67 is a band-end effect at $x \asymp z$, where the smallest denominators are not yet in the continuum regime, not a power law. (`kappa.py`; the $\lambda_{\rm top}$ sensitivity: $\kappa_B = 1.863$–$1.905$ for $\lambda_{\rm top} = 0.110$–$0.125$.)

*Check against the direction-exact model (`model.py`, exact $\bar E$, hybrid in $p'$ above $q = 12$):*

| $N$ | $\ln(A/z)$ | $B_{\rm model}/N^{1/3}$ | formula | $B_{\rm model}/B_{\rm law}$ | $V_{\rm model}/N^{1/3}$ | $c'\ln(A/z) + 0.029$ | $V_{\rm model}/V_{\rm law}$ |
|---|---|---|---|---|---|---|---|
| $10^9$ | 2.530 | 5.851 | 5.96 | 0.797 | | | 1.016 |
| $10^{12}$ | 3.681 | 9.138 | 9.07 | 0.856 | | | 1.011 |
| $10^{14}$ | 4.448 | 11.246 | 11.19 | 0.872 | | | 1.009 |
| $10^{16}$ | 5.216 | 13.391 | 13.36 | 0.885 | 3.641 | 3.641 | 1.008 |
| $10^{18}$ | 5.984 | 15.562 | 15.53 | 0.897 | 4.173 | 4.173 | 1.007 |
| $10^{20}$ | 6.751 | 17.751 | 17.74 | 0.907 | 4.704 | 4.705 | 1.006 |

The model reproduces h67's table ($5851, 15264, 36861, 217070, 521906$ at $10^9$–$10^{14}$) to $0.02$ %, and the exact hulls (`hull.py`: $B = 15087, 38375, 92322, 217038, 522387, 1233426, 2902269$ at $N = 10^{10}$–$10^{16}$) to $0.1$–$1$ % (single-$N$ scatter).

## 4. Truncation and long edges (computed)

Share of steps on edges with lattice length $k > K$ (exact hulls): $K = 10$: $0.43, 0.47, 0.46, 0.46, 0.47, 0.47, 0.48$; $K = 30$: $0.24, 0.25, 0.27, 0.26, 0.28, 0.29, 0.30$; $K = 100$: $0.090, 0.111, 0.127, 0.135, 0.144, 0.153, 0.161$ at $N = 10^{10}, \dots, 10^{16}$. These shares are **not** small and grow slowly: the law predicts the limiting share $\approx (8/K^2)^{1/6} = 1.41K^{-1/3}$ ($0.66, 0.45, 0.30$), approached from below as the $\lambda_{\min} = 2/\sqrt N$ cutoff lifts. This is why the proof cannot truncate at a fixed $K$ with a negligible remainder: the remainder is $O(\varepsilon^{1/6})$ relative, removed only in the limit $\varepsilon \to 0$ after $R \to \infty$, exactly as the $\varepsilon^{2/3}$ tail of the vertex proof, but with the deterministic Lemma B1 instead of a direction count. The longest edge is $k_{\max} = 315, 600, 1112, 1465, 3262, 6344, 9999 \approx N^{1/4}$, as Lemma B2 predicts.

## 5. Status

| statement | label |
|---|---|
| Lemma B0 (step criterion) | proved |
| Lemma B1 (per-direction bound $2 + 4\lambda^{-1/2}$) | proved modulo [VT] Lemma 2 |
| Lemma B2 (column bound $kq \le 2x^{3/2}N^{-1/2}$) | proved, elementary; checked (max ratio $\to 2$) |
| Lemma B3 (tails $\Lambda^{-1/3}$, $\varepsilon^{1/6}$) | proved |
| Theorem B1 (real dilations, $C_B\Omega$) | proved modulo the routine assembly of [VT] Theorem 1 |
| Theorem B2 (band: real and integer averages) | proved modulo the same assembly as [VT] Cor. 2 / [LT] Thm 5.1 |
| Theorem B3 (almost all primes) | proved modulo Theorem P's assembly |
| Corollary G step form | same label as the vertex form (modulo Theorem P + h80 citations) |
| $I_B = 11.357675$, $c'_B = 2.89974$ | computed (closed forms proved in the model) |
| finite-size law $-\kappa_B N^{1/3} + 2.656(2/\sqrt N)^{1/6}N^{1/3}$, $\kappa_B = 1.905$, $\kappa_V = -0.029$ | derived (form), computed (constants) |

Files: `ebar.py` (exact $\bar E$, $P_{\rm edge}$; checks), `ib_check.py` ($I_B$ by mpmath), `model.py` + `model_out.json` (direction-exact model $10^9$–$10^{20}$), `kappa.py` (finite-size constants), `hull.py` + `hull_small.log`, `hull_big.log` (exact hulls $10^{10}$–$10^{16}$ with edge statistics).


## Referee corrections (h88, 18:26 UTC; replacement texts in ../h88/REPORT.md)

1. Corollary (row tail, step form): the trivial B << N^(2/3) covers the intermediate rows only for theta > 9/14. Add Lemma B4: deterministic B(N) << N^(4/9) (per dyadic x-block: distinct slopes a/q, at most qN/X^2 + 1 edges per denominator, Lemma B2's k <= 2(2X)^(3/2) N^(-1/2)/q, Andrews' V << N^(7/18) caps the edge count; B_X << X^(1/2) N^(7/36) + X^(3/2) N^(-1/2) ln N <= N^(4/9)). Then every theta > 1/2 + 1/17 works.
2. Section 3 formula: the finite-size factor is 1 - (kappa_B - 2.656 (2/sqrt N)^(1/6))/(c'_B ln(A/z)) (c'_B was missing): 0.813, 0.849, 0.868, 0.883 at 1e9, 1e12, 1e14, 1e16.
3. Theorem B3: the statement proves delta + o(1); the computed delta_N = kappa_B/ln(A/z) + O(N^(-1/12)) is a remark, not part of the theorem.
4. Inherited from the vertex manuscript's Corollary 2 (V and B alike): Lemma 5's Weil step is trivial-regime for x << Y^(4/9); fix by reciprocity with modulus q (see VERTEX_THEOREMS_25DEC.md, Corollary 2 note).
5. Lemma B1 sharper: j* <= lambda/8 + 1, (N - 1)^+ <= 1 + 4 lambda^(-1/2) (0 violations in 1e5 samples, max ratio 0.693).
6. D_B - C_H lambda^(-1/2) -> 1/6 (regularised sum of phi(q) = zeta(-1)/zeta(0)), not 0; harmless.
