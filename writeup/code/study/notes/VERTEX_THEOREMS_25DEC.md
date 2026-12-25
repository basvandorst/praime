# The vertex count of the integer hull of a dilated convex curve: average, almost-all, oscillation, and primes

Consolidated statement and proofs of sections 70, 72, 73, 77, 80, 89, 90, 92 and, later, 112, 114, 125, 130 of `GAP_25DEC.md`, with the referees' fixes (sections 73 and 92) applied. Sources: [`../gap/h41/PROOF.md`](../gap/h41/PROOF.md), [`../gap/h45/DERIVATION.md`](../gap/h45/DERIVATION.md), [`../gap/h49/PROOF.md`](../gap/h49/PROOF.md), [`../gap/h51/DERIVATION.md`](../gap/h51/DERIVATION.md), [`../gap/h59/PROOF.md`](../gap/h59/PROOF.md), [`../gap/h42/DERIVATION.md`](../gap/h42/DERIVATION.md).

Labels. *Proved*: complete here. *Proved modulo routine assembly*: every lemma is proved and the assembly is written, but the bookkeeping of the uniformities (order of limits $R \to \infty$, then $\eta \to 0$, $\varepsilon \to 0$, $\Lambda \to \infty$; the threshold perturbations of Lemma 2; the exchange of the $r$-average with the finite sum over directions) has not been typeset line by line. *Computed*: a number from a quadrature or an exact finite computation. *Conditional*: depends on a named open statement.

## 0. Setting, the lattice-line model, and the constant

**Standing hypotheses.** $K \subset \mathbb R^2$ is compact and strictly convex, $\partial K$ is of class $C^3$ with curvature $\kappa \in [\kappa_{\min}, \kappa_{\max}] \subset (0, \infty)$, and $0 \in \operatorname{int} K$. ($C^2$ suffices for Theorems 1 and 2 by uniform continuity of $\kappa$; $C^3$ gives explicit error terms and is needed for Theorem 3 with general $K$, whose lattice-remainder input $o(r^{2/3})$ comes from a third-derivative test.) For real $r > 0$ put $P_r = \operatorname{conv}(rK \cap \mathbb Z^2)$ and let $f_0(r)$ be its number of vertices, which equals its number of edges. The affine perimeter is
$$\Omega(K) = \int_{\partial K} \kappa^{1/3}\,ds .$$

**Directions.** For a primitive $v = (p', -q) \in \mathbb Z^2$ write $t = |v|$, $n = t^2 = p'^2 + q^2$, $w = (q, p')$ (so $\langle v, w\rangle = 0$, $|w| = t$), and fix $e \in \mathbb Z^2$ with $\langle e, v\rangle = 1$. The lattice lines with normal $v$ are $L_m = \{x : \langle x, v\rangle = m\}$, $m \in \mathbb Z$, at spacing $1/t$, and $L_m \cap \mathbb Z^2 = \{me + kw : k \in \mathbb Z\}$ with spacing $t$ along the line. Let $h(v) = \max_{x \in K}\langle x, v\rangle$ (support function, $1$-homogeneous), $x_v$ the support point, $\kappa_v$ the curvature there, and $N_v = \langle e, w\rangle$. Lagrange's identity $N_v^2 + 1 = |e|^2 t^2$ gives
$$N_v^2 \equiv -1 \pmod{t^2}, \qquad N_v q \equiv -p' \pmod{t^2},$$
and $s_v := \{N_v/t^2\}$ depends on $v$ alone (changing $e$ by a multiple of $w$ changes $N_v$ by a multiple of $t^2$).

**Phases.** For the dilate $rK$ put $G_v(r) = r\,h(v)$, $m_0 = \lfloor G_v \rfloor$, $\varphi = \{G_v\}$, $\lambda_v(r) = \kappa_v t^3/r$, $\tau_v = \langle x_v, w\rangle/t^2$ (so $|\tau_v| \le \max_K|x|/t$), and
$$\theta_0 = \{m_0 N_v/t^2 - r\tau_v\}, \qquad \theta_j = \theta_0 - js_v \pmod 1 .$$

**The model indicator.** For $\lambda > 0$, $s \in [0, 1)$, $(\varphi, \theta_0) \in [0, 1)^2$, put $W_j = 2\sqrt{2(j + \varphi)/\lambda}$ and $J(\lambda) = \lfloor \lambda/8\rfloor + 2$. Let $E(\lambda, s; \varphi, \theta_0) = 1$ if the first $j \le J(\lambda)$ with $\#\{k : |\theta_0 - js + k| < W_j/2\} \ge 1$ has that count $\ge 2$, and $0$ otherwise. Put
$$P^{(s)}(\lambda) = \int_{[0,1)^2} E\,d\varphi\,d\theta_0, \qquad P_{\rm edge}(\lambda) = \int_0^1 P^{(s)}(\lambda)\,ds, \qquad I = \int_0^\infty \lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda, \qquad C_v = \frac{2I}{\pi^2}.$$

**Lemma 0 (the constant; proved reduction, computed value).** With $d_j = \|\theta_j\|$ the distance to the nearest integer, line $j$ is non-empty iff $d_j < W_j/2$ and holds at least two points iff $1 - d_j < W_j/2$. Hence, with $j_1 = j_1(\lambda, \varphi)$ the first $j$ with $W_j \ge 1$ (i.e. $j + \varphi \ge \lambda/8$), $P(\text{edge}\mid\lambda, \varphi, s)$ is the circle measure of the arc $B_{j_1}$ (length $W_{j_1} - 1$, centre $-j_1 s + 1/2$; the whole circle if $W_{j_1} \ge 2$) minus the union of the arcs $A_j$, $j < j_1$ (length $W_j$, centre $-js$): a finite union-of-arcs computation. Consequences:

- $P_{\rm edge}(\lambda) = 1 - \lambda/4$ for $0 < \lambda \le 2$ (proved), contributing $\int_0^2 \lambda^{-1/3}(1 - \lambda/4)\,d\lambda = \tfrac32 2^{2/3} - \tfrac{3}{20}2^{5/3} = 1.904881$ to $I$.
- $P_{\rm edge}(\lambda) \le 4/\lambda$ for all $\lambda$ (proved): let $j_1$ be the first line with $W_{j_1} \ge 1$; then $j_1 - 1 + \varphi < \lambda/8$ (or $j_1 = 0$), so $W_{j_1}^2 = 8(j_1 + \varphi)/\lambda < 1 + 8/\lambda$ and $W_{j_1} - 1 < \sqrt{1 + 8/\lambda} - 1 \le 4/\lambda$ exactly, for every $\lambda > 0$; for fixed $(\varphi, s)$ the set of $\theta_0$ with two points on that line is an arc of length $W_{j_1} - 1$. (Checked: $\max (W_{j_1} - 1)/(4/\lambda) = 0.990$ on a grid; the truth is $8/(3\lambda^2)$.) In particular $\int_\Lambda^\infty \lambda^{-1/3}P_{\rm edge}\,d\lambda \ll \Lambda^{-1/3}$.
- $P_{\rm edge}(\lambda) = \frac{8}{3\lambda^2} + \frac{32}{3\lambda^4} + O(\lambda^{-6})$ as $\lambda \to \infty$ (exact from the closed form of h81, section 114; the closed form loses digits in double precision for $\lambda > 4000$, use the series there).
- $I = 2.712521697793 \pm 3\cdot10^{-10}$ (computed: closed form of $P_{\rm edge}$ for $\lambda \ge 8$ with the exact tail series $8/(3\lambda^2) + 32/(3\lambda^4) + 768/(5\lambda^6) + 73216/(21\lambda^8)$, [h81](../gap/h81/), section 114; $2.7125216975 \pm 4\cdot10^{-10}$ by the exact-in-$s$ reduction of [h76](../gap/h76/), section 112; earlier $2.712520 \pm 10^{-5}$ by exact $\theta_0$-measure, Gauss–Legendre in $\varphi$ and $\log\lambda$, two $s$-grid resolutions agreeing to $3\cdot10^{-6}$, analytic tail beyond $512$; an independent Monte Carlo with $8\cdot10^7$ samples agrees within $1.4$ standard errors). Hence
$$C_v = \frac{2I}{\pi^2} = 0.549672, \qquad \frac{4I}{\pi} = 3.45368, \qquad c' := 2^{1/3}C_v = 0.69253 .$$

$P^{(s)}(\lambda)$ is continuous in $s$ for every $s$ (its discontinuity set in $(\varphi, \theta_0)$ is a finite union of curves for each $s$, and these move continuously with $s$).

## 1. The average vertex theorem (real dilations)

**Theorem 1 (proved modulo routine assembly).** Let $H = H(R) \to \infty$ with $H = o(R^{1/3})$. Then
$$\lim_{R \to \infty}\frac1H\int_R^{R+H} r^{-2/3}f_0(r)\,dr = C_v\,\Omega(K) .$$
For the disc of radius $1$ the condition $H = o(R^{1/3})$ may be weakened to $H = o(R)$ (real dilations; integer radii are Section 4a).

**Corollary 1 (disc).** $\Omega = 2\pi$, the limit is $4I/\pi = 3.45368$. The published limit of the same average, as quoted in Bárány's surveys (Balog and Deshouillers, *On some convex lattice polytopes*, Number Theory in Progress vol. 2, de Gruyter 1999), is "$3.453\ldots$"; every quoted digit agrees. Whether their average is over real or integer radii is not known to us (see Section 4a, Theorem I, for why this matters).

**Lemma 5B** *(proved, elementary; [h91](../gap/h91/LEMMA5B.md); notation of h91: $L_p$ the length of the $p'$-interval of a cell, $\sigma = Y/x^2$ the slope, $\delta'$ the relative $\lambda$-width of the cell, $Q_0$ an absolute constant).* For fixed $q$ and $p'$ in an interval of length $L_p \ge q$ the shifts $(p'^{-1} \bmod q)/q$ have discrepancy $\le 2^{\omega(q)}/\varphi(q) + 3q^2/(\varphi(q)L_p)$ (complete residue blocks; inversion permutes the units; no Weil input). In the band $L_p \asymp q\sigma\min(\delta', \eta)$ with $\sigma = Y/x^2$, so the cell average of $P^{(s_v)}$ tends to $P_{\rm edge}$ for $CQ_0Y^{1/3} \le x \le \sqrt Y\min(\delta', \eta)^{1/2}/C$, while Lemma 5 covers $x \gg Y^{4/9}\delta^{-2/3}$; the two regimes overlap for every fixed cell. The edges with $x \le CQ_0Y^{1/3}$ number $O(Y^{1/3})$ deterministically (disjoint $x$-projections of length $\ge q \ge 1$).

**Corollary 2 (hyperbola arc).** *(Referee h88, section 123 of the log: for $x \ll Y^{4/9}$ the Weil step of Lemma 5 is in the trivial regime, since the incomplete sum has length $q\delta$ modulo $p' \sim q\sigma$; the fix is the reciprocity with modulus $q$ without the dihedral swap, $s_v = (\bar p' \bmod q)/q + O(1/(qp'))$ (the sign convention of Section 4; the opposite orientation of $v$ gives $1 - s_v$, which preserves discrepancy), where $p'$ runs over an interval of length $\gg q$ so the shifts equidistribute with discrepancy $\ll q/L_p + 1/q$ and no Weil input; this fails only for $x \ll Y^{1/3}$ (bounded $q$; the program's band start), where the count is $O(Y^{1/3})$ deterministically, Lemma 5B.)* For the arc $\{xy = Y,\ x \in [z, A]\}$ with $z = Y^{0.41}$, $A = \sqrt Y$ (the band convention of [`../gap/h57/`](../gap/h57/) and [`../gap/h59/`](../gap/h59/)), $\kappa^{1/3}ds = (2Y/x^3)^{1/3}dx$ up to the band-end terms, so $\Omega = (2Y)^{1/3}\ln(A/z)$, and with $r^{2/3}$ replaced by the dilation parameter $Y^{1/3}$ the law reads
$$V(Y) \sim c'\,Y^{1/3}\ln(A/z) = 0.09\,c'\,Y^{1/3}\ln Y, \qquad c' = 2^{1/3}C_v = 0.69253 .$$
The arc has band ends; the lattice-line count gives $O(1)$ edges per end (measured $3 \pm 1$ at a split of the band, [`../gap/h69/`](../gap/h69/)), in any case $O(Y^{1/3})$ against the main term $Y^{1/3}\ln Y$, hence $o(1)$ relatively, and the proof below goes through with the arc in place of the closed curve (sections 61, 66, 89).

### Lemma 1 (edge criterion; proved, exact)

A primitive $v$ is the outward normal of an edge of $P_r$ iff the lattice line $L_{m^\ast}$, $m^\ast = \max\{\langle x, v\rangle : x \in rK \cap \mathbb Z^2\}$, contains at least two points of $rK \cap \mathbb Z^2$. Hence $f_0(r) = \#\{v \text{ primitive} : |L_{m^\ast(v)} \cap rK \cap \mathbb Z^2| \ge 2\}$.

*Proof.* An edge of a convex polygon is the intersection with a supporting line that contains at least two of its points; conversely a supporting line through two points of the set is an edge. Distinct edges have distinct outward normals, and a polygon has as many vertices as edges. $\square$

### Lemma 2 (lattice-line geometry; proved with explicit error)

Let $m = m_0 - j$, $j \ge 0$. In the along-line coordinate $u = \langle x, w\rangle/t^2$ (unit = lattice spacing $t$), measured from the foot of $x_v$, the points of $L_m \cap \mathbb Z^2$ lie at $u \in \theta_j + \mathbb Z$ (exact: $u(me + kw) = mN_v/t^2 + k$). The chord $L_m \cap rK$ is an open interval of width
$$W_j\bigl(1 + O((\ell/r)^2) + o(\ell/r)\bigr), \qquad \ell = \text{half-length of the chord},$$
centred at $u = r\tau_v + O((j + \varphi)/t^2)$. The constants depend on $K$ only, and for $\lambda_v \ge \varepsilon$ the widths $W_j$, $j \le J(\Lambda)$, are bounded in terms of $\varepsilon, \Lambda$, so the error is uniform there.

*Proof.* The chord lies at depth $d = (j + \varphi)/t$ below the support line; $rK$ has curvature $\kappa_v/r$ at $rx_v$. By Taylor to third order the two chord endpoints shift by the same $O(\ell^2/r)$ to first order, so the width's relative error is $O((\ell/r)^2) + o(\ell/r)$ (the stated $O(t/r)$ of the first write-up was correct and conservative). The half-length is $\sqrt{2dr/\kappa_v}$ to this accuracy, which in units $t$ is $\sqrt{2(j + \varphi)/\lambda_v} = W_j/2$. The centre shift is the third-order term $O(\ell^2/(rt)) = O((j + \varphi)/t^2)$ in units $t$. For the disc the formula is exact algebra: $W_j^2 = 8(j + \varphi)/\lambda - 4(j + \varphi)^2/t^4$ and the centre is $0$. $\square$

*Consequence.* $W_j > 1$ as soon as $j + \varphi > \lambda_v/8$, so $m^\ast = m_0 - j^\ast$ with $0 \le j^\ast \le J(\lambda_v)$, and Lemma 1 inspects a bounded number of lines. For every $v$ and $r$,
$$\mathbf 1[v \text{ is an edge normal of } P_r] = E(\lambda_v(r), s_v; \varphi, \theta_0)$$
except when some $\theta_j + k$ lies within the width error of an endpoint $\pm W_j/2$ or the centre shift matters: a set of $(\varphi, \theta_0)$ of measure $O(J(\lambda)(t/r + \lambda/t^2))$.

### Lemma 3 (Riemann-sum equidistribution per direction; proved)

Fix $v$ with $t \ge 2$ and $h(v) \ge \eta t$, and let $r$ be uniform on $[R, R + H]$. The pair $(\varphi, \theta_0)$ has two-dimensional discrepancy
$$D_v \ll \frac1t + \frac{\log H}{H} + \frac{H}{t} + \frac{1}{Ht\eta},$$
with implied constants depending on $K$ only. For the disc the term $H/t$ is absent.

*Proof.* (i) $G = rh(v)$ runs over an interval of length $Hh(v) \asymp Ht$; $m_0$ takes $M = Hh(v) + O(1)$ consecutive values and, conditionally on $m_0$, $\varphi$ is exactly uniform (boundary cells excepted, weight $O(1/M)$). (ii) Drift: $r\tau_v$ changes by $H|\tau_v| \ll H/t$ over the window, so $\theta_0 = \{m_0N_v/t^2 - c\} + O(H/t)$ with $c$ constant; for the disc $\tau_v = 0$. (iii) Erdős–Turán with $Q = \min(\lfloor H\rfloor, \lfloor t/\sqrt2\rfloor)$: the sequence $\{m_0N_v/t^2\}$ over $M$ consecutive $m_0$ has discrepancy $\ll 1/Q + M^{-1}\sum_{h \le Q}\frac{1}{h\|hN_v/t^2\|}$. By Lemma 4 the sum is $\ll t\sum_{h \le Q}1/h \ll t\log Q$, so the discrepancy is $\ll 1/Q + t\log Q/M \ll 1/t + (\log H)/H$. The choice $Q = \min(H, t/\sqrt2)$ is what makes $H \to \infty$ sufficient, with no lower bound such as $H \gg \log R$. (iv) The product of an exactly uniform coordinate with a sequence of discrepancy $D$ has two-dimensional discrepancy $\ll D$; the perturbation of (ii) adds $O(H/t)$. $\square$

*Remarks.* (a) The drift term $H/t$ with $t \asymp R^{1/3}$ is what forces $H = o(R^{1/3})$ for general $K$; the real number $N_v/t^2 - \tau_v/h(v)$ has no Diophantine control, so this is a feature of the method. For the disc only $H \to \infty$, $H = o(R)$ is needed. (b) The hypothesis $h(v) \ge \eta t$ is not without loss of generality (translating $K$ changes the lattice problem). Since $h$ vanishes at most quadratically in the angle on $S^1$, the directions with $h(v/|v|) < \eta$ have angular measure $O(\sqrt\eta)$ and form an extra tail $O(\sqrt\eta)$ in the assembly; this is where $0 \in \operatorname{int} K$ is used.

### Lemma 4 (Diophantine property of $\sqrt{-1}$; proved)

If $N^2 \equiv -1 \pmod{t^2}$ then $\|hN/t^2\| \ge 1/(\sqrt2\,t)$ for $1 \le h \le t/\sqrt2$.

*Proof.* Let $x \equiv hN \pmod{t^2}$ with $|x| \le t^2/2$. Then $h^2 + x^2 \equiv h^2(1 + N^2) \equiv 0 \pmod{t^2}$ and $h^2 + x^2 > 0$, so $h^2 + x^2 \ge t^2$, $x^2 \ge t^2/2$, and $\|hN/t^2\| = |x|/t^2 \ge 1/(\sqrt2\,t)$. $\square$

### Lemma 5 = Theorem S (equidistribution of the shifts in a cell; proved, one cited input)

Let $A$ be a region of primitive vectors of the form $\{v : v/|v| \in \Sigma,\ |v| \in [\rho_1(\sigma), \rho_2(\sigma)]\}$ with $\Sigma$ an arc and $\rho_i$ continuous with $\rho_2/\rho_1 \ge 1 + \delta$, $\rho_1 \asymp T$ (a $\lambda$-cell: the region between the curves $t = (\lambda_i r/\kappa(\sigma))^{1/3}$). Then the shifts $s_v$, $v \in A$, are equidistributed on $[0, 1)$ with discrepancy
$$D(A) \ll \frac{(\log T)^2}{T^{1/3}\,|\Sigma|\,\delta},$$
uniformly for $|\Sigma|\delta \ge T^{-1/3 + \epsilon}$.

*Proof.* Write $a = -p'$, $b = q$, $n = a^2 + b^2$, $\nu := N_v \equiv a\bar b \pmod n$. The dihedral symmetries $(a, b) \mapsto (b, a), (-a, b), (a, -b)$ send $\nu$ to $-\nu$ (for the swap, $(a\bar b)(b\bar a) = 1$ and $\nu^{-1} = -\nu$), hence $s_v \mapsto 1 - s_v$ or $s_v$, which preserves discrepancy; so it suffices to treat regions inside the octant $0 < a \le b$, where $b \ge T/\sqrt2$ and for each $b$ the admissible $a$ form an interval $I_b$ (the region is star-shaped in the octant; this is where the cell shape enters and it costs nothing).

*Reciprocity.* For coprime $a, b \ge 1$, $n = a^2 + b^2$, $\nu \equiv a\bar b \pmod n$, and $\bar a^{(b)}$ the inverse of $a$ modulo $b$:
$$\frac{\nu}{n} \equiv \frac{a}{bn} - \frac{\bar a^{(b)}}{b} \pmod 1 .$$
Indeed $\nu b = a + kn$ for an integer $k$, so $\nu/n = a/(bn) + k/b$, and reducing $\nu b - kn = a$ modulo $b$ with $n \equiv a^2$ gives $k \equiv -a\overline{a^2} = -\bar a \pmod b$. The first term is at most $1/b^2 \le 2/T^2$.

*Weyl sums.* For $h \ge 1$, $W_h = \sum_{v \in A}e(h\nu/n) = \sum_b\sum_{a \in I_b, (a, b) = 1}e(-h\bar a/b) + O(h|A|/T^2)$. Completing the inner incomplete sum, $\sum_{a \in I_b, (a,b)=1}e(-h\bar a/b) = \frac1b\sum_{c \bmod b}\hat{\mathbf 1}_{I_b}(c)S(-h, c; b)$ with $\sum_c|\hat{\mathbf 1}_{I_b}(c)| \ll b\log b$ and the Weil–Estermann bound $|S(-h, c; b)| \le \tau(b)\gcd(h, c, b)^{1/2}b^{1/2}$ (the only external input). So the inner sum is $\ll h^{1/2}\tau(b)b^{1/2}\log b$ uniformly in the interval, and $W_h \ll h^{1/2}T^{3/2}(\log T)^2 + h|A|T^{-2}$ with $|A| \asymp T^2|\Sigma|\delta$. Erdős–Turán with $T^{1/3}$ terms gives the stated discrepancy. $\square$

For the full circle this is Hooley's theorem on the roots of $\nu^2 \equiv -1 \pmod n$ (Acta Math. 1963/64); the cell version is an immediate corollary of his method, not located in print by us.

### Lemma 6 (direction counting and the two tails; proved)

(a) For an arc $\Sigma$ and $0 < \lambda_1 < \lambda_2$, the number of primitive $v$ with $v/|v| \in \Sigma$ and $\lambda_v(r) \in [\lambda_1, \lambda_2]$ is
$$\frac{6}{\pi^2}\int_\Sigma\int_{\lambda_1}^{\lambda_2}\frac13\Bigl(\frac{r}{\kappa(\sigma)}\Bigr)^{2/3}\lambda^{-1/3}\,d\lambda\,d\sigma + O(r^{1/3}\log r),$$
by Möbius inversion over the cell (primitive points in a region of area $A$ and piecewise smooth boundary of length $L$: $\frac{6}{\pi^2}A + O(L\log L)$), using $t\,dt = \frac13(r/\kappa)^{2/3}\lambda^{-1/3}d\lambda$.

(b) Tail $\lambda \ge \Lambda$: an edge with normal $v$ has two lattice points on one line at distance $\ge t$, so its length is $\ge t$; the edges have total length $\le \operatorname{per}(P_r) \le rL(K)$; edges with $\lambda_v \ge \Lambda$ have $t \ge (\Lambda r/\kappa_{\max})^{1/3}$, so there are at most $L(K)\kappa_{\max}^{1/3}\Lambda^{-1/3}r^{2/3}$ of them: a contribution $\ll \Lambda^{-1/3}$ to $r^{-2/3}f_0$, deterministically.

(c) Tail $\lambda \le \varepsilon$: at most $\ll (\varepsilon r)^{2/3}$ primitive $v$ have $t \le (\varepsilon r/\kappa_{\min})^{1/3}$: contribution $\ll \varepsilon^{2/3}$.

(d) The model tails: $\int_0^\varepsilon \lambda^{-1/3}d\lambda \ll \varepsilon^{2/3}$ and, by $P_{\rm edge} \le 4/\lambda$ (Lemma 0), $\int_\Lambda^\infty\lambda^{-1/3}P_{\rm edge}\,d\lambda \ll \Lambda^{-1/3}$. $\square$

### Proof of Theorem 1

Fix $\varepsilon, \Lambda, \eta$ and a partition of $S^1$ into arcs $\Sigma_i$ on which $\kappa$ varies by a factor $1 + \eta$ and on which either $h \ge \eta$ or $h < 2\eta$ (the latter arcs have total measure $O(\sqrt\eta)$). By Lemma 1, $f_0(r) = \sum_v\mathbf 1[v \text{ edge normal}]$. Drop the directions with $\lambda_v \notin [\varepsilon, \Lambda]$ and those in the small-$h$ arcs: by Lemma 6(b, c) and Lemma 3(b) this changes $r^{-2/3}f_0$ by $O(\varepsilon^{2/3} + \Lambda^{-1/3} + \sqrt\eta)$ uniformly in $r$. For the remaining $v$, $t \asymp (r/\kappa)^{1/3}$ and $\lambda_v(r)$ varies by $1 + O(H/R)$ over the window; freeze it at $\lambda_v(R)$ at the cost of a threshold perturbation absorbed as in Lemma 2. Exchange the $r$-average with the finite sum over $v$ ($\ll R^{2/3}$ terms).

For each $v$, $E$ is the indicator of a subset of $[0, 1)^2$ bounded by finitely many smooth curves ($J(\Lambda)$ thresholds). For such a set the Koksma–Hlawka inequality does not apply directly; instead, by the isotropic discrepancy bound in dimension two (a set with boundary of finite length is approximated from inside and outside by unions of $O(D^{-1/2})$ boxes with total error $O(D^{1/2})$), Lemma 3 gives
$$\frac1H\int_R^{R+H}E\,dr = P^{(s_v)}(\lambda_v) + O\bigl(D_v^{1/2} + J(\Lambda)(t/R + \Lambda/t^2)\bigr),$$
with $D_v \ll R^{-1/3} + (\log H)/H + HR^{-1/3} + 1/(HR^{1/3}\eta) = o(1)$ uniformly. Sum over $v$ in a fixed arc $\Sigma_i$ and a fixed $\lambda$-cell: the number of terms is given by Lemma 6(a), and by Lemma 5 the average of $P^{(s_v)}(\lambda)$ over them tends to $\int_0^1P^{(s)}(\lambda)\,ds = P_{\rm edge}(\lambda)$, since $P^{(s)}$ is bounded and continuous in $s$. Hence
$$\frac1H\int_R^{R+H}r^{-2/3}f_0(r)\,dr = \frac{2}{\pi^2}\sum_i\int_{\Sigma_i}\kappa(\sigma)^{-2/3}\,d\sigma\int_\varepsilon^\Lambda\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda\,(1 + O(\eta)) + O(\varepsilon^{2/3} + \Lambda^{-1/3} + \sqrt\eta) + o(1).$$
Let $R \to \infty$, then $\eta \to 0$, $\varepsilon \to 0$, $\Lambda \to \infty$. With $d\sigma = \kappa\,ds$, $\int_{S^1}\kappa^{-2/3}d\sigma = \int_{\partial K}\kappa^{1/3}ds = \Omega(K)$, and the limit is $(2/\pi^2)I\,\Omega(K)$. All error terms except those of Lemmas 3 and 5 are uniform in $r$. $\square$

## 2. Almost all real dilations

**Theorem 2 (proved modulo routine assembly; the disc included).** Let $H \to \infty$, $H = o(R^{1/3})$. For every $\delta > 0$,
$$\frac1H\bigl|\{r \in [R, R + H] : |r^{-2/3}f_0(r) - C_v\Omega(K)| > \delta\}\bigr| \to 0 \qquad (R \to \infty),$$
so the exceptional set of real $r$ has Lebesgue density zero.

*Proof.* (i) *Each direction is a linear flow on $\mathbb T^2$.* Since $m_0N_v/t^2 \equiv (G_v - \varphi)s_v$, $\theta_0 = \{s_vG_v - s_v\{G_v\} - r\tau_v\}$ and
$$E_v(r) := \mathbf 1[v \text{ edge normal of } P_r] = F_v(G_v \bmod 1,\ s_vG_v \bmod 1), \qquad F_v(x, y) = E(\lambda_v, s_v; x, y - s_vx - c_v),$$
with $c_v = r\tau_v$ frozen at $r = R$ (error $O(H/t)$). $F_v$ is well defined on the torus because $E(\lambda, s; 1^-, \theta) = E(\lambda, s; 0, \theta + s)$ (raising $m_0$ by one re-indexes the lines and shifts $\theta_0$ by $s$). Along $r$ the point $(G_v, s_vG_v)$ moves on the line of direction $h(v)(1, s_v)$.

(ii) *A pair is a linear flow on $\mathbb T^4$.* $E_vE_w = (F_v \otimes F_w)(r\omega_{vw})$ with $\omega_{vw} = (h_v, h_vs_v, h_w, h_ws_w)$. For $k \in \mathbb Z^4$, $\langle k, \omega_{vw}\rangle = h_vA + h_wB$ with $A = k_1 + k_2s_v$, $B = k_3 + k_4s_w$; by Lemma 4, $0 < |k_2| \le t_v/\sqrt2$ implies $|A| \ge 1/(\sqrt2 t_v)$, and $A = 0$ iff $k_1 = k_2 = 0$ when $|k_2| < t_v^2$. Call $(v, w)$ $Q$-resonant if some $k$ with $\|k\|_\infty \le Q$, $A \ne 0 \ne B$, has $|h_vA + h_wB| < Q^5/H$. By Erdős–Turán–Koksma on $\mathbb T^4$ a non-resonant pair has discrepancy $D_4 \ll 1/Q + (\log Q)^2/H$ (the terms with $B = 0$ or $A = 0$ are the single-direction terms, each $\gg 1$ in frequency), and since $F_v \otimes F_w$ is the indicator of a set with boundary of finite three-dimensional Minkowski content (bounded in terms of $J(\Lambda)$),
$$|\operatorname{Cov}_r(E_v, E_w)| \ll Q^{-1/4} + H^{-1/4}\log Q + J(\Lambda)(T/R + \Lambda/T^2 + H/T) = o(1)$$
uniformly over non-resonant pairs, with $T = R^{1/3}$.

(iii) *Resonant pairs are few.* Let $\mathcal D$ be the directions with $\lambda_v(R) \in [\varepsilon, \Lambda]$, $D = |\mathcal D| \asymp T^2$. For $(k_1, k_2) \ne 0$ with $|k_i| \le Q$ put $X_v = h(v)(k_1 + k_2s_v)$. *Claim:* for every interval $I$ of length $\eta \le 1$, $\#\{v \in \mathcal D : X_v \in I\} \ll QT^{-1/12}D + \eta T + T^{2/3}$. If $k_2 = 0$, $\{v : h(v) \in [x, x + \eta/|k_1|]\}$ is the set of lattice points in a shell between two dilates of the polar body $K^\circ$ ($C^2$, positive curvature), which holds $\ll \eta T + T^{2/3}$ points by the lattice-point theorem for such bodies. If $k_2 \ne 0$, $X_v = T\Phi(v/T, s_v)$ with $|\partial_s\Phi| \ge h_{\min}c_1 > 0$, so $X_v \in I$ forces $s_v$ into an interval of length $\ll \eta/T$ around a smooth function of $v/T$ with gradient $\ll Q$; cut the region into cells of angular and relative radial width $T^{-1/8}$; on a cell that interval is contained in one interval of length $\ll \eta/T + QT^{-1/8}$, and Lemma 5 (discrepancy $(\log T)^2T^{-1/12}$ on such cells) bounds the count by $\#(\text{cell})\cdot O(QT^{-1/8} + (\log T)^2T^{-1/12})$. Summing over $k$ and $w$ with $\eta = Q^5/H$, the resonant pairs number $\ll Q^5T^{-1/12}D^2$. With $Q = \min(\lfloor\log T\rfloor, \lfloor H^{1/6}\rfloor) \to \infty$ this is $o(D^2)$. For the disc the same-norm pairs ($|v| = |w|$, exact resonance) number $\sum_{n \le 4T^2}r_2^{\ast}(n)^2 \asymp T^2\log T = o(D^2)$ and are included in this count.

(iv) *Variance.* $f_0 = \sum_{v \in \mathcal D}E_v + \Delta$ with $|\Delta| \le C(\varepsilon^{2/3} + \Lambda^{-1/3})R^{2/3}$ deterministically (Lemma 6(b, c)), so
$$\operatorname{Var}_r\Bigl(\sum_{\mathcal D}E_v\Bigr) \le D + \#\{\text{resonant}\} + D^2\sup_{\text{non-res}}|\operatorname{Cov}| = o(D^2) = o(R^{4/3}),$$
and $\operatorname{Var}_r(r^{-2/3}f_0) \to 0$ after $\varepsilon \to 0$, $\Lambda \to \infty$. Theorem 1 centres the window mean; Chebyshev gives the window statement; covering $[X/2, X]$ by windows gives density zero. $\square$

Quantitatively, the proof gives $\operatorname{Var}_r(\sum E_v) \ll D^2(Q^{-1/4} + Q^5T^{-1/12})$, hence with $Q = T^{1/63}$ a power saving $\operatorname{Var} \ll D^2T^{-1/252}$. This rate is far from the truth $\operatorname{Var} \asymp D$ (section 75) and is used only in Theorem 5.

## 3. Deterministic oscillation

**Theorem 3 (Theorem L for the disc; proved).** Assume the lattice remainder of the disc is $o(\rho^{2/3})$ (van der Corput 1923, exponent $33/50$). For every $\varepsilon \in (0, 1)$ put $c(\varepsilon) = \varepsilon^4/(12(4\pi)^4)$. For all $R \ge R_0(\varepsilon)$, all $r \in [R, 2R]$ and all $0 < \Delta \le c(\varepsilon)R^{-1/3}$,
$$|f_0(r + \Delta) - f_0(r)| \le 5\varepsilon R^{2/3}.$$

*Proof.* Let $P = P_r$, $P' = P_{r + \Delta}$, $N$ the entering lattice points, $h_P(u) = \max_P\langle u, \cdot\rangle$.

*Step 0.* $|N| \le 2\pi r\Delta + \pi\Delta^2 + o(R^{2/3}) \le 4\pi cR^{2/3} + o(R^{2/3})$.

*Step 1 (gained edges $\le 2|N|$).* A gained edge normal $u$ has a supporting line $\ell'$ of $P'$ that either coincides with the supporting line of $P$ (then it had at most one old point and has at least two new ones) or lies beyond it (then all its lattice points are new); so every gained edge carries a point of $N$ on $\partial P'$, and a boundary lattice point lies on at most two edges. Moreover a gained edge has a vertex of $P'$ in $N$ as an endpoint.

*Step 2 (lost edges are in directions of support increase).* If $h_{P'}(u) = h_P(u)$ the supporting line is unchanged and still carries its two old points, so $u$ remains an edge normal. Hence a lost $u$ has $h_{P'}(u) > h_P(u)$, realised by a vertex $z \in N$ of $P'$.

*Step 3 (depth).* For primitive $u$ with $|u| = t \le \sqrt r$, the depth $d_u = r - h_P(u)/t$ of the supporting line below the tangent satisfies $d_u \le t^2/(2r) + 1/t$: the chord at depth $d$ has length $2\sqrt{2rd - d^2} \ge 2t$ as soon as $d \ge t^2/(2r)(1 + t^2/4r^2)$, a segment of length $\ge 2t$ on a lattice line of primitive direction $u^\perp$ holds two lattice points, and the lattice lines are spaced $1/t$. (Tight: the ratio $d_u/\text{bound}$ reaches $0.995$ on real hulls.)

*Step 4 (visibility).* If $z \in N$ and $\langle u, z\rangle > h_P(u) = t(r - d_u)$, the angle $\alpha$ between $u$ and $z$ satisfies $1 - \cos\alpha < (\Delta + d_u)/(r + \Delta)$, so $\alpha \le \sqrt{2(\Delta + d_u)/r}\,(1 + 2\alpha^2)$.

*Step 5 (thin arcs).* Two primitive vectors of length $\le U$ have $|u \times u'| \ge 1$, hence angle $\ge 1/U^2$; an arc of width $2\alpha$ holds at most $2\alpha U^2 + 1$ of them.

*Step 6 (count).* With $\eta = \sqrt{\varepsilon/2}$, $M = 4\pi/\varepsilon$, $U_0 = \eta R^{1/3}$, $U = MR^{1/3}$: lost normals with $t < U_0$ are at most $\pi U_0^2 = (\pi/2)\varepsilon R^{2/3}$; with $t > U$ at most $\operatorname{per}(P)/U \le \varepsilon R^{2/3}$ (Lemma 6(b)); with $U_0 \le t \le U$, Steps 3–5 give at most $2\alpha U^2 + 1 \le 3(4\pi)^3\varepsilon^{-3}$ per new vertex, total $\le 12(4\pi)^4c\varepsilon^{-3}R^{2/3} + o(R^{2/3}) = \varepsilon R^{2/3} + o(R^{2/3})$. Gained edges $\le 2|N| \le \varepsilon R^{2/3}$. $\square$

For general $K$ the same proof runs with $d_u \le \kappa_{\max}t^2/(2r) + 1/t$ and $\alpha \le C\sqrt{(\Delta + d_u)/r}$, given the lattice remainder $o(r^{2/3})$ for $K$: van der Corput's 1920 second-derivative method gives only $O(r^{2/3})$ for $C^2$ boundaries with $\kappa > 0$; the $o(r^{2/3})$ needs a higher-derivative test and hence $C^3$ (classical van der Corput method; Huxley's $131/208$ needs more regularity).

**Theorem 3′ (Theorem L for the hyperbola arc; proved, elementary).** Let $S(Y) = \{(a, \lfloor Y/a\rfloor + 1) : a \in (z, A]\}$, $z = Y^{0.41}$, $A = \sqrt Y$, $P(Y)$ its lower convex hull and $V(Y)$ the number of vertices. For every $\varepsilon_0 \in (0, 1)$ there are $\eta, \Lambda, M_0$ and $Y_0$, depending on $\varepsilon_0$ only, such that for all $Y \ge Y_0$ and all $0 < \Delta \le Y^{1/3}/\max_{m \le 2Y}d(m)$,
$$|V(Y + \Delta) - V(Y)| \le \varepsilon_0\,Y^{1/3}\ln Y .$$
The threshold $Y_0$ depends on $\varepsilon_0$; the bound does not improve as $\Delta/Y^{1/3} \to 0$ (two of its three terms are $\Delta$-free), and it is purely asymptotic.

*Proof.* With $K = \{xy > Y\}$, $K' = \{xy > Y + \Delta\} \subset K$ over the band, $P$ and $P'$ are the lower hulls of nested lattice sets and $N = (K \setminus K') \cap \mathbb Z^2$. *Step 0:* each $(a, m) \in N$ is a divisor pair of $m' = am \in (Y, Y + \Delta]$, so $|N| \le \sum_{Y < m' \le Y + \Delta}d(m') \le Y^{1/3}$; no lattice remainder is needed. *Steps 1–2:* as in Theorem 3 for nested convex sets. *Ranges, cut by $\lambda_u = 2n^{3/2}/\sqrt Y$ with $n = qp'$ the edge direction (not by $|u|$, which varies from $Y^{1/6}$ to $Y^{0.26}$ across the band while $\lambda \asymp 1$):* small $\lambda_u < 2\eta^2$: at most $\sum_{n < \eta^{4/3}Y^{1/3}}d(n) \le C\eta^{4/3}Y^{1/3}\ln Y$ directions; large $\lambda_u > 2\Lambda$: edges of $P'$ with direction $(q, p')$ span $\Delta x \ge q$, and in a dyadic sub-band $x \in (X, 2X]$ the slope gives $q \ge \Lambda^{1/3}Y^{1/6}X/\sqrt Y$, so the disjoint $x$-projections allow at most $\Lambda^{-1/3}Y^{1/3}$ such edges per sub-band and $\le 0.13\Lambda^{-1/3}Y^{1/3}\ln Y$ in all; middle range: local depth $d_u \le (\lambda_u/2 + 1)(1 + o(1))/t$ (chord of length $\ge 2t$ holds two points; the chord is $o(x_u)$ so one curvature serves), local visibility $\alpha^2 \le C\kappa_u(\Delta_\perp + d_u')$ with $\Delta_\perp \le \Delta x/Y$, and the affine bookkeeping $\Delta_\perp/\kappa_u^{1/3} \asymp \Delta/Y^{1/3} \le 1$, $d_u'/\kappa_u^{1/3} \le \Lambda + \eta^{-2/3}$ shows that $\alpha U_z^2$ for the admissible $t \le U_z = (2\Lambda/\kappa_z)^{1/3}$ is a constant $M_0(\varepsilon_0)/3$ independent of $z$ and $Y$. Step 5 as before; the middle range contributes $\le M_0|N| \le M_0Y^{1/3}$, gained edges $\le 2Y^{1/3}$. Choose $\eta, \Lambda$ with $C\eta^{4/3} + 0.13\Lambda^{-1/3} \le \varepsilon_0/2$, then $Y$ large. $\square$

*Remark on constants.* In the band convention $V = 0.09\,c'\,Y^{1/3}\ln Y$, so $\varepsilon_0Y^{1/3}\ln Y$ is relative $16\varepsilon_0$. The constants of the proof are astronomically weak: a relative $5$ % needs $\Lambda \sim 6.5\cdot10^5$, $M_0 \sim 4\cdot10^7$ and $\ln Y \gtrsim 3\cdot10^{10}$. The lossy step is the perimeter bound for the large-$\lambda$ range, where the truth is $P_{\rm edge} \sim 8/(3\lambda^2)$. On real hulls at $Y = 10^8, 10^9$ the maximal $|\Delta V|/V$ over $\Delta = 0.1Y^{1/3}$ is $0.035$ and $0.023$.

## 4. Integer parameters and primes (hyperbola arc)

Notation: $r = \sqrt Y$, $h_v = 2\sqrt n$ with $n = qp'$, $G_v = 2\sqrt{nY}$, $s_v = (p'^{-1} \bmod q)/q$, $T = Y^{1/6}$, $\mu(Y) = c'Y^{1/3}\ln(A/z)$.

**Theorem 4 (integer $Y$; proved modulo routine assembly).** Let $H_Y = H_Y(Y_0)$ with $H_Y/\sqrt{Y_0} \to \infty$ and $H_Y = o(Y_0^{2/3})$. Then (a) $\frac1{H_Y}\sum_{Y_0 \le Y < Y_0 + H_Y}V(Y) = \mu(Y_0)(1 + o(1))$; (b) for every $\delta > 0$, $\#\{Y \in [Y_0, Y_0 + H_Y] \cap \mathbb Z : |V(Y)/\mu(Y) - 1| > \delta\} = o(H_Y)$; indeed $\operatorname{Var}_{\rm int}V := \frac1{H_Y}\sum_Y(V(Y) - \bar V)^2 \ll \mu^2T^{-1/252}$.

*Proof.* A step $Y \to Y + 1$ moves $G_v$ by $\delta_v = h_v(1 + O(1/Y))/(2r) \asymp Y^{-1/3} \ll 1$: the integer parameter samples the real one at a fine mesh (in contrast with integer *radii* of the disc, where one step moves $G_v$ by $|v| \gg 1$; section 79). Two substitutions carry Theorems 1 and 2 over, with $H := H_Y/(2R)$, $R = \sqrt{Y_0}$, so that $H \to \infty$, $H = o(R^{1/3})$.

*Lemma 3 (sampled).* Over real $r$ the pair $(\varphi, \theta_0)$ is a function of $G$ alone (the drift is frozen as before), and over an interval of $G$ of length $\Lambda_G = h_vH$ the real-parameter measure of $\{G : (\varphi, \theta_0) \in B\}$ is $\Lambda_G|B| + O(q + 1)$ for every box $B$ ($\lfloor G\rfloor s_v \bmod 1$ has exact period $q \le \sqrt n \ll h_v$). The integer parameter samples $G$ monotonically at mesh $\delta_v < 1$ (varying by $1 + O(H_Y/Y_0)$ over the window): in each unit interval of $G$ there are $1/\delta_v + O(1)$ samples with $\lfloor G\rfloor$ constant and $\{G\}$ at mesh $\delta_v$, so $\#\{Y : (\varphi, \theta_0) \in B\} = (\Lambda_G|B| + O(q))/\delta_v + O(\Lambda_G)$ against $H_Y = \Lambda_G/\delta_v(1 + o(1))$: discrepancy $\ll q/(h_vH) + \delta_v + 1/H_Y = o(1)$ uniformly over $\lambda_v \in [\varepsilon, \Lambda]$.

*Pair phases.* For modes $(v, k)$, $(w, l)$ with $|k|, |l| \le Q$, the integer-window average of $e(2c\sqrt Y)$, $c = (k_1 + k_2s_v)\sqrt n - (l_1 + l_2s_w)\sqrt{n'}$, is $\ll \min(1, 1/(H|c|))$, the bound used for the real window: $f(Y) = 2c\sqrt Y$ has $f'(Y) = c/\sqrt Y$ monotone with $|f'| \le 8QT/R \le 1/2$ for $Q \le T^2/16$, so Kusmin–Landau gives $|\sum_Ye(f(Y))| \ll R/|c|$ when $|c| \ge 1/H$, and the trivial bound $H_Y$ otherwise; divide by $H_Y = 2RH$. The resonance count of Theorem 2(iii) is blind to the parameter. $\square$

**Theorem 5 (almost all primes; proved modulo routine assembly).** Fix $\theta \in (7/12, 2/3)$, $H_Y = Y_0^\theta$, $\delta > 0$. Then
$$\#\{p \text{ prime} \in [Y_0, Y_0 + H_Y] : |V(p)/\mu(p) - 1| > \delta\} = o\bigl(\pi(Y_0 + H_Y) - \pi(Y_0)\bigr),$$
with exceptional fraction $\le 128\,\delta^{-2}\operatorname{Var}_{\rm int}V/\mu^2 + o(1) \ll \delta^{-2}Y_0^{-1/1512}$. The same holds for $\{p + h\}$ with $h$ fixed, hence for both endpoints of a window $(p, p + h]$ at once.

*Proof.* Put $\Delta = Y_0^{1/4}$ and cut the window into blocks of $\Delta$ consecutive integers. Choose $\varepsilon_0$ so that Theorem 3′ gives $|V(Y') - V(Y)| \le (\delta/4)\mu(Y_0)$ for $|Y' - Y| \le \Delta$ and $Y \ge Y_0$ large; note $\mu$ moves by $o(\mu)$ across a block.

(a) *Levels.* If a block contains a prime $p$ with $|V(p) - \mu(p)| > \delta\mu$, then every integer $Y$ of the block has $|V(Y) - \mu(Y)| > \delta\mu - (\delta/4)\mu - o(\mu) \ge (\delta/2)\mu$: the block is bad as a whole. After centring by Theorem 4(a), $|\bar V - \mu| = o(\mu)$, so every integer of a bad block has $|V(Y) - \bar V| > (\delta/4)\mu$ for $Y_0$ large.

(b) *Few bad integers.* By Chebyshev with Theorem 4(b), $\#\{Y : |V(Y) - \bar V| > (\delta/4)\mu\} \le 16H_Y\operatorname{Var}_{\rm int}V/(\delta^2\mu^2) =: \beta H_Y$, $\beta = o(1)$. Since bad blocks consist of bad integers only, $\#\{\text{bad blocks}\} \le \beta H_Y/\Delta$.

(c) *Brun–Titchmarsh* (Montgomery and Vaughan, Mathematika 1973: $\pi(x + y) - \pi(x) \le 2y/\ln y$): each block holds at most $2\Delta/\ln\Delta = 8\Delta/\ln Y_0$ primes, so the bad primes number $\le 8\beta H_Y/\ln Y_0$.

(d) *Primes in the window* (Huxley, *On the difference between consecutive primes*, Invent. Math. 15 (1972): $\pi(x + x^\theta) - \pi(x) \sim x^\theta/\ln x$ for $\theta > 7/12$): the window holds $(1 + o(1))H_Y/\ln Y_0$ primes. Dividing, the exceptional fraction is $\le 8\beta(1 + o(1)) = 128\delta^{-2}\operatorname{Var}_{\rm int}V/\mu^2 + o(1)$. For $\{p + h\}$ shift the counts; the block argument is unchanged. $\square$

No equidistribution of primes in short blocks is used; the fraction of bad primes equals the fraction of bad integers up to the constant $128/\delta^2$. *Meaning:* $V(p)$ is the hull size of the window-parity computation at $Y = p$ (section 29), so the cost $x^{1/3}h^{1/6}$ of the candidate-free primality decision is exact, with constant $c'$, at all but a vanishing fraction of primes in every window of length $p^\theta$, $\theta > 7/12$.

## 4a. Integer radii of the disc

Theorem 1 averages over real dilations and Theorem 4 over integer parameters of the hyperbola. The disc at integer radii is a third situation: the phases of a direction are then read off a single Kronecker orbit, and a positive proportion of directions carry an exact integer relation that stops the orbit from averaging. This section states the resulting law. Sources: [`../gap/h89/DERIVATION.md`](../gap/h89/DERIVATION.md) (with the referee corrections appended), [`../gap/h92/PROOF.md`](../gap/h92/PROOF.md), [`../gap/h95/REPORT.md`](../gap/h95/REPORT.md), [`../gap/h46/`](../gap/h46/), [`../gap/h52/`](../gap/h52/); sections 79, 93, 124, 127, 128 of the log.

**Set-up.** Let $D_r$ be the disc of radius $r$ and $v = (p', -q)$ a primitive direction with $t = |v|$, $n = t^2$, as in Section 0. Here $h(v) = t$, so $G_v(r) = rt$ and the depth phase is $\varphi_r = \{rt\} = \{r\sqrt n\}$; the torsion phase is $\theta_r = \{\lfloor rt\rfloor N/n\}$ with $N \equiv qp'^{-1} \pmod n$, which equals the standard glue $aq + bp' \bmod n$ for any $a, b$ with $ap' - bq = 1$ (multiply by $p'$ and use $p'^2 \equiv -q^2$). Writing $s = N/n$,
$$\theta_r = \{rts - \varphi_rs\},$$
so $(\varphi_r, \theta_r)$ is the image of the point $r\,(\sqrt n, N/\sqrt n) \bmod 1$ of the two-torus under the measure-preserving shear $(x, y) \mapsto (x, y - sx)$. For integer $r$ the pair is therefore a **Kronecker point** with frequency vector $\alpha_v = (\sqrt n, N/\sqrt n)$; it is not a point of a circle of length $n$ (that reading would need $N \equiv 1$). The edge indicator of Lemma 1 is an exact function $E_v(\varphi_r, \theta_r)$ for the disc, so the integer-radius vertex count is the per-direction model evaluated along the orbits $r \mapsto r\alpha_v \bmod 1$, $r \in [R, R + H)$.

**Lemma I.1 (proved).** $N^2 \equiv -1 \pmod n$, hence $w_v := (N^2 + 1)/n$ is a positive integer.

*Proof.* $\gcd(p', n) = \gcd(p', q^2) = 1$, so $N$ exists, and $N^2 \equiv q^2p'^{-2} \equiv -1$ because $p'^2 \equiv -q^2 \pmod n$. $\square$ (Checked on 57314 directions of the shell $t \in [200, 400]$ and on 400 random directions by the referee: 0 failures.)

**Lemma I.2 (exact Diophantine dichotomy; proved).** Let $k = (k_1, k_2) \ne 0$ be a mode, $K = |k_1| + |k_2|$, $A = k_1n + k_2N \in \mathbb Z$, $j$ the nearest integer to $A/\sqrt n$, and $D = A^2 - j^2n$. Then $D \equiv -k_2^2 \pmod n$ and
$$\|k\cdot\alpha_v\| = \Bigl\|\frac{A}{\sqrt n}\Bigr\| = \frac{|D|}{\sqrt n\,|A + j\sqrt n|}.$$
Exactly one of the following holds.

- $D = -k_2^2$, i.e. $(A^2 + k_2^2)/n = j^2$ is a perfect square. The direction is **frozen for the mode** $k$: an integer relation of its frequency vector, and $\|k\cdot\alpha_v\| \asymp k_2^2/(K n^{3/2})$ (equal to $0$ when $k_2 = 0$, the Pythagorean case $t \in \mathbb Z$).
- $|D| \ge n - k_2^2$, and then
$$\|k\cdot\alpha_v\| \;\ge\; \frac{n - k_2^2}{\sqrt n\,(2|A| + \sqrt n)} \;\ge\; \frac{1 - k_2^2/n}{(2|k_1| + 2|k_2|)\sqrt n + 1}.$$

There is nothing in between. Equivalently, with the integer $M_v(k) := k_1^2n + 2k_1k_2N + k_2^2w_v = (A^2 + k_2^2)/n$, one has $\|k\cdot\alpha_v\| = \|\sqrt{M_v(k) - k_2^2/n}\|$, and $v$ is frozen for $k$ iff $M_v(k)$ is a perfect square.

*Proof.* $A/\sqrt n - j = (A^2 - j^2n)/(\sqrt n\,(A + j\sqrt n))$ gives the identity; $D \equiv A^2 \equiv k_2^2N^2 \equiv -k_2^2 \pmod n$ by Lemma I.1, so $D = -k_2^2 + mn$ with $m \in \mathbb Z$; $m = 0$ is the first case and $m \ne 0$ gives $|D| \ge n - k_2^2$; the last bound uses $|A| < Kn$ and $|j\sqrt n| \le |A| + \sqrt n/2$. $\square$ (Checked on $142 \times 168$ and, by the referee, on $115200$ direction–mode pairs with $n \le 1.8\cdot10^5$, $|k|_\infty \le 8$: the identity exact to $10^{-40}$, no $D$ with $0 < |D + k_2^2| < n$, no bound violation, minimum ratio to the bound $1.0006$.) The bound is attained up to a constant by the near-axis directions $q = 1$, where $\|\sqrt n\| = 1/(2p') + O(p'^{-3})$.

**Theorem I.3 (per-direction equidistribution; proved modulo the Erdős–Turán–Koksma form of [`../gap/h46/`](../gap/h46/)).** Let $v$ be non-frozen for every mode with $|k|_\infty \le Q$, $Q \le t/\sqrt2$. Then the Kronecker points $r\alpha_v \bmod 1$, $r \in [R, R + H)$, have two-dimensional discrepancy
$$D_H(v) \ll \frac1Q + \frac{tQ\log Q}{H}, \qquad\text{hence}\qquad D_H(v) \ll \sqrt{\frac{t\log H}{H}} \quad\text{for } Q = \Bigl\lceil\sqrt{H/(t\log H)}\Bigr\rceil,$$
uniformly over such $v$. At the vertex scale $t \asymp R^{1/3}$ this is $o(1)$ as soon as $H \gg R^{1/3}\log R$, in particular for $H \ge R^{1/3 + \varepsilon}$.

*Proof.* Erdős–Turán–Koksma on $\mathbb T^2$ with the Dirichlet-kernel bound $\min(1, 1/(2H\|k\cdot\alpha_v\|))$ and Lemma I.2, $\|k\cdot\alpha_v\| \ge 1/((4K + 1)t)$ for $k_2^2 \le n/2$:
$$D_H(v) \ll \frac1Q + \sum_{0 < |k|_\infty \le Q}\frac{1}{r(k)}\cdot\frac{(4K + 1)t}{H}, \qquad r(k) = \max(1, |k_1|)\max(1, |k_2|),$$
and $\sum_{|k|_\infty \le Q}K/r(k) \ll Q\log Q$. The shear is a measure-preserving piecewise-affine bijection of $[0, 1)^2$ and $E_v$ has its discontinuities on finitely many smooth curves, so Koksma–Hlawka turns $D_H(v) \to 0$ into $\frac1H\sum_rE_v(\varphi_r, \theta_r) = \bar E_v^{\rm unif} + o(1)$, with $\bar E_v^{\rm unif}$ the $(\varphi, \theta)$-uniform average of Section 0. $\square$

No average over directions enters. The averaging hypothesis of [`../gap/h46/`](../gap/h46/) (the direction Weyl sums $W(a, b) = o(T^2)$, "Hypothesis M") is therefore not needed for $H \gg t\log t$; it is replaced by the per-direction Diophantine bound of Lemma I.2.

**Frozen orbits (relation proved; census computed).** If $v$ is frozen for the mode $k$ with $(A^2 + k_2^2)/n = j^2$, then for every integer $r$
$$k_1\varphi_r + k_2(\theta_r + s\varphi_r) + c(r) \equiv 0 \pmod 1, \qquad c(r) = \operatorname{sign}(A)\,r\,\bigl(j - \sqrt{j^2 - k_2^2/n}\bigr)$$
(exact algebra; residual below $5\cdot10^{-9}$ on 11080 resonances). The offset $c(r)$ changes by $O(1)$ only after $r$ changes by $\asymp 2jn/k_2^2$, which is of order $n^{3/2} \asymp R$ for the small modes: a frozen direction stays on its line of the torus for every window $H \ll R$, however large $H$ is relative to $R^{1/3}$, and its orbit average $\bar E_v^{\rm orbit}(R, H)$ is a line average that differs from $\bar E_v^{\rm unif}$ by an amount that depends on the window. Directions frozen for two independent modes have a rational Kronecker point and a finite orbit (5024 of them at $R = 10^5$); the exact model handles them. Census at $R = 10^5$, $H = 600$ (67736 directions at the vertex scale): the frozen class is $12$ % of the directions for modes $|k| \le 2$, $21$ % for $|k| \le 4$, $35$ % for $|k| \le 8$ and $56$ % for $|k| \le 16$; the deficit below is carried by the modes $|k| \le 4$ and the class difference is stable in the cutoff ($-0.0200, -0.0212, -0.0226, -0.0222$ for the frozen class against $-0.0016, -0.0004, +0.0010, +0.0006$ for the rest at cutoffs $2, 4, 8, 16$).

**Theorem I (integer radii; derived and registered).** For integer $r \in [R, R + H)$ with $H \to \infty$ and $H = o(R)$,
$$\frac1H\sum_r r^{-2/3}f_0(D_r) = \frac{4I}{\pi} + \Delta(R, H) + o(1), \qquad \Delta(R, H) = -4R^{-2/3} + \sum_{v\ \rm frozen}\bigl(\bar E_v^{\rm orbit}(R, H) - \bar E_v^{\rm unif}\bigr),$$
where the sum runs over the Pythagorean and frozen directions with $r^{-2/3}$-weighted window averages, and the term $-4R^{-2/3}$ is the four axis edges ($t = 1$), present at real radii and absent at integer radii because the lattice point then lies on the circle. Labels: the non-frozen class contributes its uniform average by Theorem I.3 (proved modulo the ETK form, for $H \ge R^{1/3 + \varepsilon}$); the frozen class is exact per direction (the relation above; the exact model evaluates $E_v$ along the orbit); directions frozen first at a mode $|k| > K$ lie on lines of the torus spaced $1/|k|$ apart and differ from uniform by $O(1/|k|)$ each (proved by the box discrepancy of a line), while their number is bounded only heuristically, so the mode-cutoff remainder is computed (the stability table above). The correction $\Delta(R, H)$ is negative, of size $0.014$–$0.034$ for $R \in [5\cdot10^3, 1.6\cdot10^5]$ and $H \in [600, 6000]$; it depends on both $R$ and $H$ (at fixed $H$ the frozen fraction grows with $R$ and cancels most of the $R^{-1/3}$ dilution, section 93 of the log), it has no closed form (it is the resonance census of the window), and it tends to $0$ only for $H \gg R$ (unfreezing) or in the parametrisation $x^2 + y^2 \le N$ by integer $N$, where the step $N \to N + 1$ moves $G_v$ by $\ll 1$ and Theorem 1's real-average argument applies (section 70 of the log).

**Registered test (3 of 3; [`../gap/h89/PREDICTION.txt`](../gap/h89/PREDICTION.txt), sha `bd7c977e…`, 18:25:37 UTC, written before the hull run).** $R = 10^5$, $H = 600$. Exact model: $\Delta_{\rm model} = -0.0200$ (Pythagorean $+0.0065$, other frozen $-0.0248$, non-frozen $+0.0001$); the model's real-radius reference is itself evaluated on 600 random radii and carries a sampling standard deviation of about $0.0016$ (three seeds: $-0.0200, -0.0185, -0.0168$), so the non-frozen value is consistent with $0$ at $\pm0.001$. Exact hulls: integer radii $3.43546 \pm 0.00190$, random real radii $3.45205 \pm 0.00189$ (against $4I/\pi = 3.453690$), $\Delta_{\rm hull} = -0.0166 \pm 0.0027$, at $0.6$ combined standard errors from the three-seed model mean. Independent referee hull with its own code on 100 radii: $3.4320 \pm 0.0053$ against $3.4515 \pm 0.0048$, $\Delta = -0.0195 \pm 0.0072$. Clauses: the non-frozen class unbiased within $0.002$ (pass); the hull within 2 standard errors of the model (pass); the deficit does not vanish at $H = 600 \gg 3R^{1/3} = 139$, $\Delta_{\rm hull} + 2\,{\rm se} = -0.011 < -0.005$ (pass: the conjecture that frozen directions unfreeze once $H \ge R^{1/3}$ is refuted at $4.3$ standard errors). Earlier settings ($R = 5000, 10^4, 4\cdot10^4$, [`../gap/h52/`](../gap/h52/)): $0.5, 1.9, 1.7$ standard errors. In the cell $n \in [2000, 2300]$ the small values $\|k\cdot\alpha_v\| < 1/H$ for the modes $(1, 0), (0, 1), (1, 1), (1, -1)$ number $0, 5, 2, 5$, all at frozen directions, none at non-frozen ones (a uniform model would give $0.47$ per mode); the star discrepancy of the 50400 non-frozen Kronecker points is $0.0017$ against the sampling scale $0.0045$.

**What remains open.**

1. *Hypothesis M for $H \le t$.* For $H \le t$ the Dirichlet-kernel bound of Theorem I.3 is trivial, and the needed statement is an average over the shell: by Lemma I.2, that $\sqrt{M_v(k)} \bmod 1$ is equidistributed over the shell down to scale $1/H$, the perfect squares removed. For the pure mode $(0, 1)$ this follows from the equidistribution of the roots $N$ of $x^2 \equiv -1 \pmod n$ in intervals of length $n^{1/2 + \varepsilon}$, averaged over $n$ in the shell (an $N$-interval of length $L$ covers one period of $\sqrt{w_v} \bmod 1$ only when $L \gtrsim\sqrt n$); Hooley's bound on the incomplete Kloosterman sums over roots gives intervals of length $n^{3/4 + \varepsilon}$ only (recalled, medium confidence). Computed: the discrepancy of $\sqrt{M_v} \bmod 1$ over shells $t \in [50, 400]$ decays like $t^{-0.45}$, with an excess just above the squares. Near-axis directions with $q^2 \le 2p'/H$ are deterministically non-equidistributed for $H \le t$ (fraction $\ll (tH)^{-1/2}$, harmless in the mean), so no per-direction statement holds in that range.
2. *The branch assumption for $k_2 \ge 2$.* The derived orbit form takes the branch of $\theta$ uniform for $k_2 \ge 2$; it is $6$ % smaller in size than the exact model at $R = 10^5$ ($-0.0188$ against $-0.0200$, the same gap as the $7$–$10$ % of [`../gap/h52/`](../gap/h52/)), and both share the same reference radii, so the gap is a modelling gap, not noise.
3. *A closed form for $\Delta(R, H)$.* None exists in the present form: $\Delta$ is the window's resonance census.
4. *The literature.* Whether the published disc average (Corollary 1) is over real or integer radii is not known to us; Theorem I says the two differ by $\Delta(R, H)$, about half a percent of the main term at $R \sim 10^5$.

**Status of this section.**

| statement | label |
|---|---|
| $(\varphi_r, \theta_r)$ = shear of the Kronecker point $r(\sqrt n, N/\sqrt n) \bmod 1$ | proved (exact for the disc) |
| Lemma I.1: $N^2 \equiv -1 \pmod n$, $w_v \in \mathbb Z$ | proved |
| Lemma I.2: frozen $\asymp k_2^2/(Kn^{3/2})$ or $\|k\cdot\alpha_v\| \ge (1 - k_2^2/n)/((2K)t + 1)$, nothing between | proved; 0 violations on $115200$ pairs |
| Theorem I.3: $D_H(v) \ll\sqrt{t\log H/H}$ for non-frozen $v$ | proved modulo the ETK form |
| frozen-orbit relation with offset $c(r)$ | proved (exact algebra) |
| frozen census and its stability in the mode cutoff | computed |
| Theorem I: $4I/\pi + \Delta(R, H)$, $\Delta = -4R^{-2/3} + \sum_{\rm frozen}(\bar E^{\rm orbit} - \bar E^{\rm unif})$ | derived; non-frozen class proved modulo assembly for $H \ge R^{1/3 + \varepsilon}$; frozen class exact; cutoff remainder computed |
| registered test at $R = 10^5$, $H = 600$ | 3 of 3; model sampling sd $0.0016$ |
| $\Delta$ vanishes only for $H \gg R$ or in the $N$-parametrisation | derived (unfreezing period $2jn/k_2^2 \asymp R$); $N$-case proved (Theorem 1) |
| Hypothesis M for $H \le t$ (roots of $x^2 \equiv -1$ in intervals $n^{1/2 + \varepsilon}$) | derived reduction; open; literature recalled, medium |
| branch assumption for $k_2 \ge 2$ (6 % gap) | computed, unresolved |

**Prior art for the hyperbola hull (added 22:27 UTC from the abstracts).** Alcántara, Blanco, Criado and Santos (arXiv 2501.19193, 2025) prove that the hull of the lattice points above $xy = n$ has between $2n^{1/3} - 2$ and $Cn^{1/3}(\log_2 n + 2)$ vertices, $C = 8.205$, and enumerate the vertices in $O(\log n)$ operations each; Balog and Bárány (arXiv 2602.06897, 2026) prove the order $N^{1/3}\log N$ by a strip argument. Neither gives the constant, a sub-band, an average over the parameter, or a general curve; Corollary 2 above ($c' = 0.692543$ per unit of $\ln(A/z)$, almost every $Y$) is the constant for that order. Li (arXiv 2609.29949, 2026) computes $D(N)$ exactly in $N^{9/28 + o(1)}$ expected time by smoothed Voronoi summation with the edge handled by factoring $N^{9/28}$ integers around $N$; his introduction states the piecewise-linear heuristic for $1/3$ that section 138 of the log makes a theorem.

## 5. What remains for every parameter: the statement (V′)

**Reduction (proved).** Let $\mu(r) = C_v\Omega(K)r^{2/3}$. If $|f_0(r_0) - \mu(r_0)| > 2\varepsilon'R^{2/3}$ for some $r_0 \in [R, 2R]$, Theorem 3 makes $|f_0 - \mu| > \varepsilon'R^{2/3}$ on the whole interval $|r - r_0| \le cR^{-1/3}$, and Chebyshev on a window $[R_1, R_1 + H]$ containing it gives $cR^{-1/3} \le H(\operatorname{Var}f_0 + (\text{mean} - \mu)^2)/(\varepsilon'^2R^{4/3})$. The mean term is $o(R^{4/3})$ by Theorem 1. Hence

> **(V)** $\operatorname{Var}_{r \in [R_1, R_1 + H]}f_0(r) \le \delta(R)\,R/H$ for some $H \to \infty$, $H = o(R^{1/3})$, $\delta(R) \to 0$,

implies $f_0(r) = \mu(r)(1 + o(1))$ for **every** real $r$; likewise (V) for the hyperbola arc (with Theorem 3′) gives $V(Y) = \mu(Y)(1 + o(1))$ for every $Y$, prime or not. The truth (section 75) is $\operatorname{Var} \asymp R^{2/3}$, so (V) asks for a power saving of size $R^{1/3}H$ over the trivial $R^{4/3}$.

**Cluster large sieve (proved; section 86).** Write $f_0 - \text{mean} = \sum_v\sum_{k \ne 0}\hat F_v(k)e(r\xi_{v,k}) + \Delta$ with frequencies $\xi_{v,k} = h_v(k_1 + k_2s_v)$. Cut the frequency line into cells $c$ of length $1/H$ and Taylor-expand within cells: for a smooth window $w$ of length $H$,
$$\operatorname{Var}_w \ll \sum_{m \ge 0}\frac1{m!}\sum_c|A_c^{(m)}|^2, \qquad A_c = \sum_{\xi \in c}\hat F\,e(R\xi).$$
The trivial bound $\sum_c|A_c|^2 \le (T/H)\sum|\hat F|^2 \asymp (T/H)D$ is exactly the (V) threshold, with no logarithm (the Montgomery–Vaughan large sieve loses one logarithm through per-frequency local gaps). So (V) follows from

> **(V′)** $\sum_c|A_c|^2 \le (T/H)^{1 - \delta_0}D$ for some $\delta_0 > 0$, for each fixed $k$.

*Pure-norm cells* ($k_2 = 0$; section 94). With smooth cells the identity is exact and long: $\sum_c|A_c|^2 = \sum_hW(h/L)S(h)$, $S(h) = \sum_{n \sim N}a_n\overline{a_{n + h}}\,e(2k_1R(\sqrt n - \sqrt{n + h}))$, a shifted convolution over the dyadic range $N \sim T^2$ with a smooth phase of derivative $\asymp h$ and curvature $\asymp h/N$, $L = \sqrt N/(k_1H)$, $|a_n| \le$ the number of primitive representations of $n$ (for the hyperbola the band-restricted divisor count). *Lemma A (proved):* splitting $a_n\overline{a_{n + h}}$ into the smooth main term of the binary additive divisor problem and a fluctuation $r_h(n)$, the main-term part is $\ll (hN)^{1/2} + (N/h)^{1/2}$ by the second-derivative test, so its contribution is $\ll L^{3/2}N^{1/2} \ll L^{1 - \delta}N$ for $\delta \le 1/4$ and $L \le N^{1/2}$; in particular (V′) holds for constant weights. *Lemma SC$^{\ast}$ (open):* $\sum_{n \sim N}r_h(n)e(f_h(n))w(n/N) \ll N^{1 - \delta''}$ uniformly in $h \le L$; equivalently $|\sum a_ne(2k_1R\sqrt n + \theta n)|^2 \ll L^{1 - \delta}N$ on average over $|\theta| \le 1/L$, a sum with second derivative $\asymp 1$, self-dual under Voronoi.

*Mixed cells* ($k_2 \ne 0$; section 97). The multiplier of $\bar p'/q$ is the integer $k_2\lfloor G_v\rfloor$, coupled to the direction by a floor. The integer hull of the hyperbola is the Bombieri–Iwaniec dissection at its critical scale (edge directions = Farey fractions approximating $F'$, $F(m) = Y/m$; $\lambda \asymp 1$ the self-consistent scale $F''N^2 \asymp 1$; near-resonant pairs = first-spacing coincidences), but the mechanism does not transfer: their arithmetic multiplier is the dual integer, independent of the arc, and their spacing lemmas bound numbers of coincidences while the saving here must come from the phases $e(R(\xi_v - \xi_w))$. The exact obstruction is $M_R^{\rm hyp}$: the weighted count of near-resonant pairs with $\|2a\sqrt{\sigma_v} - 2b\sqrt{\sigma_w}\| < C/H$ for some $a \le q_v$, $b \le q_w$ ($\sigma$ the slope) is $\ll (T/H)^{1 - \delta}D$. Numerically the mixed bilinear forms show full square-root cancellation while the pure-norm ones carry positive same-$n$ correlations, a constant factor in the truth $\operatorname{Var} \asymp D$ and harmless for (V).

**Conditional Theorem 6.** Under (V′) for every fixed $k$: $f_0(r) = C_v\Omega(K)r^{2/3}(1 + o(1))$ for every real $r$ (disc included), and $V(Y) = c'Y^{1/3}\ln(A/z)(1 + o(1))$ for every $Y$, in particular every prime.

## 6. Numerical evidence (registered tests)

| test | prediction | measured | files |
|---|---|---|---|
| hyperbola, random real $Y$ in $[X, 2X)$, $X = 10^8, 10^9, 10^{10}$: $c'$ estimate from $V/(Y^{1/3}\ln(A/z))$ | approach $0.6925$ from above at rate $\sim Y^{-0.077}\log Y$; per-direction $P^{(s)}$ sum $0.694$, $0.693$ | $0.6967 \pm 0.0007$, $0.6939 \pm 0.0006$, $0.6917 \pm 0.0006$ | [`../gap/h39/`](../gap/h39/) (section 66) |
| rotated ellipse $a = 1$, $b = 0.6$, angle $0.3$; $R = 3000, 6000, 12000$ with $300, 300, 100$ radii; $\Omega = 2\pi(ab)^{1/3} = 5.29944$ | $C_v\Omega = 2.9129$, within $1.5$ % | $2.9091 \pm 0.0030$, $2.9113 \pm 0.0022$, $2.9142 \pm 0.0032$ | [`../gap/h47/`](../gap/h47/) (section 73) |
| disc, $6000$ random real radii at $R = 20000$ | $4I/\pi = 3.45368$ | $3.45383 \pm 0.00093$ | [`../gap/h46/`](../gap/h46/) (section 79) |
| disc, $6000$ integer radii at $R = 20000$ | (not covered by Theorem 1) | $3.43047 \pm 0.00091$: a real deficit, section 93 | [`../gap/h46/`](../gap/h46/), [`../gap/h52/`](../gap/h52/) |
| hyperbola at $Y_0 = 2\cdot10^9$, $\mu = 1682$: $200$ random reals, $200$ primes from $Y_0$, $50$ consecutive integers | prime/real mean ratio $1 \pm 0.01$; primes off $5$ %: $\le 2$ %; integer-block sd $< 1/3$ of real sd | $1685.2$ (sd $22.1$); $1676.7$ (sd $22.0$), ratio $0.9950$; none off $5$ %; $1637.5$ (sd $3.2$), ratio $0.146$ | [`../gap/h60/`](../gap/h60/) (section 92) |
| hyperbola at $Y_0 = 10^8, 10^9$: $300$ primes vs $300$ random reals | equal means | $535.2$ vs $535.4$; $1293.2$ vs $1292.0$; mean $V/\mu = 1.004$, $1.001$ | [`../gap/h59/`](../gap/h59/) (section 90) |
| Theorem 3 steps on real hulls, $R = 300, 3000, 12000$ | depth bound, visibility, gained $\le 2\cdot$new vertices | $0$ violations on $17656$ lost and $18144$ gained edges; depth ratio up to $0.995$ | [`../gap/h51/`](../gap/h51/) (section 80) |

Caveat for the prime samples: $200$ consecutive primes span about $3.4Y^{1/3}$ integers, two to four decorrelation lengths of $V$, so their $0.5$ % offset is block-to-block scatter; a test with independent blocks should spread the primes over the whole window.

## 7. Status table

| statement | label |
|---|---|
| Lemma 0: union-of-arcs reduction, $1 - \lambda/4$, $P_{\rm edge} \le 4/\lambda$ | proved |
| Lemma 0: $P_{\rm edge}$ closed form for $\lambda \ge 8$, tail series to $\lambda^{-8}$; $I = 2.712521697793 \pm 3\cdot10^{-10}$ | proved (convexity lemma, h81); computed by two routes agreeing to $3\cdot10^{-10}$ |
| Lemma 5B (inner end of the hyperbola band, no Weil) | proved, elementary ([h91](../gap/h91/LEMMA5B.md)); the two regimes overlap for every cell |
| Section 4a: Lemmas I.1–I.2, Theorem I.3, Theorem I (integer radii of the disc) | see the table of Section 4a; non-frozen class unconditional for $H \ge R^{1/3+\varepsilon}$, registered 3/3 |
| Lemmas 1, 2, 3, 4, 6 | proved |
| Lemma 5 (Theorem S) | proved with the Weil–Estermann bound as cited input |
| Theorem 1 (average, real dilations, every admissible $K$) | proved modulo routine assembly |
| Corollary 1: $4I/\pi = 3.45368$ equals the published $3.453\ldots$ | computed; the published paper is unread |
| Theorem 2 (almost all real dilations) | proved modulo routine assembly |
| Theorem 3 (Theorem L, disc) | proved (input: lattice remainder $o(r^{2/3})$) |
| Theorem 3′ (hyperbola arc) | proved, elementary |
| Theorem 4 (integer $Y$, hyperbola) | proved modulo routine assembly |
| Theorem 5 (almost all primes) | proved modulo routine assembly; Brun–Titchmarsh and Huxley cited |
| (V) $\Rightarrow$ every $r$; cluster large sieve; Lemma A | proved |
| (V′): Lemma SC$^{\ast}$ and $M_R^{\rm hyp}$ | open |
| Theorem 6 (every $r$, every prime) | conditional on (V′) |
