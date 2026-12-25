# gapH51: the oscillation lemma (L) is a theorem; the pointwise problem reduces to one variance bound (loops 468–472, fork, hand-off)

Setting as in h41/PROOF.md and h49/PROOF.md: $K$ strictly convex, $C^3$, curvature $\kappa \in [\kappa_{\min}, \kappa_{\max}] \subset (0, \infty)$, $0 \in \operatorname{int} K$; $P_r = \operatorname{conv}(rK \cap \mathbb Z^2)$; $f_0(r)$ its number of vertices $=$ number of edges $=$ number of primitive outward edge normals. Below the disc is written out; the general case is identical after replacing $r$ by $r h_K(u)$ and the chord formula by its curvature version (remarks at the end).

## 1. Theorem L (deterministic oscillation; proved)

**Input (HK).** The lattice remainder of $rK$ is $o(r^{2/3})$: $E(\rho) := \#(\rho K \cap \mathbb Z^2) - \rho^2|K| = o(\rho^{2/3})$. For the disc this is van der Corput (1923, exponent $33/50 < 2/3$; Huxley 2003: $131/208$). For general ovals it is known under smoothness assumptions stronger than $C^3$ (Huxley's method; recalled, class not verified here). Nothing else beyond elementary geometry is used.

**Theorem L.** For every $\varepsilon \in (0, 1)$ put $c(\varepsilon) = \varepsilon^4/(12\,(4\pi)^4)$. Then for all $R$ large, all $r \in [R, 2R]$ and all $0 < \Delta \le c(\varepsilon) R^{-1/3}$,
$$|f_0(r + \Delta) - f_0(r)| \le 5\varepsilon R^{2/3}.$$
Hence $\sup_{|r' - r| \le c R^{-1/3}} |f_0(r') - f_0(r)| \le 10\varepsilon R^{2/3}$ for all $r \in [R, 2R]$: this is (L) of h49 with explicit $c(\varepsilon)$.

**Proof.** Write $r' = r + \Delta$, $P = P_r$, $P' = P_{r'}$, $N = (r'K \cap \mathbb Z^2) \setminus rK$ the entering points, $h_P(u) = \max_{x \in P}\langle u, x\rangle$.

*Step 0 (entering points).* $|N| = \pi(r'^2 - r^2) + E(r') - E(r) \le 2\pi r\Delta + \pi\Delta^2 + 2\sup_{\rho \le 3R}|E(\rho)| \le 4\pi c R^{2/3} + o(R^{2/3})$ by (HK).

*Step 1 (gained edges $\le 2|N|$).* Let $u$ be an edge normal of $P'$ but not of $P$, $\ell'$ the supporting line of $P'$ with normal $u$. If $\ell'$ is also the supporting line of $P$ in direction $u$, then $\ell' \cap rK$ had at most one lattice point (else $u$ was an edge of $P$) and $\ell' \cap r'K$ has at least two, so $\ell'$ carries a point of $N$. If $\ell'$ lies beyond the supporting line of $P$, every lattice point on $\ell' \cap r'K$ is in $N$. So every gained edge contains a point of $N$ on the boundary of $P'$, and a boundary lattice point lies on at most two edges. Moreover, a gained edge has a vertex of $P'$ in $N$ as an endpoint: if both endpoints were old, the line would have been a supporting line of $P$ with two lattice points, i.e. an edge of $P$. $\square$

*Step 2 (lost edges are in directions of support increase).* Let $u$ be an edge normal of $P$ with $h_{P'}(u) = h_P(u)$. The supporting line is unchanged and still contains the $\ge 2$ old lattice points, so $u$ is an edge normal of $P'$. Hence a lost edge normal $u$ has $h_{P'}(u) > h_P(u)$, and the maximiser of $\langle u, \cdot\rangle$ over $P'$ is a vertex $z$ of $P'$ with $\langle u, z\rangle > h_P(u)$; $z \in N$ (old points satisfy $\langle u, x\rangle \le h_P(u)$). $\square$

*Step 3 (depth of a supporting line).* For primitive $u$ with $t = |u|$ let $d_u := r - h_P(u)/t$ be the depth of the supporting line of $P$ below the tangent of the circle. Then
$$d_u \le \frac{t^2}{2r} + \frac1t .$$
Indeed the lattice lines with normal $u$ are spaced $1/t$; the chord of the disc at depth $d$ has length $2\sqrt{2rd - d^2} \ge 2t$ as soon as $d \ge d^\ast := t^2/(2r)\,(1 + t^2/(4r^2))$ (for $t \le r$), and a segment of length $\ge 2t$ on a lattice line of primitive direction $u^\perp$ contains at least two lattice points (spacing $t$). The first lattice line at depth $\ge d^\ast$ is at depth $< d^\ast + 1/t$ and contains lattice points of $rK$, so $d_u < d^\ast + 1/t$; for $t \le \sqrt r$ the factor $(1 + t^2/4r^2) \le 1 + 1/(4r)$ is absorbed for large $r$, and for $t > \sqrt r$ the bound is weaker than needed and not used. $\square$

*Step 4 (visibility arc).* Let $z \in N$, $|z| \le r'$, and let $u$ be primitive with $\langle u, z\rangle > h_P(u) = t(r - d_u)$. With $\alpha$ the angle between $u$ and $z$: $t|z|\cos\alpha > t(r - d_u)$, so $1 - \cos\alpha < (\Delta + d_u)/(r + \Delta)$, hence
$$\alpha \le \sqrt{\frac{2(\Delta + d_u)}{r}}\,(1 + 2\alpha^2) .$$
So all lost edge normals $u$ with depth $\le D$ lie, as directions, within the arc of half-width $\alpha(D) = \sqrt{2(\Delta + D)/r}\,(1 + o(1))$ around the direction of some new vertex $z$. $\square$

*Step 5 (primitive vectors in a thin arc).* Two distinct primitive vectors $u, u'$ with $|u|, |u'| \le U$ and angle $< \pi$ satisfy $|u \times u'| \ge 1$, so their angle is $\ge 1/U^2$. Hence an arc of width $2\alpha$ contains at most $2\alpha U^2 + 1$ primitive vectors of length $\le U$. $\square$

*Step 6 (count).* Fix $\eta = \sqrt{\varepsilon/2}$, $M = 4\pi/\varepsilon$, $U_0 = \eta R^{1/3}$, $U = M R^{1/3}$. Split the lost edge normals $u$ of $P$ by $t = |u|$:

- $t < U_0$: at most the number of primitive vectors of length $< U_0$, $\le \pi U_0^2 = (\pi/2)\varepsilon R^{2/3}$.
- $t > U$: every edge with normal $u$ has length $\ge t$, and the perimeter of $P$ is $\le 2\pi r' \le 4\pi R(1 + o(1))$, so there are at most $4\pi R^{2/3}/M = \varepsilon R^{2/3}$ such edges (h41 Lemma 6(d)).
- $U_0 \le t \le U$: by Step 3, $d_u \le (M^2/2 + 1/\eta) R^{-1/3}$ (using $r \ge R$), so by Step 4 each such lost normal lies within $\alpha = \sqrt{2(c + M^2/2 + 1/\eta)}\,R^{-2/3}(1 + o(1))$ of the direction of a new vertex $z \in N$. By Step 5 each $z$ accounts for at most $2\alpha U^2 + 1 \le 2\sqrt{2 + M^2 + 2/\eta}\,M^2 + 1 \le 3(4\pi)^3\varepsilon^{-3}$ of them (for $\varepsilon$ small, $R$ large). Total $\le |N| \cdot 3(4\pi)^3\varepsilon^{-3} \le 12(4\pi)^4 c\,\varepsilon^{-3} R^{2/3} + o(R^{2/3}) = \varepsilon R^{2/3} + o(R^{2/3})$ by the choice of $c$.

Gained edges: $\le 2|N| \le 8\pi c R^{2/3} + o(R^{2/3}) \le \varepsilon R^{2/3}$. Summing, $|f_0(r') - f_0(r)| \le (\pi/2 + 3)\varepsilon R^{2/3} + o(R^{2/3}) \le 5\varepsilon R^{2/3}$. $\blacksquare$

*Checks on real hulls* (`lemma_check.py`, disc, $\Delta = 0.25R^{-1/3}$, 30/30/10 random $r \in [R, 2R]$ at $R = 300, 3000, 12000$): Step 3 holds for every edge (17656 edges; the ratio $d_u/\text{bound}$ reaches $0.995$: the bound is tight); every lost edge normal (17656 lost) has a support increase realised by a new vertex, and its angle to that vertex is within the Step-4 bound (max ratio $0.91$); gained edges $\le 2\cdot$(new vertices) and every gained edge has a new vertex as an endpoint (0 violations in 18144 gained edges).

**General $K$.** Step 0 uses (HK) for $K$. Step 3: the chord of $rK$ at depth $d$ below the tangent at the boundary point with normal $u$ has length $\ge 2\sqrt{2rd/\kappa_{\max}}\,(1 - o(1))$, giving $d_u \le \kappa_{\max}t^2/(2r) + 1/t$. Step 4: for $z \in r'K$ at angle $\alpha$ (of normals) from $u$, $t\,r h_K(u) - \langle u, z\rangle \ge t(r\alpha^2/(2\kappa_{\max}) - C\Delta)$, so $\alpha \le C'\sqrt{(\Delta + d_u)/r}$. Everything else is unchanged; the constants change.

## 2. Consequence: the pointwise theorem reduces to (V)

Let $\mu(r) := C_v\,\Omega(K)\,r^{2/3}$. If $|f_0(r_0) - \mu(r_0)| > 2\varepsilon' R^{2/3}$ for some $r_0 \in [R, 2R]$, then by Theorem L (with $\varepsilon = \varepsilon'/10$) $|f_0(r) - \mu(r)| > \varepsilon' R^{2/3}$ on the whole interval $|r - r_0| \le c R^{-1/3}$ ($\mu$ moves by $o(R^{2/3})$ there). So on any window $[R_1, R_1 + H]$ containing that interval, Chebyshev gives
$$c R^{-1/3} \le \frac{H}{\varepsilon'^2 R^{4/3}}\Bigl(\operatorname{Var}_{[R_1, R_1+H]} f_0 + (\text{mean} - \mu)^2\Bigr).$$
The mean term is $o(R^{4/3})$ by the average theorem (sections 70, 72, 73; $H \to \infty$). Hence:

**(V)** $\;\operatorname{Var}_{r \in [R_1, R_1 + H]} f_0(r) \le \delta(R)\,R/H$ for some $H = H(R) \to \infty$, $H = o(R^{1/3})$, and some $\delta(R) \to 0$,

**implies $f_0(r) = C_v\Omega(K)\,r^{2/3}(1 + o(1))$ for every real $r$.** Nothing else is missing: (L) is now a theorem, and (V) is a single second-moment bound. The true size of the variance is $\asymp R^{2/3}$ (section 75), so (V) asks for $R^{1/3}/H$ of the room $R^{1/3}/H$ available: any power saving $\operatorname{Var} \ll R^{1 - \delta_0}/H$ suffices, far short of the truth.

## 3. What the large sieve gives for (V), and exactly where it loses

With h49 Lemma 1, $f_0(r) - \text{mean} = \sum_v \sum_{k \ne 0} \hat F_v(k)\, e\bigl(r\,h_v(k_1 + k_2 s_v)\bigr) + \Delta(r)$ on the window. The frequencies are $\xi_{v,k} = h_v(k_1 + k_2 s_v)$ (for the disc $h_v = \sqrt n$, $n = |v|^2$). The Montgomery–Vaughan large sieve inequality gives
$$H \operatorname{Var} \le \sum_{\xi} |c_\xi|^2\,(H + 3/\delta_\xi), \qquad c_\xi = \sum_{(v,k):\,\xi_{v,k} = \xi} \hat F_v(k),$$
$\delta_\xi$ the distance from $\xi$ to the nearest other frequency. Two sources of loss, both exactly a logarithm:

- **Disc.** Distinct $\sqrt n, \sqrt{n'}$ with $n, n' \in [T^2, 4T^2]$ differ by $\ge 1/(4T)$, so $\delta_\xi \ge 1/(4T)$ for $k = (\pm1, 0)$, but equal norms give $c_\xi$ a multiplicity $m_n = r_2^\ast(n)$ and $\sum_\xi |c_\xi|^2 \le \sum_n m_n \sum_{|v|^2 = n}|\hat F_v|^2$, with $\sum_{n \le N} r_2^\ast(n)^2 \asymp N\log N$. Result: $\operatorname{Var} \ll D + T^3\log T/H$ against the needed $o(T^3/H)$ ($D = T^2$, $R = T^3$).
- **Generic $K$.** No exact coincidences, but the $D$ values $h_v$ in an interval of length $\asymp T$ have Poisson-like gaps at scale $1/T$ and $\sum_v 1/\delta_v \asymp T^3 \log T$ (the $1/g$ tail of the gap distribution down to the minimal gap $\asymp T^{-3}$). Same result, $\operatorname{Var} \ll D + T^3\log T/H$.

Replacing the large sieve by the pair bound $|\operatorname{Cov}| \le |c_\xi||c_{\xi'}|\min(1, 1/(H|\xi - \xi'|))$ and counting pairs by dyadic gap gives the same $\log(HT)$: each dyadic scale of the gap between $1/H$ and $T$ contributes $D^2/T = T^3$. The log is the scale invariance of the pair count, not an artefact of $\hat F$: the $k$-sums converge ($\sum_k|\hat F(k)|^2 \le 1$). So (V) needs cancellation between the covariances of pairs at different gap scales (the signs of $\hat F_v(k)\overline{\hat F_w(k')}$, which carry the phases $\tau_v, s_v$), i.e. a second-moment statement for the Weyl sums of section 4 with the disc's multiplicity structure or the generic small gaps handled. Section 75's measured variance ($0.34\,C_{\rm var}\Omega r^{2/3}$ for the ellipse, no logarithm) says this cancellation is real. Status of (V): open; distance to the large-sieve bound is exactly one factor $\log R$.

(A fourth-moment route is no better: the exceptional interval has length $cR^{-1/3}$ and Chebyshev with $M_4$ needs $M_4 = o(R^{7/3}/H)$, the same saving $R^{1/3}H$ over the trivial $R^{8/3}$.)

## 4. The single-radius sums and why they are critical

For a fixed $r$, $f_0(r) - \mu(r) = \sum_v (E_v(r) - P^{(s_v)}(\lambda_v)) + \Delta(r)$, and by h49 Lemma 1 the sum is $\sum_v (F_v - \int F_v)(r h_v, s_v r h_v)$. Its Fourier expansion makes the pointwise theorem equivalent to
$$W_k(r) := \sum_{v \text{ primitive},\ |v| \in [T, 2T],\ \text{normal in a sector}} \hat F_v(k)\,e\bigl(r h_v (k_1 + k_2 s_v)\bigr) = o(T^2) \quad\text{for each } k \ne 0,\ \text{uniformly in } r,$$
with the $k$-sum controlled by Fourier decay. Two kinds of sums:

- $k_2 = 0$: $\sum_v e(k_1 r h_v)$. Disc: $\sum e(k_1 r\sqrt n)$ weighted by the number of primitive representations of $n$ in the sector. The phase $\phi(n) = k_1 r\sqrt n$ at $n \asymp T^2 = R^{2/3}$ has $\phi'' = k_1 r/(4n^{3/2}) \asymp k_1/4$: order one. The van der Corput second-derivative test gives no saving; the third-derivative test on a smooth $n$-sum gives $N^{5/6}$, but the arithmetic weight (points on circles in a sector) is not smooth. Under two-dimensional Poisson summation the sum is self-dual: the stationary set is $\{\xi : |\xi|\cos(\text{angle}) \approx k_1 r\}$, a strip of area $\asymp T^2$ at $|\xi| \asymp R$, with $O(1)$ amplitude per dual point, so the B-process returns a sum of the same length. This is the Jarník scale (the phase step between neighbouring $n$ is $\asymp R^{2/3}$, the second difference $\asymp 1$): the sum is not reachable by van der Corput's method, and square-root cancellation for every $r$ is the content of the pointwise theorem.
- $k_2 \ne 0$: $\sum_v e(k_1 r h_v + k_2 r h_v N_v/t^2)$, with $N_v^2 \equiv -1 \pmod{t^2}$: the analytic phase $r h_v$ multiplied by the arithmetic shift. For the disc, $r\sqrt n\,N_v/n$: a Kloosterman-type fraction with a real multiplier at the critical scale. No treatment is known to us; for the $r$-average (sections 72, 77) it was handled by equidistribution of $N_v/t^2$ alone, which does not use $r$.

Numerically (`osc.py`, 2000 and 1000 radii): $|S_1(r)| = |\sum_{|u| \le 3R^{1/3}} e(r|u|)|$ has rms $2.4$ and $2.5$ times $\sqrt{\#u}$ (the dihedral symmetry makes eight directions coherent, $\sqrt 8 = 2.83$) and maximum $7$–$8$ times $\sqrt{\#u}$; the twisted sum $K_1$ has rms $\approx 1.6\sqrt{\#u}$. Both behave like random sums for every sampled $r$; nothing in the data suggests a worst-case $r$, and (L) now shows there cannot be a worst case at the oscillation level.

## 5. Oscillation data (disc, `osc.py`; $r$ uniform in $[R, 2R]$)

See REPORT.md for the table. Mean entering count equals $2\pi r\Delta$ to within $1$ %; on average each entering point becomes a vertex and removes one old vertex (lost/entering $\approx 0.94$–$1.00$, maximum over radii $\le 2.0$), so the shadow of a new vertex holds $O(1)$ edges, as Steps 4–5 predict ($2\alpha U^2 + 1 = O(1)$ at $U \asymp R^{1/3}$). The maximal $|\Delta f_0|/f_0$ at $\Delta = 0.25R^{-1/3}$ falls with $R$.
