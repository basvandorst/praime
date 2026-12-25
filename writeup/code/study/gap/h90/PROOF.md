# The small-$\mu$ facet bound in dimension $d = 4$: compact regime proved with exponent $2 > 8/5$, thin regime open

Fork gapH90, loops 646–650. Extends `../h78/PROOF.md` (the 3-d proof, with the h87 corrections) to the four-dimensional model of `FACETS_ALL_D_25DEC.md`, section 0. Labels: **proved**, **proved with constants to check**, **recalled**, **open**.

## 0. Model and result

$L \subset \mathbb R^3$ is a Haar-random unimodular lattice with successive minima $\ell_1 \le \ell_2 \le \ell_3$ ($1 \le \ell_1\ell_2\ell_3 \le 6/\pi$ by Minkowski's second theorem, $\ell_1 \le 2^{1/6}$); $\tau$, $g$ are uniform on $\mathbb R^3/L$, independent of each other and of $L$; $\varphi \in [0,1)$ uniform. The $j$-th section is the ball $D_j = D(0, \rho_j)$ of volume $\tfrac{4\pi}{3}(2(j+\varphi))^{3/2}\mu$, i.e.
$$\rho_j^2 = 2(j + \varphi)\,\mu', \qquad \mu' := \mu^{2/3},$$
and coset $j$ is $\tau + jg + L$. $J$ is the first $j$ with $D_j \cap (\tau + jg + L) \neq \emptyset$; **facet** iff $D_J$ holds four affinely independent points of coset $J$. With $\tau' := \tau + Jg$ (uniform, independent of $g$ for each fixed $J$):
$$E_J = \{D_J \cap (\tau' + L)\ \text{holds 4 affinely independent points}\} \cap \bigcap_{m=1}^{J}\{(\tau' + L) \cap D(g_m, \rho_{J-m}) = \emptyset\}, \tag{0.1}$$
$g_m$ any representative of $mg$ mod $L$, and $P^{(4)}_{\rm facet}(\mu) = \sum_J \Pr(E_J)$. The constant $J_4 = \int_0^\infty \mu^{-13/5}P^{(4)}(\mu)\,d\mu$ converges at $0$ iff $P^{(4)} = O(\mu^a)$ with $a > 8/5$.

**Theorem (compact regime; proved with constants to check).** For every fixed $\rho_c \ge \rho_4 := (9\sqrt3/48)^{1/3} = 0.6874$ there are constants $C(\rho_c)$, $\mu_0(\rho_c) > 0$ with
$$\Pr\Bigl(\bigcup_{J:\ \rho_J \le \rho_c} E_J\Bigr) \le C(\rho_c)\,\mu^2 \qquad (0 < \mu \le \mu_0(\rho_c)).$$
Since $2 > 8/5$, the compact part of $J_4$'s head converges. The exponent is $2$ because three independent confinements of the glue, each of relative measure $\asymp 1/J \asymp \mu^{2/3}$, are needed before the sweep contradictions apply: $J^{-3} \asymp \mu^2$.

**What does not carry over (open).** The thin regime $\rho_J > \rho_c$. In $d = 3$ it was handled by the two-line structure (Section 3 of h78). In $d = 4$ the analogous structure is a stack of parallel planes (Section 4 below), and on each plane the problem is the 3-d facet problem itself; the measure accounting has not been written. A bound $\Pr(\text{facet},\ \rho_J > \rho_c) \le C\mu^a$ with $a > 8/5$ for one fixed $\rho_c$ would complete $J_4 < \infty$. The cheap route (Haar tail of the covering radius, Section 4.1) fails by a wide margin.

## 1. Deterministic geometry (proved)

**Lemma 1 (volume).** On $E_J$: $\rho_J \ge \rho_4 = 0.6874$, hence $J \ge J_{\min} := \rho_4^2/(2\mu') - 1 \ge 0.236\,\mu^{-2/3} - 1$; moreover $\ell_3 < 2\rho_J$ and $\ell_1 > 1/(4\rho_J^2)$.

*Proof.* Four affinely independent lattice-coset points span a simplex of volume $\ge 1/6$ (one sixth of a nonzero integer determinant). A simplex in a ball of radius $\rho$ has volume $\le \tfrac{8}{9\sqrt3}\rho^3 = 0.5132\rho^3$ (the inscribed regular simplex, edge $\rho\sqrt{8/3}$), so $\rho_J^3 \ge 9\sqrt3/48$. The three edge vectors from one vertex are independent lattice vectors of length $< 2\rho_J$, so $\ell_3 < 2\rho_J$; then $\ell_1 \ge 1/(\ell_2\ell_3) > 1/(4\rho_J^2)$. $\square$

**Lemma 2 (slab bound for a tetrahedron).** If four points lie in a slab $\{|z| \le t/2\}$ and their orthogonal projections to the plane $z = 0$ lie in a convex set of area $A$, the tetrahedron they span has volume $\le tA/3$.

*Proof.* With $P_i = (\bar p_i, z_i)$, $6V = |\det(P_2 - P_1, P_3 - P_1, P_4 - P_1)| = |\sum_i z_i a_i|$ where $a_i = \pm 2\,{\rm area}(T_i)$, $T_i$ the triangle of the other three projections, and $\sum_i a_i = 0$ (translation invariance in $z$). The expression is linear in $(z_i)$, so its maximum over the box $|z_i| \le t/2$ is attained at a vertex, i.e. $6V \le t\,\max_S|\sum_{i \in S}a_i|$ over subsets $S$. For $|S| = 1$: $t|a_k| = 2t\,{\rm area}(T_k) \le 2tA$. For $|S| = 2$, with the four projections in convex position (quadrilateral $1234$): $T_1 + T_3 = T_2 + T_4 = A$ and the signs are $a_1, a_3 > 0 > a_2, a_4$, so $|a_1 + a_3| = 2A$, $|a_1 + a_2| = 2|T_1 - T_2| \le 2A$; if one projection lies inside the triangle of the others, $T_4 = T_1 + T_2 + T_3 = A$ and again every $|\sum_S a_i| \le 2A$. Hence $6V \le 2tA$. $\square$

**Lemma 3 (the $m \le J/2$ balls).** For $0 \le m \le J/2$: $\rho_{J-m}^2 \ge \rho_J^2/2$, and $\rho_J - \rho_{J-m} \le 1.42\,m\mu'/\rho_J$; for $m \le \theta J$: $\rho_{J-m}^2 \ge (1 - \theta)\rho_J^2$. (As in 3-d, from $J\mu' \le \rho_J^2/2$.) $\square$

## 2. Compact regime $\rho_J \le \rho_c$: three confinements and three sweeps

Throughout $\rho_J \le \rho_c$, so by Lemma 1: $\ell_1 > 1/(4\rho_c^2)$, $\ell_3 < 2\rho_c$, and by transference $\ell_1(L^{\ast}) \ge 1/\ell_3 > 1/(2\rho_c)$. $M := \lfloor J/2\rfloor$, $r_0 := \rho_4/\sqrt2 = 0.486 \le \rho_{J-M}$.

**Lemma 4 (Fourier confinement to a plane family; proved).** Fix a radial $C^\infty$ bump $\phi \ge 0$ on $\mathbb R^3$, supported in the unit ball, $\phi = 1$ on the half ball, $|\hat\phi(w)| \le C_5(1 + |w|)^{-5}$. Let $P_1 \in \tau' + L$, $r_1 := \min(0.4,\ \ell_1/2.1)$, $f(x) := \phi(|x - P_1|/r_1)$. Then $f$ lives on $\mathbb R^3/L$ (disjoint translates), is supported in $W := (\tau' + L) + D(0, r_0)$, $c_f := \hat f(0) \ge \tfrac{4\pi}{3}(r_1/2)^3$, and $S := \sum_{\xi \in L^{\ast}\setminus 0}|\hat f(\xi)| \le r_1^3C_5\sum_{\xi \ne 0}(1 + r_1|\xi|)^{-5}$ is bounded by a constant $S(\rho_c)$ (the number of points of $L^{\ast}$ in a ball of radius $X$ is $\le (2X/\ell_1(L^{\ast}) + 1)^3 \le (4\rho_cX + 1)^3$). Choose $\Xi(\rho_c)$ with $\sum_{|\xi| > \Xi}|\hat f(\xi)| \le c_f/2$. If $g_m \notin W$ for $1 \le m \le M$, there is $\xi \in L^{\ast}$, $0 < |\xi| \le \Xi$, with
$$\|\langle\xi, g\rangle\| \le \beta_J := \frac{S}{c_f M}. \tag{2.1}$$
*Proof.* Verbatim from 3-d: $0 = \sum_{m \le M}f(mg) = Mc_f + \sum_{\xi \ne 0}\hat f(\xi)\sum_{m \le M}e(m\langle\xi, g\rangle)$ and the Dirichlet-kernel bound; $c_f < 2S$ because $f(P_1) = 1 \le c_f + S$ and $c_f \le \tfrac{4\pi}{3}r_1^3 \le 0.27$. On $E_J$ the hypothesis holds by (0.1) with $\rho_{J-m} \ge r_0$. $\square$

*Reduction.* $\xi = n_1\xi_0$, $\xi_0 \in L^{\ast}$ primitive, $n_1 \le |\xi|/\ell_1(L^{\ast}) \le 2\rho_c\Xi$. The plane family $F_1 := \{x : \langle\xi_0, x\rangle \in \mathbb Z\} \supset L$ has spacing $h := 1/|\xi_0|$; $\Lambda_2 := L \cap \xi_0^\perp$ has rank 2 and covolume $|\xi_0|$ (covolume of $L$ $=$ covolume of $\Lambda_2$ times $h$); pick $v \in L$ with $\langle\xi_0, v\rangle = 1$. Every $x \in \mathbb R^3$ is $x = \sigma(x)v + y(x)$ with $\sigma(x) = \langle\xi_0, x\rangle$ and $y(x) \in \xi_0^\perp$; since $L = \mathbb Zv \oplus \Lambda_2$, this identifies $\mathbb R^3/L$ with $(\mathbb R/\mathbb Z) \times (\xi_0^\perp/\Lambda_2)$ by a linear map, so for uniform $g$ the coordinates $\sigma_g$ and $y_g$ are independent and uniform.

**Lemma 5 (confinement step 2, within the plane family; proved).** Let $\theta_0 \in (0, 10^{-3}]$, $M' := \lfloor\theta_0J\rfloor$, and $\eta := 4.2\,\theta_0S/(c_f\,\ell_1(L^{\ast})) \le 8.4\rho_c\theta_0S/c_f$; assume $\theta_0$ so small that $\eta|\xi_0| < 1/(2n_1)$. Write $\langle\xi, g\rangle = p + \beta'$, $p \in \mathbb Z$, $|\beta'| \le \beta_J$, $n' := n_1/\gcd(n_1, p)$, $p' := pn'/n_1$. For $m \le M'$ the point $mg$ is within $\eta$ of the family $\{\langle\xi_0, x\rangle \in \tfrac{1}{n_1}\mathbb Z\}$, and for $m = jn'$ the nearest plane is $\langle\xi_0, x\rangle = jp'$, a plane of $F_1$. The foot $q_j$ of $jn'g$ on that plane satisfies $q_j - jp'v = j\alpha$ exactly, where
$$\alpha := (n'g - p'v) - \frac{n'\beta'}{n_1}\,\frac{\xi_0}{|\xi_0|^2} \in \xi_0^\perp$$
and, for fixed $L$ and $\sigma_g$, $\alpha \bmod \Lambda_2$ is uniform on the 2-torus $T_\xi := \xi_0^\perp/\Lambda_2$ (it is $n'y_g$ minus a constant, and multiplication by the integer $n'$ preserves the uniform measure).

Now the two-dimensional Fourier confinement: let $N := \lfloor M'/n'\rfloor$ and $\delta_1 := \delta_1(\rho_c) \le \ell_1/3$. Either the points $j\alpha$ ($1 \le j \le N$) are $\delta_1$-dense in $T_\xi$, or there is $\zeta \in \Lambda_2^{\ast}$, $0 < |\zeta| \le \Xi_2(\rho_c)$, with
$$\|\langle\zeta, \alpha\rangle\| \le \beta_2 := \frac{S_2}{c_2N}, \qquad c_2 \ge \frac{\pi(\delta_1/2)^2}{|\xi_0|}, \tag{2.2}$$
by the same Dirichlet-kernel argument with a bump of radius $\delta_1$ at the missed point ($\Lambda_2$ has $\ell_1(\Lambda_2) \ge \ell_1(L) > 1/(4\rho_c^2)$ and $\ell_2(\Lambda_2) \le (2/\sqrt3)|\xi_0|/\ell_1(\Lambda_2) \le C(\rho_c)$, so $S_2$, $\Xi_2$ are constants depending on $\rho_c$). $\square$

**Lemma 6 (confinement step 3, along a line family; proved).** Given $\zeta = n_2\zeta_0$ ($\zeta_0 \in \Lambda_2^{\ast}$ primitive), the lines $\{y \in \xi_0^\perp : \langle\zeta_0, y\rangle \in \mathbb Z\}$ are $1/|\zeta_0|$ apart and reduce mod $\Lambda_2$ to one closed geodesic of length $|u_0|$, where $u_0 \in \Lambda_2$ is the primitive vector along them and $|u_0| = |\xi_0||\zeta_0|$. With $\theta_2$, $M'' := \lfloor\theta_2N\rfloor$, $\eta_2 := C\theta_2S_2/c_2$ and the subsequence $j = in_2'$ exactly as in Lemma 5, the feet of the points $j\alpha$ on the line family sit at $i\alpha'''$ on the geodesic, $\alpha''' \in \mathbb R/|u_0|\mathbb Z$ uniform given everything else. The one-dimensional dichotomy (h78, Lemma 5: Dirichlet plus progression) with $N'' := \lfloor M''/n_2'\rfloor$ and $\delta_2$: either the points $i\alpha'''$ ($i \le N''$) are $\delta_2$-dense on the geodesic, or $\|k\alpha'''\| < 2K|u_0|/N''$ for some $k \le K := \lceil|u_0|/\delta_2\rceil$, a set of relative measure $\le 4K^2/N''$. $\square$

**Lemma 7 (three sweeps; proved with constants to check).** Put $\kappa := 1 - \theta_0 - (\eta + \eta_2 + \delta_1 + \delta_2)/\rho_4$ and $\kappa' := \sqrt{1 - \kappa^2}$, and choose $\theta_0, \theta_2, \delta_1, \delta_2$ (hence $\eta, \eta_2$) so small that
$$\kappa' < \frac{1}{8\rho_c^3}. \tag{2.3}$$
Then on $E_J \cap \{\rho_J \le \rho_c\}$ none of the three dense alternatives can occur.

*Proof.* In each dense case the emptiness (0.1), the $\eta$-closeness of the orbit to the family and $L$-periodicity give, exactly as in 3-d (Lemma 6 of h78), that a ball of radius $r' \ge \kappa\rho_J$ around **every** point of the family is free of coset points.

(i) *Dense in $\mathbb R^3/L$* (the first alternative of Lemma 4 failing is what Lemma 4 excludes; if the orbit $mg$, $m \le M$, were $r_0$-dense the coset would have to be empty, contradicting $E_J$). This case is void.

(ii) *Dense in the plane family $F_1$.* Every point of $F_1$ has an empty ball of radius $r' \ge \kappa\rho_J$ around it. (a) The coset is non-empty and every point of $\mathbb R^3$ is within $h/2$ of $F_1$, so $h/2 \ge r'$. (b) The coset planes $\{\langle\xi_0, x\rangle \equiv \langle\xi_0, \tau'\rangle\}$ are $h$ apart; those meeting $D_J$ have signed distance $d$ from $\xi_0^\perp$ with $\kappa\rho_J \le |d| < \rho_J$; two on one side would be $\le (1 - \kappa)\rho_J < 2\kappa\rho_J \le h$ apart, so at most one per side, at most two in all, and if two then $h \le d_1 + d_2 < 2\rho_J$, i.e. $|\xi_0| > 1/(2\rho_J)$. (c) Four affinely independent coset points on at most two parallel planes. Each plane meets $D_J$ in a disc of radius $\le \rho_J\kappa'$. Split $3 + 1$: three non-collinear points of a translate of $\Lambda_2$ (covolume $|\xi_0| > 1/(2\rho_J)$) in a disc of radius $\rho_J\kappa'$ span area $\ge |\xi_0|/2 > 1/(4\rho_J)$ and $\le \tfrac{3\sqrt3}{4}\rho_J^2\kappa'^2$: contradiction when $3\sqrt3\,\rho_J^3\kappa'^2 < 1$. Split $2 + 2$: the tetrahedron has two opposite edges $e_1, e_2$ in the two planes, $|e_i| \le 2\rho_J\kappa'$, planes $< 2\rho_J$ apart, volume $\le \tfrac16|e_1||e_2|\cdot 2\rho_J \le \tfrac43\rho_J^3\kappa'^2 < \tfrac16$ when $8\rho_J^3\kappa'^2 < 1$. Both hold under (2.3).

(iii) *Dense along the line family.* Here the orbit is within $\eta + \eta_2$ of the lines $F_2 := L + \mathbb Ru_0$, and density along the geodesic gives an empty ball of radius $r'' \ge \kappa\rho_J$ around every point of $F_2$. Project along $u_0$: $\pi : \mathbb R^3 \to u_0^\perp$, $\bar L := \pi(L)$ a 2-d lattice of covolume $1/|u_0|$ with $\bar 0 \in \bar L$. Emptiness of the tubes says $\operatorname{dist}(\pi(\tau'), \bar L) \ge r''$. For a coset point $P_i \in D_J$: $|\pi(P_i)| \ge \operatorname{dist}(\pi(P_i), \bar L) \ge \kappa\rho_J$ and $|P_i| < \rho_J$, so its $u_0$-coordinate satisfies $|z_i| \le \rho_J\kappa'$. Thus the four points lie in a slab of thickness $t = 2\rho_J\kappa'$ and project into the disc of radius $\rho_J$, where four points span a convex polygon of area $\le 2\rho_J^2$ (the inscribed square). Lemma 2: volume $\le \tfrac13\cdot 2\rho_J\kappa'\cdot 2\rho_J^2 = \tfrac43\kappa'\rho_J^3 < \tfrac16$ by (2.3). Contradiction. $\square$

*Constants for $\rho_c = 1$.* (2.3) needs $\kappa' < 1/8$, i.e. $1 - \kappa < 1/128$: $\theta_0 = 1/512$ and $\eta + \eta_2 + \delta_1 + \delta_2 \le \rho_4/256$ suffice; $\theta_0$ must also satisfy the smallness in Lemma 5 ($\eta|\xi_0| < 1/(2n_1)$) and $\theta_2$ the analogous one in Lemma 6; all are fixed numbers once $\rho_c$ is fixed, because $S, c_f, \Xi, S_2, c_2, \Xi_2$ are bounded in terms of $\rho_c$ alone. For general $\rho_c$ the constants degrade polynomially: $c_f \gtrsim \rho_c^{-6}$, $\Xi \lesssim \rho_c^{2}$, $\#\{\xi : |\xi| \le \Xi\} \lesssim \rho_c^{9}$, and $\kappa'$ must be $< 1/(8\rho_c^3)$.

**Proposition A (compact regime; proved with constants to check).** For every $L$ (with $\rho_J \le \rho_c$ forcing $\ell_1 > 1/(4\rho_c^2)$), $\tau'$ and $\varphi$:
$$\Pr_g\Bigl(\bigcup_{J:\ \rho_J \le \rho_c}E_J\Bigr) \le \underbrace{\#\{\xi\}\cdot 2\beta_{J_{\min}}}_{\text{step 1}}\cdot\underbrace{\#\{\zeta\}\cdot 2\beta_2(J_{\min})}_{\text{step 2}}\cdot\underbrace{\frac{4K^2}{N''(J_{\min})}}_{\text{step 3}} \le \frac{C(\rho_c)}{J_{\min}^3} \le C'(\rho_c)\,\mu^2 .$$
*Proof.* On $E_J$ with $\rho_J \le \rho_c$, Lemma 7 excludes every dense alternative, so all three confinements hold: (2.1) is a condition on $\sigma_g$ alone (measure $2\beta_J$ per $\xi$); given $\sigma_g$ and $\xi$, (2.2) is a condition on $\alpha$, uniform on $T_\xi$, of measure $\le 2\beta_2$ per $\zeta$ (in the coordinates $(\langle\zeta_0, y\rangle \bmod 1,\ \text{position along } u_0 \bmod |u_0|)$ on $T_\xi$, which are independent uniforms, it concerns the first coordinate); given those, the third is a condition on the second coordinate of measure $\le 4K^2/N''$. The number of candidate $\xi$ is $\le C(\Xi, \rho_c)$ and of $\zeta$ $\le C(\Xi_2, \rho_c)$. All three tolerances decrease in $J$ ($\beta_J \propto 1/M$, $\beta_2 \propto 1/N$, $4K^2/N''$), so the union over $J \ge J_{\min}$ is contained in the condition at $J_{\min}$, and $J_{\min} \ge 0.236\mu^{-2/3} - 1$ gives $J_{\min}^{-3} \le C\mu^2$ for $\mu \le \mu_0(\rho_c)$ (which must also make $M', M'', N''$ large enough for the lemmas: an absolute requirement once $\rho_c$ is fixed). Integrate over $(L, \tau', \varphi)$. $\square$

## 3. Where the 3-d argument changes (summary)

1. The scale: $\rho_j^2 = 2(j + \varphi)\mu^{2/3}$, so $J \asymp \mu^{-2/3}$ and each confinement costs $\mu^{2/3}$, not $\mu$. Three confinements are needed (torus, plane family, line family) against two in 3-d; the exponent is again $2$.
2. Volume replaces area: $\rho_4 = 0.6874$ from the regular simplex, and the sweep contradictions use the slab bound (Lemma 2, new) in the line case and the two-plane splits $3 + 1$ / $2 + 2$ in the plane case. The decisive inequality is $\kappa' < 1/(8\rho_c^3)$, which fixes how small the tolerances must be.
3. The dense-in-the-torus case is void (as in 3-d), the dense-in-the-plane case is the analogue of 3-d's (a)–(c), the dense-along-a-line case is new.
4. Nothing uses the Haar measure in Section 2; it is a statement for every lattice with $\ell_1 > 1/(4\rho_c^2)$.

## 4. The thin regime $\rho_J > \rho_c$ (open)

**4.1 The cheap route fails.** On $E_J$ with $\rho_J > \rho_c$ the ball $D(g_1, \rho_{J-1})$, of radius $> \rho_c - \mu'/\rho_c$, misses the coset, so the covering radius satisfies $R_{\rm cov}(L) \ge \rho_c - \mu'$. For a unimodular lattice in $\mathbb R^3$, $R_{\rm cov} \le \tfrac{\sqrt3}{2}\ell_3$ (the minima vectors form a basis in dimension $3$), so $\ell_3 \ge 2R_{\rm cov}/\sqrt3$ and the sublattice $\Lambda$ spanned by the two shortest vectors has covolume $\le \ell_1\ell_2 \le (6/\pi)/\ell_3 \le 1.65/R_{\rm cov}$; its orthogonal dual vector has length ${\rm covol}(\Lambda)$, so $\ell_1(L^{\ast}) \le 1.65/R_{\rm cov}$ and (Siegel, recalled, high: $\Pr(\ell_1 \le t) \sim \tfrac{4\pi}{3}t^3/(2\zeta(3))$ for small $t$, for $L$ and for $L^{\ast}$)
$$\Pr(\text{facet},\ \rho_J > R) \le \Pr(R_{\rm cov}(L) \ge R - \mu') \ll R^{-3}.$$
Combining with Proposition A for $\rho_c = R$ gives $P^{(4)} \le C(R)\mu^2 + CR^{-3}$. With $C(R) \le CR^{p}$ the optimum $R = \mu^{-2/(p+3)}$ gives the exponent $6/(p+3)$, which exceeds $8/5$ only for $p < 3/4$; the constants of Section 2 degrade at least like $R^{18}$ ($c_f^{-3}$ alone). So the Haar tail of the covering radius cannot close the thin regime.

**4.2 The structure to use (not done).** For $\rho_J > \rho_c \ge 2$: $R_{\rm cov} > 2 - \mu'$, $\ell_3 > 2.3$, $\ell_1\ell_2 < 0.83$, so the coset $\tau' + L$ is a stack of parallel planes (translates of ${\rm span}\,\Lambda$) spaced $s := 1/{\rm covol}(\Lambda) > 1.2$ apart, each carrying a 2-d coset of $\Lambda$. The analogue of h78's two-line structure: the first non-empty ball $D_J$ meets at most $2\rho_J/s + 1$ planes; the empty balls pin the plane pattern (perpendicular glue and translation, two factors $\asymp\mu'$ each as in h78 Steps 1–2); four affinely independent points need either two planes with a non-collinear triple on one of them (then the triple sits in the first non-empty disc of a shifted 2-d problem: the **3-d facet problem on that plane**, whose small-parameter bound is h78's $C\mu_{\rm plane}^2$ with $\mu_{\rm plane}$ the plane's own section parameter) or $\ge 3$ planes meeting $D_J$ in a thin annular configuration. Writing this out with the union over $J$ (which costs one power of $\mu'$ as in 3-d) is the remaining work; the expected outcome by the 3-d analogy is exponent $\ge 2$ in the thin regime as well, but it is **not proved**.

**4.3 What would suffice.** Any bound $\Pr(\text{facet},\ \rho_J > \rho_c) \le C\mu^{a}$ with $a > 8/5$ for a single fixed $\rho_c$, together with Proposition A for that $\rho_c$, gives $P^{(4)}(\mu) \le C\mu^{\min(2, a)}$ and hence $J_4 < \infty$.

## 5. Numerics: the small-$\nu$ exponent in the finite-$r$ model (registered)

Files `perdir.py`, `pd40.json`, `pd60.json`, `pd90.json`, logs. The empirical model is the exact per-direction facet indicator of the 4-ball (h71 criterion) at $r = 40, 60, 90$, binned by $\nu = r^{3/2}|v|^{-5/2}$ ($= \mu$ of this note) in log-bins of ratio $10^{1/6}$ on $[0.02, 0.29]$, facet fraction weighted by the hyperoctahedral multiplicity. `PREDICTION.txt` (sha `92d349d2…`, 18:30:09 UTC, before the run): the pooled log-log slope between the bins centred near $0.036$ and $0.11$ exceeds $8/5$.

**Result (registered clause: pass).** Pooled over $r = 40, 60, 90$ (facet counts in units of multiplicity; one direction class is at most 384):

| $\nu$ bin centre | 0.0242 | 0.0356 | 0.0522 | 0.0766 | 0.1125 | 0.1651 | 0.2423 |
|---|---|---|---|---|---|---|---|
| directions (weighted) | $8.2\cdot10^7$ | $4.4\cdot10^7$ | $2.4\cdot10^7$ | $1.3\cdot10^7$ | $7.0\cdot10^6$ | $3.8\cdot10^6$ | $2.0\cdot10^6$ |
| facets (weighted) | 1152 | 4992 | 12672 | 29952 | 51264 | 77952 | 119424 |
| $P^{(4)}(\nu)$ | $1.4\cdot10^{-5}$ | $1.13\cdot10^{-4}$ | $5.30\cdot10^{-4}$ | $2.32\cdot10^{-3}$ | $7.33\cdot10^{-3}$ | $2.06\cdot10^{-2}$ | $5.83\cdot10^{-2}$ |

Pooled slope between the bins at $0.036$ and $0.11$: **$3.62 > 8/5$** (pass). Local pooled slopes from small to large $\nu$: $5.4, 4.0, 3.9, 3.0, 2.7, 2.7$: the law steepens toward small $\nu$ (the two smallest bins hold only $3$ and $13$ facet classes, so the $5.4$ has a relative error of order $60$ %). Per radius the slope $0.036 \to 0.11$ is $2.69$ ($r = 40$, one facet class in the small bin), undefined ($r = 60$, zero facets there) and $3.50$ ($r = 90$). Caveat: at fixed $\nu$ the facet fraction grows with $r$ in the smallest bins ($1.6\cdot10^{-4}$ at $r = 90$ against $0$–$0.9\cdot10^{-4}$ at $r = 40, 60$ in the $0.036$ bin), so the finite-$r$ model has not converged there; the registered clause is about the pooled slope only. The secondary expectation (slope near $5$ or above) is met only in the smallest, noisiest bin. Label: computed.

## 6. Status table

| statement | label |
|---|---|
| Lemma 1 (volume, $\rho_4 = 0.6874$, minima) | proved |
| Lemma 2 (slab bound $V \le tA/3$) | proved |
| Lemma 3 (ball radii) | proved |
| Lemma 4 (Fourier confinement in $\mathbb R^3/L$) | proved |
| Lemma 5 (foot positions $j\alpha$ exact; 2-d confinement) | proved |
| Lemma 6 (line family; 1-d dichotomy) | proved |
| Lemma 7 (three sweeps; (2.3)) | proved with constants to check |
| Proposition A: $\Pr(\text{facet}, \rho_J \le \rho_c) \le C(\rho_c)\mu^2$ | proved with constants to check |
| thin regime $\rho_J > \rho_c$ | open (Section 4; Haar-tail route fails, plane-stack route sketched) |
| $J_4 < \infty$ | open: needs the thin regime with $a > 8/5$ |
| small-$\nu$ exponent in the finite-$r$ model $> 8/5$ | computed, registered, pass ($3.62$) |


The per-direction data files pd40/60/90.json (17 MB) are not in the repo; they can be regenerated with perdir.py (about 10 minutes) and sit in the scratch folder gapH90 of 25 Dec 2026.
