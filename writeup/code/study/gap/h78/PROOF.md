# A rigorous small-$\mu$ bound for the 3-d facet probability: $P_{\rm facet}(\mu) \le C\mu^2$

Fork gapH78, loops 595–599. Setting as in GAP_25DEC.md section 106 and FACET_THEOREMS_3D_25DEC.md.

## 0. Setting and result

$L \subset \mathbb R^2$ is a Haar-random unimodular lattice with successive minima $\ell_1 \le \ell_2$ ($\ell_1\ell_2 \le 2/\sqrt3$, $\ell_1\ell_2 \ge 1$, $\ell_1 \le 1.075$) and shortest vector $u$; $\tau$ (translation) and $g$ (glue) are uniform on $\mathbb R^2/L$ and independent of each other and of $L$; $\varphi \in [0,1)$ is uniform. Disc $D_j = D(0, \rho_j)$ with $\pi\rho_j^2 = 2\pi(j + \varphi)\mu$, i.e. $\rho_j^2 = 2(j+\varphi)\mu$; coset $j$ is $\tau + jg + L$. $J$ is the first $j$ with $D_j \cap (\tau + jg + L) \ne \emptyset$; facet iff $D_J$ holds three non-collinear points of coset $J$. Write $\tau' := \tau + Jg$ (for each fixed $J$ and $g$ the map $\tau \mapsto \tau'$ preserves the uniform measure, so $\tau'$ is uniform and independent of $g$). Then

$$E_J = \{D_J \cap (\tau' + L) \text{ holds 3 non-collinear points}\} \cap \bigcap_{m=1}^{J}\{(\tau' - mg + L) \cap D_{J-m} = \emptyset\},$$

and $P_{\rm facet} = \sum_J \Pr(E_J)$ (disjoint events). Equivalent form of the emptiness condition, used throughout:

$$(\tau' + L) \cap D(g_m, \rho_{J-m}) = \emptyset \quad (1 \le m \le J), \qquad g_m := \text{any representative of } mg \bmod L. \tag{0.1}$$

**Theorem.** There are absolute, effectively computable constants $C$ and $\mu_0 > 0$ such that $P_{\rm facet}(\mu) \le C\mu^2$ for $0 < \mu \le \mu_0$. In particular $\mu^{-5/2}P_{\rm facet}(\mu) \le C\mu^{-1/2}$ is integrable at $0$, so $J = \int_0^\infty \mu^{-5/2}P_{\rm facet}\,d\mu < \infty$ (the only unproved input to the convergence of $J$ in the 3-d manuscript was this exponent: $a = 2 > 3/2$).

Labels: Lemmas 1–7 and the Theorem are **proved**; the constants are tracked but not optimised. The exponent $2$ is below the measured $4$ (section 106: $P \approx 16\mu^4$); the gap is the shape-and-translation measure (Lemma D of the brief, not needed for the theorem; its exponent is measured in section 8).

## 1. Deterministic geometry

**Lemma 1 (area; proved).** On $E_J$: $\rho_J \ge \rho_* := (2/(3\sqrt3))^{1/2} = 0.6204$, hence $J \ge J_{\min} := \rho_*^2/(2\mu) - 1 \ge 0.19/\mu$; moreover $\ell_2 < 2\rho_J$ and $\ell_1 > 1/(2\rho_J)$.

*Proof.* Three non-collinear lattice-coset points span a triangle of area $\ge 1/2$ (half a nonzero integer determinant), and a triangle inside a disc of radius $\rho$ has area $\le (3\sqrt3/4)\rho^2$ (maximised by the inscribed equilateral triangle), so $\rho_J^2 \ge 2/(3\sqrt3)$. The two difference vectors of the triangle are independent lattice vectors of length $< 2\rho_J$, so $\ell_2 < 2\rho_J$. The three points lie on at least two of the parallel lattice lines in the direction of $u$ (points on one such line are collinear); two distinct such lines meeting the open disc are less than $2\rho_J$ apart, and consecutive lines are $s := 1/\ell_1$ apart (covolume 1), so $s < 2\rho_J$. $\square$

**Lemma 2 (lines and chords; proved).** Let a line meet $D(0,\rho)$ at depth $d \in (0, \rho]$ (distance $\rho - d$ from the centre); its open chord has length $c(d,\rho) = 2\sqrt{2\rho d - d^2}$. If the coset points on the line are spaced $\lambda$ apart, the open chord contains at least one of them whenever $c > \lambda$, and contains two of them iff $c > \lambda$ and the point phase (position mod $\lambda$, measured from the foot of the centre) lies within $(c - \lambda)/2$ of $\lambda/2$. *Proof.* An open interval of length $> \lambda$ contains a point of every $\lambda$-periodic set; two points $\psi, \psi + \lambda$ lie in $(-c/2, c/2)$ iff $\psi \in (-c/2, c/2 - \lambda)$, an interval of length $c - \lambda$ centred at $-\lambda/2 \equiv \lambda/2$. $\square$

**Lemma 3 (the $m \le J/2$ discs; proved).** For $0 \le m \le J/2$: $\rho_{J-m}^2 = \rho_J^2 - 2m\mu \ge \rho_J^2/2$ (because $J\mu \le \rho_J^2/2$), and $\rho_J - \rho_{J-m} = 2m\mu/(\rho_J + \rho_{J-m}) \in [m\mu/\rho_J,\ 1.42\,m\mu/\rho_J]$. $\square$

We split according to $\rho_J \le 1$ (Section 2, "compact regime": by Lemma 1, $\ell_1 > 1/2$ and $\ell_2 < 2$) and $\rho_J > 1$ (Section 3, "thin regime").

## 2. Compact regime $\rho_J \le 1$: Fourier confinement and a sweep

Throughout this section $\mu \le 10^{-3}$, $M := \lfloor J/2\rfloor$, and $r_0 := \rho_*/\sqrt2 = 0.4387 \le \rho_{J-M}$ (Lemma 3).

**Lemma 4 (Fourier confinement; proved).** Let $L$ have $\ell_1 \ge 1/2$ and let $P_1 \in \tau' + L$. Fix once and for all a radial $C^\infty$ bump $\phi \ge 0$ supported in the unit disc with $\phi = 1$ on $D(0, 1/2)$, and put $f(x) := \phi(|x - P_1|/r_1)$, $r_1 := 0.22$. Then $f$ is supported in $D(P_1, r_1) \subset W := (\tau' + L) + D(0, r_0)$, its $L$-translates are disjoint ($2r_1 < \ell_1$), so $f$ defines a function on $\mathbb R^2/L$ with Fourier coefficients $\hat f(\xi) = r_1^2\hat\phi(r_1\xi)\,e(-\langle\xi, P_1\rangle)$, $\xi \in L^*$, and $c_f := \hat f(0) \ge \pi r_1^2/4 = 0.038$. Since $|\hat\phi(w)| \le C_4(1 + |w|)^{-4}$ and $L^*$ has $\ell_1(L^*) \ge 1/\ell_2 \ge 1/2$, the sums $S := \sum_{\xi \ne 0}|\hat f(\xi)|$ and the tails $\sum_{|\xi| > \Xi}|\hat f(\xi)|$ are bounded by absolute constants, and there is an absolute $\Xi$ with $\sum_{|\xi| > \Xi}|\hat f(\xi)| \le c_f/2$. If $g_m \notin W$ for $1 \le m \le M$, then there is $\xi \in L^*$ with $0 < |\xi| \le \Xi$ and

$$\|\langle \xi, g\rangle\| \le \beta_J := \frac{S}{c_f\,M}. \tag{2.1}$$

*Proof.* $0 = \sum_{m=1}^M f(mg) = Mc_f + \sum_{\xi \ne 0}\hat f(\xi)\sum_{m=1}^M e(m\langle\xi, g\rangle)$, and $|\sum_{m \le M}e(m\theta)| \le \min(M, 1/(2\|\theta\|))$. Hence $\sum_{0 < |\xi| \le \Xi}|\hat f(\xi)|\min(M, 1/(2\|\langle\xi,g\rangle\|)) \ge Mc_f/2$, so some $\xi$ in that range has $\min(M, 1/(2\|\langle\xi,g\rangle\|)) \ge Mc_f/(2S)$, which (as $c_f < 2S$) gives (2.1). $\square$

On $E_J$ the hypothesis holds by (0.1) with $\rho_{J-m} \ge r_0$. Write $\xi = n\xi_0$ with $\xi_0 \in L^*$ primitive, $n \le |\xi|/\ell_1(L^*) \le 2\Xi$; let $e := \xi_0/|\xi_0|$, $e' \perp e$ a unit vector, $u_0 \in L$ the primitive vector along $e'$ and $v \in L$ with $\langle\xi_0, v\rangle = 1$. Then $|u_0| = |\xi_0|$ (the lines $\langle\xi_0, x\rangle = k$ are $1/|\xi_0|$ apart and $L$ has covolume $1$), $L = \mathbb Zu_0 + \mathbb Zv$, and the family $F := \{x : \langle\xi_0, x\rangle \in \mathbb Z\} \supset L$ reduces mod $L$ to one closed geodesic $\gamma$ of length $|\xi_0|$ (the line through $0$ in direction $e'$, modulo $u_0$). In the coordinates $(\sigma, t) := (\langle\xi_0, x\rangle, \langle e', x\rangle)$ the torus $\mathbb R^2/L$ has fundamental domain $(-1/2, 1/2] \times [0, |\xi_0|)$ with the product of the uniform measures (the Jacobian is $|\xi_0|$, and $(0, |\xi_0|)$, $(1, \langle v, e'\rangle)$ generate the image lattice), so for uniform $g$ the coordinates $\sigma_g, t_g$ are independent and uniform.

**Lemma 5 (one-dimensional dichotomy; proved).** Let $\alpha \in \mathbb R/\Lambda\mathbb Z$, $0 < \delta < \Lambda$, $K := \lceil \Lambda/\delta\rceil$, $N \ge 4K$. Either the points $j\alpha$, $1 \le j \le N$, are $\delta$-dense in $\mathbb R/\Lambda\mathbb Z$ (every point is within $\delta$ of one of them), or there is $k \le K$ with $\|k\alpha\|_\Lambda < 2K\Lambda/N$. The set of $\alpha$ for which the second alternative holds has measure $\le 4K^2\Lambda/N$.

*Proof.* Scale to $\Lambda = 1$. By Dirichlet there is $k \le K$ with $\theta := \|k\alpha\| \le 1/(K+1) < \delta$. The points $jk\alpha$, $1 \le j \le \lfloor N/k\rfloor$, form a progression of step $\pm\theta$ and total length $(\lfloor N/k\rfloor - 1)\theta$. If this is $\ge 1$ the progression wraps the circle and is $\theta$-dense, hence $\delta$-dense. Otherwise $(N/k - 2)\theta < 1$, so $\theta < k/(N-2k) \le 2K/N$ (as $N \ge 4K$). The set $\{\alpha : \|k\alpha\| < \varepsilon\}$ has measure $2\varepsilon$; sum over $k \le K$. $\square$

**Lemma 6 (sweep; proved).** Let $\theta_0 := \min(10^{-3},\ 0.005\,c_f/(4.2\,S))$, $M' := \lfloor\theta_0 J\rfloor$, $\eta := 0.005$, $\delta := 0.005$, $n' := n/\gcd(n, p)$ where $\langle\xi, g\rangle = p + \beta'$, $p \in \mathbb Z$, $|\beta'| = \|\langle\xi,g\rangle\| \le \beta_J$. On $E_J \cap \{\rho_J \le 1\}$, with $\xi$ from Lemma 4, the quantity $\alpha'' := n'\langle g, e'\rangle - p'\langle v, e'\rangle$ ($p' := pn'/n \in \mathbb Z$), which for fixed $L$ and $\sigma_g$ is uniform on $\mathbb R/|\xi_0|\mathbb Z$, satisfies the second alternative of Lemma 5 with $\Lambda = |\xi_0|$, $\delta = 0.005$, $N = \lfloor M'/n'\rfloor$.

*Proof.* For $m \le M'$: $\langle\xi_0, mg\rangle = m(p + \beta')/n$, so $\operatorname{dist}(mg, \{\langle\xi_0,x\rangle \in \tfrac1n\mathbb Z\}) \le m\beta_J/|\xi| \le \theta_0 J\cdot S/(c_f(J/2 - 1)|\xi|) \le 4.2\theta_0 S/c_f \le \eta$ (using $|\xi| \ge \ell_1(L^*) \ge 1/2$, $J \ge 190$ and the definition of $\theta_0$). For $m = jn'$ the nearest line is $\langle\xi_0, x\rangle = jp' \in \mathbb Z$, a line of $F$; translating it by $-jp'v$ onto the line through $0$ shows that the foot $q_j$ of $mg$ on $F$, read on the geodesic $\gamma$, sits at position $j\alpha'' \pmod{|\xi_0|}$, and $|g_m - q_j| \le \eta$ for a suitable representative $g_m$. Suppose, for contradiction, that the points $j\alpha''$, $j \le N$, are $\delta$-dense on $\gamma$. Every point $q$ of the line $F_0 := \{\langle\xi_0, x\rangle = 0\}$ is then within $\delta$ of some $q_j + ku_0$, and by (0.1) and $L$-periodicity $D(q_j + ku_0, \rho_{J-m}) \cap (\tau' + L) = \emptyset$ with $m = jn' \le M'$, hence

$$D(q, r') \cap (\tau' + L) = \emptyset \quad\text{for all } q \in F_0,\qquad r' := \rho_{J-M'} - \eta - \delta,$$

and by periodicity for all $q \in F$. Now $\rho_{J-M'}^2 \ge \rho_J^2(1 - 2M'\mu/\rho_J^2) \ge \rho_J^2(1 - \theta_0)$, so $r' \ge \kappa\rho_J$ with $\kappa := 1 - \theta_0 - 0.01/\rho_* \ge 0.9830$ (as $\theta_0 \le 10^{-3}$), and $r' \ge 0.6099$. Consequences:

(a) The lines of $F$ are $h := 1/|\xi_0|$ apart, and every point of the plane is within $h/2$ of $F$; since the coset is non-empty, $h/2 > r'$, i.e. $|\xi_0| < 1/(2r') \le 0.82$ and $h > 1.22$.

(b) Coset lines (the lines $\langle\xi_0, x\rangle \equiv \langle\xi_0, \tau'\rangle \bmod 1$) are also $h > 1.22$ apart, and $D_J$ has diameter $2\rho_J \le 2$, so at most two coset lines meet $D_J$, both at distance $\ge r'$ from the line $F_0 \ni 0$ and $< \rho_J$ from $0$. Two such lines on the same side of $F_0$ would be $\le \rho_J - r' \le (1-\kappa)\rho_J \le 0.017$ apart, contradicting $h > 1.22$; so they lie on opposite sides and $h = t_1 + t_2 < 2\rho_J$, i.e. $|\xi_0| > 1/(2\rho_J)$.

(c) Three non-collinear coset points on two lines: one line carries two of them, at distance $|u_0| = |\xi_0|$ along a chord of length $\le 2\sqrt{\rho_J^2 - r'^2} \le 2\rho_J\sqrt{1 - \kappa^2}$ (Lemma 2). With (b): $1/(2\rho_J) < 2\rho_J\sqrt{1-\kappa^2}$, i.e. $1 < 4\rho_J^2\sqrt{1 - \kappa^2} \le 4\sqrt{1 - 0.983^2} = 0.73$: contradiction. $\square$

**Proposition A (compact regime; proved).** $\Pr\bigl(\bigcup_{J:\ \rho_J \le 1}E_J\bigr) \le C_A\mu^2$ with an absolute constant $C_A$.

*Proof.* On $E_J$ with $\rho_J \le 1$, Lemmas 4 and 6 give $\xi \in L^*$, $0 < |\xi| \le \Xi$, with $\|\langle\xi, g\rangle\| \le \beta_J$ (a condition on $\sigma_g$ alone, of measure $2\beta_J$) and $\alpha''$ in a set of measure fraction $\le 4K^2/N \le 4K^2\,n'/(\theta_0 J - 2n')$, $K = \lceil 200|\xi_0|\rceil \le 200\Xi + 1$, $n' \le 2\Xi$ (a condition which, for fixed $L$ and $\sigma_g$, concerns the uniform coordinate $t_g$ alone, because $t \mapsto n't - {\rm const}$ preserves the uniform measure on $\mathbb R/|\xi_0|\mathbb Z$). Both tolerances decrease in $J$, so the union over $J \ge J_{\min}$ of these conditions is contained in the condition at $J_{\min}$, and $\#\{\xi \in L^* : 0 < |\xi| \le \Xi\} \le C(\Xi)$ uniformly over lattices with $\ell_1(L^*) \ge 1/2$. Hence, for every $L$,

$$\Pr_g\Bigl(\bigcup_{J}E_J \cap \{\rho_J \le 1\}\Bigr) \le C(\Xi)\cdot\frac{2S}{c_f(J_{\min}/2 - 1)}\cdot\frac{4(200\Xi + 1)^2\cdot 2\Xi}{\theta_0 J_{\min} - 4\Xi} \le \frac{C'}{J_{\min}^2} \le C_A\mu^2. \qquad\square$$

## 3. Thin regime $\rho_J > 1$: the two-line structure

Assume $\mu \le 10^{-3}$ and $\rho_J > 1$ on $E_J$. All coset points lie on the lattice lines in the direction of $u$ (spacing $s = 1/\ell_1$, points $\ell_1$ apart on each line). Write $p(x) := \langle x, e_\perp\rangle$ for the coordinate perpendicular to $u$ and $\pi(x) := \langle x, e_\parallel\rangle$ for the parallel one. In these coordinates $\mathbb R^2/L$ has the fundamental domain $[0, s) \times [0, \ell_1)$ with product measure, so for the glue $(\sigma, \gamma) := (p(g) \bmod s,\ \pi(g) \bmod \ell_1)$ and for the translation $(\theta_0, \pi_0) := (p(\tau') \bmod s,\ \pi(\tau') \bmod \ell_1)$ all four coordinates are independent and uniform (given $L$). Here $g$ is represented by the vector $\hat g$ with $p(\hat g) = \hat\sigma \in (-s/2, s/2]$, so that coset $J - m$ is $\tau' - m\hat g + L$ and the line $\Lambda_1 - m\hat g$ of that coset sits at perpendicular position $p(\Lambda_1) - m\hat\sigma$ with point phase $\pi_0 - m\gamma$, $\gamma := \pi(\hat g) \bmod \ell_1$.

**Lemma 7 (two lines, pinned spacing; proved).** Put $\rho''_m := \sqrt{\rho_{J-m}^2 - \ell_1^2/4}$ (the distance beyond which a line has chord $\le \ell_1$ in $D_{J-m}$). On $E_J$: every line of coset $J - m$ ($1 \le m \le J$) is at distance $\ge \rho''_m$ from $0$ (Lemma 2 and (0.1)); hence the $s$-periodic line pattern of coset $J-m$ avoids $(-\rho''_m, \rho''_m)$ and $s \ge 2\rho''_1$. With $s < 2\rho_J$ (Lemma 1): $\rho_{J-1}^2 \le s^2/4 + \ell_1^2/4 = (\ell_1^{-2} + \ell_1^2)/4$, and $\rho_{J-1} \ge \sqrt{1 - 2\mu} \ge 0.999$ forces $\ell_1 \le 0.53$ (the other root $\ell_1 \ge 1.88$ exceeds $1.075$). Moreover $s \ge 2\rho''_1 > \rho_J$ (as $3\rho_J^2 > 8\mu + \ell_1^2$), so exactly two coset-$J$ lines meet $D_J$, at signed positions $\theta_0$ and $\theta_0 - s$ in $(-\rho_J, \rho_J)$, and one of them, call it $\Lambda_1$, carries two of the three points (Lemma 1 gives at least two lines; three points on two lines). Its depth $d_1 := \rho_J - |p(\Lambda_1)|$ satisfies $c_0 := c(d_1, \rho_J) > \ell_1$ (Lemma 2), i.e. $d_1 > \rho_J - \rho''_0$. $\square$

**Step 1: the perpendicular glue.** Let $\theta_m := \theta_0 - m\sigma \bmod s$ be the pattern phase of coset $J - m$ (the pattern is $\theta_m + s\mathbb Z$). By Lemma 7, $\theta_m \in A_m := [\rho''_m, s - \rho''_m]$, an interval centred at $s/2$ of length $L_m := s - 2\rho''_m \le 2\rho_J - 2\rho''_m \le 2(\rho_J - \rho_{J-m}) + 2(\rho_{J-m} - \rho''_m) \le 2.84\,m\mu/\rho_J + 3\lambda$ for $m \le J/2$, where $\lambda := \ell_1^2/(8\rho_J)$ (Lemma 3, and $\rho_{J-m} - \rho''_m = (\ell_1^2/4)/(\rho_{J-m} + \rho''_m) \le 1.5\lambda$ since $\rho_{J-m}, \rho''_m \ge 0.69\rho_J$). For $1 \le m \le J/4$: $\|m\sigma\|_s = \|\theta_m - \theta_{2m}\|_s \le (L_m + L_{2m})/2 \le a + bm$ with $a := 3\lambda$, $b := 4.5\mu/\rho_J$.

*Lemma T (proved).* If $\|m\sigma\|_s \le a + bm$ for $1 \le m \le M_1$ and $a + bM_1 \le s/4$, then $\|\sigma\|_s \le a/M_1 + b$. *Proof.* Let $\hat\sigma \in (-s/2, s/2]$ represent $\sigma$. If $|\hat\sigma| > s/4$ then $\|\sigma\|_s = |\hat\sigma| > s/4 \ge a + b$, contradicting $m = 1$. So $|\hat\sigma| \le s/4$; if $M_1|\hat\sigma| \le s/2$ then $\|M_1\sigma\|_s = M_1|\hat\sigma| \le a + bM_1$ and we are done. Otherwise let $m_0 := \lfloor s/(2|\hat\sigma|)\rfloor \in [2, M_1)$; then $\|m_0\sigma\|_s = m_0|\hat\sigma| \in (s/2 - |\hat\sigma|, s/2] \subset (s/4, s/2]$, contradicting $\|m_0\sigma\|_s \le a + bM_1 \le s/4$. $\square$

With $M_1 := \lfloor J/8\rfloor$: $bM_1 \le 4.5\mu\rho_J/(16\mu)\cdot$ (using $J \le \rho_J^2/(2\mu)$) $= 0.28\rho_J$ and $a \le 3\cdot 0.28/(8\rho_J) \le 0.11\rho_J$ (as $\rho_J > 1$), while $s/4 \ge \rho''_1/2 \ge 0.48\rho_J$ (as $\rho''_1 \ge \rho_J\sqrt{1 - 0.072} \ge 0.963\rho_J$): the hypothesis holds, and with $J \ge \rho_J^2/(2.1\mu)$,

$$\|\sigma\|_s \le \frac{24\lambda}{J} + \frac{4.5\mu}{\rho_J} \le \frac{50\lambda\mu}{\rho_J^2} + \frac{4.5\mu}{\rho_J} \le \frac{6.3\,\mu}{\rho_J} =: \varepsilon_\sigma. \tag{3.1}$$

So $\sigma$ lies in a set of measure $2\varepsilon_\sigma$, i.e. $\Pr_\sigma \le 2\varepsilon_\sigma/s \le 6.6\mu/\rho_J^2$ (using $s \ge 2\rho''_1 \ge 1.92\rho_J$). No wrap: for $m \le J/8$, $m\varepsilon_\sigma \le 0.8\rho_J < s/2$, so the line $\Lambda_1$ of coset $J-m$ is the line $\Lambda_1$ shifted by $-m\hat\sigma$ with $|m\hat\sigma| \le m\varepsilon_\sigma$.

**Step 2: the translation, perpendicular coordinate.** Let $c_m := c(d_1^{(m)}, \rho_{J-m})$ be the chord of (the shifted) $\Lambda_1$ in $D_{J-m}$, where $d_1^{(m)} = \rho_{J-m} - |p(\Lambda_1) - m\hat\sigma| \ge d_1 - 1.42m\mu/\rho_J - m\varepsilon_\sigma$ (Lemma 3, (3.1)). By Lemma 2 and (0.1), $c_m \le \ell_1$ for every $m \ge 1$ with $c_m > 0$, while $c_0 > \ell_1$. Since $c^2 = 4(2\rho d - d^2)$ and the chord is decreasing in $m$,

$$c_0^2 - c_1^2 \le 8\rho_J(1.42 + 6.3)\mu/\rho_J + 8d_1\cdot 1.42\mu/\rho_J \le 70\mu \quad (d_1 \le \rho_J),$$

so $c_0^2 \in (\ell_1^2, \ell_1^2 + 70\mu]$. As $c_0^2 = 4(2\rho_Jd_1 - d_1^2)$ is increasing in $d_1 \in (0, \rho_J]$ with derivative $8(\rho_J - d_1) \ge 4\rho_J$ for $d_1 \le \rho_J/2$ (here $2\rho_Jd_1 - d_1^2 \le (\ell_1^2 + 70\mu)/4 \le 0.09$, so $d_1 \le 0.09/\rho_J \le \rho_J/2$), $d_1$ lies in an interval of length $\le 70\mu/(4\rho_J) = 17.5\mu/\rho_J$; $\Lambda_1$ is one of the two lines, on either side: $\theta_0$ lies in a set of measure $\le 4\cdot 17.5\mu/\rho_J$, i.e.

$$\Pr_{\theta_0} \le 70\mu/(\rho_J s) \le 36.5\mu/\rho_J^2. \tag{3.2}$$

**Step 3: the translation, parallel coordinate, and the parallel glue.** Let $\psi_m := \pi_0 - m\gamma \bmod \ell_1$ be the point phase on (the shifted) $\Lambda_1$ in coset $J-m$, measured from the foot of $0$ (the perpendicular shift does not move the foot's parallel coordinate). By Lemma 2: two points inside at $m = 0$ gives $\|\psi_0 - \ell_1/2\|_{\ell_1} \le e_0 := (c_0 - \ell_1)/2 \le (c_0^2 - \ell_1^2)/(4\ell_1) \le 17.5\mu/\ell_1$; emptiness at $m \ge 1$ with $c_m > 0$ gives $\|\psi_m - \ell_1/2\|_{\ell_1} \le (\ell_1 - c_m)/2 \le (\ell_1^2 - c_m^2)/(2\ell_1) \le (c_0^2 - c_m^2)/(2\ell_1) \le 32\,m\mu/\ell_1$ (the same computation as in Step 2 with $m$ in place of $1$: $c_0^2 - c_m^2 \le 63m\mu$, where $c_m^2$ may be taken as the formal value $4(2\rho_{J-m}d_1^{(m)} - (d_1^{(m)})^2)$, negative when the line has left the disc). The chord is positive while $c_0^2 - 63m\mu > 0$, so for all $m < M_3 := \ell_1^2/(63\mu)$. Hence

$$\|m\gamma\|_{\ell_1} = \|\psi_0 - \psi_m\|_{\ell_1} \le a' + b'm,\qquad a' := 17.5\mu/\ell_1,\quad b' := 32\mu/\ell_1,\quad 1 \le m < M_3.$$

*Case $\ell_1 \le 10\sqrt\mu$.* Use only Steps 1–2 and the Haar bound $\Pr(\ell_1 \le t) = 3t^2/\pi$: see the assembly below.

*Case $\ell_1 > 10\sqrt\mu$.* Then $M_3 > 100/63 > 1$; take $M_1' := \lfloor M_3/8\rfloor$, so $a' + b'M_1' \le 17.5\mu/\ell_1 + 0.064\ell_1 \le \ell_1/4$ (as $\mu \le \ell_1^2/100$), and Lemma T (with $s$ replaced by $\ell_1$) gives

$$\|\gamma\|_{\ell_1} \le \frac{a'}{M_1'} + b' \le \frac{8\cdot 63\cdot 17.5\,\mu^2}{\ell_1^3}\cdot 1.1 + \frac{32\mu}{\ell_1} \le \frac{9600\,\mu^2}{\ell_1^3} + \frac{31\mu}{\ell_1} =: \varepsilon_\gamma,
\qquad \Pr_\gamma \le \frac{2\varepsilon_\gamma}{\ell_1} \le \frac{19200\mu^2}{\ell_1^4} + \frac{64\mu}{\ell_1^2} \le \frac{256\,\mu}{\ell_1^2} \tag{3.3}$$

(the last step uses $\ell_1^2 \ge 100\mu$). And from $\|\psi_0 - \ell_1/2\| \le e_0$:

$$\Pr_{\pi_0} \le 2e_0/\ell_1 \le 35\mu/\ell_1^2. \tag{3.4}$$

**Step 4: the union over $J$.** For fixed $L$ the facet index is pinned: $s < 2\rho_J$ and $s \ge 2\rho''_1$ give $\rho_J^2 \in (s^2/4,\ s^2/4 + \ell_1^2/4 + 2\mu]$, i.e. $J + \varphi \in (s^2/(8\mu),\ s^2/(8\mu) + \ell_1^2/(8\mu) + 1]$: at most $N_J := \ell_1^2/(8\mu) + 2$ values of $J$.

**Proposition B (thin regime; proved).** $\Pr\bigl(\bigcup_{J:\ \rho_J > 1}E_J\bigr) \le C_B\mu^3$ with an absolute constant $C_B$.

*Proof.* Condition on $L$ with $\ell_1 \le 0.53$ (Lemma 7; otherwise the event is empty). For each admissible $J$, the event $E_J$ forces $(\sigma, \theta_0, \pi_0, \gamma)$ into sets whose measures, conditionally on the preceding coordinates, are bounded by (3.1)–(3.4); by Fubini $\Pr(E_J \mid L) \le \Pr_\sigma\Pr_{\theta_0}\Pr_{\pi_0}\Pr_\gamma$. With $\rho_J \ge s/2 = 1/(2\ell_1)$, so $1/\rho_J^2 \le 4\ell_1^2$:

- if $\ell_1 > 10\sqrt\mu$: $\Pr(E_J \mid L) \le (26.4\mu\ell_1^2)(146\mu\ell_1^2)(35\mu/\ell_1^2)(256\mu/\ell_1^2) \le 3.5\cdot 10^7\,\mu^4$, and summing over $\le N_J \le 0.036/\mu + 2$ values of $J$: $\le 1.3\cdot 10^6\,\mu^3$;
- if $\ell_1 \le 10\sqrt\mu$: $\Pr(E_J \mid L) \le (26.4\mu\ell_1^2)(146\mu\ell_1^2) \le 3.9\cdot 10^7\mu^4$, $N_J \le 14.5$, and $\Pr(\ell_1 \le 10\sqrt\mu) = 300\mu/\pi$: contribution $\le 5.4\cdot 10^{10}\mu^5$.

Integrating over $L$ gives the claim (the first case carries the Haar weight $\Pr(\ell_1 \le 0.53) \le 0.27$). $\square$

## 4. Proof of the Theorem

$P_{\rm facet} = \Pr(\bigcup_J E_J) \le \Pr(\bigcup_{J: \rho_J \le 1}E_J) + \Pr(\bigcup_{J:\rho_J > 1}E_J) \le C_A\mu^2 + C_B\mu^3 \le C\mu^2$ for $\mu \le \mu_0 := 10^{-3}$ (and $\mu_0$ small enough that $J_{\min} \ge 190$, $\theta_0J_{\min} \ge 8\Xi\cdot(400\Xi + 2)$ in Lemma 6, which is an absolute requirement). $\square$

**Remarks.** (i) The exponent $2$ comes entirely from the glue in the compact regime: one factor $1/J$ from the Fourier confinement to a line family, one from the one-dimensional torsion dichotomy along it. The measured $\mu^4$ carries two further factors from the shape-and-translation event (three coset points within a ring of width $O(\mu)$ around a circle: section 8 measures exponent $\approx 2.7$–$3$ in the ring width), which is not needed for $J < \infty$ and is not proved here. (ii) In the thin regime the proof gives $\mu^3$, with the glue contributing $\mu^2$ ($\sigma$ and $\gamma$) and the translation $\mu^2$ ($\theta_0$ and $\pi_0$), one power lost to the union over $J$. (iii) The constants are absurdly large ($C_B \sim 10^6$) because every inequality was rounded generously; the data $P(0.02) = 2.5\cdot 10^{-6}$ are of course far below $C\mu^2$, so the Theorem is purely asymptotic. (iv) Nothing in Sections 2–3 uses the Haar measure beyond the tail $\Pr(\ell_1 \le t) = 3t^2/\pi$ and the independence of $(L, \tau', g)$; the compact regime is a statement for every fixed $L$ with $\ell_1 > 1/2$.

## 5. What the manuscript should say

Replace "$J$'s head is computed, not proved" by: "$P_{\rm facet}(\mu) \le C\mu^2$ for $\mu \le \mu_0$ (proved, [gapH78/PROOF.md]: Fourier confinement of the glue orbit to a line family, sweep contradiction with the inscribed-triangle area bound, two-line structure for thin lattices), so $J < \infty$ and its head below $0.02$ is bounded; the value $3.5\cdot 10^{-4}$ of the head is computed." Theorems B and C of the 3-d manuscript then lose the proviso "$J < \infty$". The same scheme should extend to $d \ge 4$ (needed exponent $a > 2d/(d+1)$, i.e. $a > 8/5$ for $d = 4$): the Fourier confinement and the one-dimensional dichotomy are dimension-free, the sweep contradiction needs the $(d-1)$-dimensional analogue of (a)–(c); not done here.

## 6. Numerics (files `ring.py`, `glue.py`, `ring065.json`, `ring070.json`, `g01.json`, `g005.json`, `g003.json`)

**(a) Lemma D of the brief (shape-and-translation measure; computed, not used in the Theorem).** $P(w) := \Pr\{$a Haar coset has $\ge 3$ non-collinear points in the ring of width $w$ around the circle $|x| = \rho\}$, scrambled Sobol, $4.1\cdot 10^6$ samples at $\rho = 0.65$ and $2.1\cdot 10^6$ at $\rho = 0.70$:

| $w$ | 0.2 | 0.1 | 0.05 | 0.025 | 0.0125 | fitted exponent |
|---|---|---|---|---|---|---|
| $P(w)$, $\rho = 0.65$ | $2.38\cdot 10^{-2}$ | $3.57\cdot 10^{-3}$ | $4.68\cdot 10^{-4}$ | $5.7\cdot 10^{-5}$ | $5.6\cdot 10^{-6}$ (23 hits) | $3.01$ |
| $P(w)$, $\rho = 0.70$ | $2.59\cdot 10^{-2}$ | $3.71\cdot 10^{-3}$ | $5.00\cdot 10^{-4}$ | $7.0\cdot 10^{-5}$ | $9.2\cdot 10^{-6}$ (19 hits) | $2.86$ |

So the ring event scales like $w^3$ (one shape condition, two translation conditions), as the brief's heuristic predicted. Combined with a glue factor $\mu$ this is the $\mu^4$ of the data; the Theorem proves only the glue part ($\mu^2$) and does not use this.

**(b) The glue dichotomy on actual facets.** With the h58 sampler (unchanged), all facet samples were kept and, for each, $\xi :=$ the dual vector perpendicular to the shortest lattice vector ($|\xi| = \ell_1$), the perpendicular coordinate $\|\langle\xi, g\rangle\|$, the parallel coordinate $\gamma \bmod \ell_1$, the reduced $|g|$ and $k^* := \min\{k \le 10 : |kg \bmod L| < 0.1\}$ were computed:

| $\mu$ | samples | facets | $P_{\rm facet}$ | median $J$ | $\|\langle\xi,g\rangle\|\cdot J$: median / 90 % / max | $\gamma/\ell_1$: median / 90 % | $k^* = 1$ | no $k^* \le 10$ |
|---|---|---|---|---|---|---|---|---|
| 0.1 | $2.1\cdot 10^6$ | 3054 | $1.46\cdot 10^{-3}$ | 3 | 0.13 / 0.28 / 1.00 | 0.19 / 0.39 | 28 % | 58 % |
| 0.05 | $8.4\cdot 10^6$ | 824 | $9.8\cdot 10^{-5}$ | 6 | 0.125 / 0.26 / 0.49 | 0.14 / 0.40 | 62 % | 26 % |
| 0.03 | $1.7\cdot 10^7$ | 223 | $1.33\cdot 10^{-5}$ | 9 | 0.12 / 0.26 / 0.41 | 0.10 / 0.39 | 88 % | 4 % |

Readings. (i) The Fourier confinement (2.1) is visible directly: in every one of the 4101 facets the perpendicular glue coordinate satisfies $\|\langle\xi, g\rangle\| \le 1/J$ (and $\le 0.5/J$ at $\mu \le 0.05$), with the dual vector of the shortest direction playing the role of $\xi$; its median is $0.12/J$ at every $\mu$, i.e. a $1/J \sim \mu$ law, the first factor of the Theorem. (ii) The parallel coordinate is *not* small: $\gamma/\ell_1$ is spread over $[0, 1/2]$ (median $0.1$–$0.2$, 90 % quantile $0.39$). This is exactly what Lemma 5 allows: $\gamma$ near a torsion point $a\ell_1/k$ of bounded order $k$, not near $0$; the share with $|g| < 0.1$ ($k^* = 1$) grows from 28 % to 88 % as $\mu$ falls, so the order-one torsion dominates asymptotically while higher orders are still common at $\mu = 0.1$. (iii) $P_{\rm facet}$: $\ln(9.8\cdot 10^{-5}/1.33\cdot 10^{-5})/\ln(0.05/0.03) = 3.9$, consistent with section 106's $16\mu^4$ ($16\cdot 0.03^4 = 1.3\cdot 10^{-5}$ ✓). (iv) The smallest $\ell_1$ among facets was $0.17$ at $\mu = 0.03$ ($\rho_J$ up to about $2.9$), so the thin regime of Section 3 does occur in the samples, at a few per cent.

**(c) The strip bound of the brief** ($0.40 < 1/2$) was not needed: the sweep contradiction in Lemma 6 runs through (a)–(c) with the explicit chain $r' \ge 0.983\rho_J \ge 0.6099$, $|\xi_0| < 0.82$, $h > 1.22$, $4\rho_J^2\sqrt{1-\kappa^2} \le 0.73 < 1$.


## Referee corrections (h87, 18:23 UTC)

The proof holds after one minor fix and three constant corrections (see `../h87/REPORT.md` for the replacement texts):

1. Lemma 4: add "c_f < 2S because f(P_1) = 1 <= c_f + S with c_f <= pi r_1^2 = 0.152 gives S >= 0.85".
2. Lemma 6: kappa = 1 - 1e-3 - 0.01/0.6204 = 0.98288 (text 0.9830); h >= 1.2196 (text > 1.22); the chain survives: 4 sqrt(1 - kappa^2) = 0.737 < 1, same-side lines <= 0.0172 apart < h.
3. Step 3 (thin regime): Lemma T was applied with M_1' = floor(M_3/8), which is 0 for 10 sqrt(mu) < ell_1 < 22.45 sqrt(mu), so (3.3) was unjustified there. Fix: the m = 1 constraint alone gives ||gamma|| <= a' + b' = 49.5 mu/ell_1, hence Pr_gamma <= 99 mu/ell_1^2 <= 256 mu/ell_1^2 whenever ell_1^2 > 63 mu. Lemma T is not needed in Step 3; Prop. B's constant becomes 4.7e5 mu^3.
4. Step 2: c_0^2 - c_1^2 <= 63 mu (with d_1 <= 0.09/rho_J as in Step 3; text 70 mu), Pr_theta0 <= 33 mu/rho_J^2; Step 1: rho_{J-m}, rho''_m >= 0.656 rho_J (text 0.69); Lemma 7: root ell_1 <= 0.519 (0.53 valid); eps_sigma = 6.30 mu/rho_J holds.

Referee numerics (fresh seeds): P_facet = 1.45e-3, 1.07e-4, 1.34e-5, 2.1e-6 at mu = 0.1, 0.05, 0.03, 0.02; in all 1700 facets the minimum over dual xi with |xi| <= 3 of ||<xi, g>|| J is <= 0.30, median 0.05-0.07 (a 1/J law), against a control median growing like J.
