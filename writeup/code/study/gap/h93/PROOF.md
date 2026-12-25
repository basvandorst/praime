# The ring factor: $P_{\rm facet}(\mu) \le C\mu^4$ in the compact regime, $C\mu^3$ overall

Fork gapH93, 25 December 2026, loops 659–663. Extends `../h78/PROOF.md` (with the corrections of `../h87/REPORT.md`), whose notation is used throughout: Haar-random unimodular $L \subset \mathbb R^2$, uniform translation $\tau$, uniform glue $g$, uniform depth phase $\varphi$; $\rho_j^2 = 2(j + \varphi)\mu$; coset $j$ is $\tau + jg + L$; $J$ the first non-empty index; $\tau' = \tau + Jg$; facet event $E_J$; (0.1): $(\tau' + L) \cap D(g_m, \rho_{J-m}) = \emptyset$ for $1 \le m \le J$ and any representative $g_m$ of $mg \bmod L$; $\rho_* = (2/(3\sqrt3))^{1/2} = 0.6204$; compact regime $\rho_J \le 1$ (then $\ell_1 > 1/2$, $\ell_2 < 2$), thin regime $\rho_J > 1$.

**Theorem R.** There are absolute constants $C_A', C_B, \mu_0$ with
$$\Pr\Bigl(\bigcup_{J:\ \rho_J \le 1}E_J\Bigr) \le C_A'\mu^4, \qquad P_{\rm facet}(\mu) \le C_A'\mu^4 + C_B\mu^3 \le C\mu^3 \qquad (0 < \mu \le \mu_0).$$
The compact-regime exponent $4$ matches the data (local exponents $3.9$–$4.3$, Section 5); the thin-regime bound $\mu^3$ is h78's Proposition B, unchanged, and the data do not decide between exponent $3$ and $4$ there (Section 5). Labels: Lemmas R1–R5, G, G$'$ and Theorem R are **proved** (constants tracked, not optimised; the level-set constant of Lemma R5 is computed, its finiteness is proved).

## 1. Lemma R (three coset points in a thin ring)

**Lemma R (proved).** Let $\rho \in [\rho_*, 1]$ and $0 < w \le w_0 := 10^{-2}$. For Haar $L$ and uniform $\tau \in \mathbb R^2/L$,
$$\Pr\bigl(\tau + L \text{ holds three non-collinear points in } A(\rho, w) := \{\rho - w \le |x| \le \rho\}\bigr) \le C_R\,w^3 .$$

*Proof.* Let $P_1, P_2, P_3 \in (\tau + L) \cap A(\rho, w)$ be non-collinear.

**(R1) Area and sides.** $|P_i - P_j| \le 2\rho \le 2$. The area is $\tfrac12|\det(P_2 - P_1, P_3 - P_1)| \in \tfrac12\mathbb Z_{>0}$ and at most $(3\sqrt3/4)\rho^2 \le 1.299$, so it is $1/2$ or $1$; area $1$ needs $\rho \ge (4/(3\sqrt3))^{1/2} = 0.8774$.

**(R2) Circumcentre and circumradius.** Write $P_i = c + Re_i$ ($c$ circumcentre, $R$ circumradius, $e_i$ unit). Then $|P_i|^2 - |P_j|^2 = 2R\langle c, e_i - e_j\rangle$, and $\bigl||P_i|^2 - |P_j|^2\bigr| \le 2\rho w$ since $|P_i| \in [\rho - w, \rho]$. With $M$ the $2 \times 2$ matrix with rows $d_1 = e_1 - e_2$, $d_2 = e_1 - e_3$: $|Mc|_2 \le \sqrt2\rho w/R$; $|\det M| = |d_1 \wedge d_2| = 2\,\mathrm{Area}(e_1e_2e_3) = 2\,\mathrm{Area}(P)/R^2$ and $\|M\|_{\rm op} \le \|M\|_F \le \sqrt 8$, so $\sigma_{\min}(M) \ge \mathrm{Area}(P)/(\sqrt2R^2)$ and
$$|c| \le \frac{\sqrt2\rho w}{R\sigma_{\min}} \le \frac{2\rho R\,w}{\mathrm{Area}(P)} \le 16w, \qquad |R - \rho| \le |c| + w \le 17w,$$
using $\mathrm{Area} \ge 1/2$, $\rho \le 1$ and $R = abc/(4\,\mathrm{Area}) \le 8/2 = 4$. (No angle bound is needed: the area controls the conditioning of $M$.)

**(R3) Finitely many triangles per lattice.** $(a, b) := (P_2 - P_1, P_3 - P_1) \in L^2$ with $|a|, |b|, |a - b| \le 2$ and $|\det(a, b)| \in \{1, 2\}$. Two independent lattice vectors of length $\le 2$ give $\ell_2 \le 2$, hence $\ell_1 \ge 1/\ell_2 \ge 1/2$ (covolume $1 \le \ell_1\ell_2$), so the discs of radius $1/4$ about the lattice points in $\bar D(0, 2)$ are disjoint inside $\bar D(0, 9/4)$: at most $81$ such points, at most $C_2 := 81^2$ ordered pairs $(a, b)$.

**(R4) The translation.** For fixed $L$ and a fixed pair $T = (a, b)$ with circumcentre $c_T$ of the triangle $(0, a, b)$, the three points $\tau + l + (0, a, b)$ ($l \in L$) have circumcentre $\tau + l + c_T$, and (R2) requires $|\tau + l + c_T| \le 16w$ for some $l$: $\tau$ lies in $(-c_T + D(0, 16w)) \bmod L$, of measure $\le 256\pi w^2$. Hence
$$\Pr_\tau(\text{ring event} \mid L) \le 256\pi w^2\cdot N_{17w}(L), \qquad N_\varepsilon(L) := \#\{(a, b) \in L^2 : |a|, |b|, |a-b| \le 2,\ |\det| \in \{1, 2\},\ |R(a, b) - \rho| \le \varepsilon\}.$$

**(R5) The shape: $\mathbb E_L N_\varepsilon(L) \le C_3\varepsilon$ for $\varepsilon \le \varepsilon_0$, uniformly in $\rho \in [\rho_*, 1]$.** *Area $1/2$ (bases).* Identify the unimodular lattice of shape $z = x + iy \in \mathbb H$ with the basis $u = y^{-1/2}(1, 0)$, $v = y^{-1/2}(x, y)$: $|u|^2 = 1/y$, $|v|^2 = |z|^2/y$, $|u - v|^2 = |z - 1|^2/y$, and the circumradius of $(0, u, v)$ is
$$R(z) = \frac{|u||v||u - v|}{4\cdot\frac12} = \frac{|z||z - 1|}{2y^{3/2}} .$$
Every ordered basis of $L_z$ with $\det = \pm1$ is $(\pm u, \pm v)\gamma$ for $\gamma \in SL(2, \mathbb Z)$, the quantities (sides, $R$) are rotation invariant, and the Haar probability is $(3/\pi)\,dx\,dy/y^2$ on a fundamental domain, so unfolding the sum over bases gives
$$\mathbb E_L N^{(1/2)}_\varepsilon \le 4\cdot\frac3\pi\int_{\Omega}\mathbf 1\bigl[|R(z) - \rho| \le \varepsilon\bigr]\frac{dx\,dy}{y^2} \le \frac{192}{\pi}\,\mathrm{Leb}\{z \in \Omega : |R(z) - \rho| \le \varepsilon\},$$
with $\Omega := \{y \ge 1/4,\ |z|^2 \le 4y,\ |z - 1|^2 \le 4y\}$ (sides $\le 2$), a compact subset of $\{1/4 \le y \le 4, |x| \le 4\}$ on which $y^{-2} \le 16$.

*Critical points of $R$.* $\partial_x\log R = x/A + (x-1)/B$, $\partial_y\log R = y/A + y/B - 3/(2y)$ with $A = |z|^2$, $B = |z-1|^2$. The first vanishes iff $xB = (1-x)A$; with $A - B = 2x - 1$ this reads $(2x - 1)(B - (1 - x)) = 0$: either $x = 1/2$ or $B = 1 - x$, i.e. $y^2 = x(1 - x)$ (the circle with diameter $[0, 1]$). On that circle $A = x$, $B = 1 - x$ and the second equation becomes $1/(x(1-x)) = 3/(2x(1-x))$, impossible. On $x = 1/2$: $A = B = 1/4 + y^2$ and $2y/(1/4 + y^2) = 3/(2y)$ gives $y^2 = 3/4$. So $R$ has exactly one critical point in $\mathbb H$, $z_0 = e^{i\pi/3}$, with $R(z_0) = 1/(2(\sqrt3/2)^{3/2}) = \rho_*$, and the Hessian there is $\nabla^2 R(z_0) = \rho_*\,I$ (from $\nabla^2\log R(z_0) = I$: $\partial_{xx} = (A - 2x^2)/A^2 + (B - 2(x-1)^2)/B^2 = 1$, $\partial_{yy} = (A - 2y^2)/A^2 + (B - 2y^2)/B^2 + 3/(2y^2) = 1$, $\partial_{xy} = 0$). Since $R \to \infty$ at $\partial\mathbb H$ and $\infty$, $z_0$ is the global minimum: $R \ge \rho_*$ on $\mathbb H$ (this is Lemma 1 of h78 again).

*Level-set measure.* Fix $r_0 > 0$ small. On $B(z_0, r_0)$, Taylor gives $R(z) = \rho_* + \tfrac{\rho_*}2|z - z_0|^2(1 + O(|z - z_0|))$, so $\{|R - \rho| \le \varepsilon\} \cap B(z_0, r_0)$ lies in an annulus $\{|z - z_0|^2 \in [2(\rho - \varepsilon - \rho_*)/\rho_*, 2(\rho + \varepsilon - \rho_*)/\rho_*]\cdot(1 + O(r_0))\}$ of area $\le (4\pi/\rho_*)(1 + O(r_0))\varepsilon = 20.3(1 + O(r_0))\varepsilon$. On the compact set $\Omega' := \Omega \setminus B(z_0, r_0)$, $|\nabla R| \ge m > 0$ ($R$ is smooth and has no critical point there), hence at every point $|\partial_xR| \ge m/\sqrt2$ or $|\partial_yR| \ge m/\sqrt2$; by continuity and compactness $\Omega'$ is covered by finitely many closed boxes $Q_1, \dots, Q_n$ on each of which one of the two partials is $\ge m/2$ in absolute value. On a box with $|\partial_yR| \ge m/2$, every vertical slice $\{x\} \times (Q \cap \Omega')$ meets $\{|R - \rho| \le \varepsilon\}$ in a set of length $\le 4\varepsilon/m$ per monotone piece (and $y \mapsto R(x, y)$ is strictly monotone on the box), so the box contributes $\le 4\varepsilon\,\mathrm{width}(Q)/m$; likewise for horizontal slices. Summing, $\mathrm{Leb}\{z \in \Omega : |R - \rho| \le \varepsilon\} \le C_3'\varepsilon$ with $C_3' = 20.3(1 + O(r_0)) + 4\sum_i\mathrm{diam}(Q_i)/m$, uniformly in $\rho \in [\rho_*, 1 + 17w_0]$. *Computed values* (`levelset.py`, grid $h = 2\cdot10^{-3}$): $\mathrm{Leb}/\varepsilon \to 10.19$ at $\rho = \rho_*$ (the Morse disc: $4\pi/(2\rho_*)\cdot\tfrac12$… exactly $\pi\cdot 2/\rho_*\cdot\tfrac12 = \pi/\rho_* = 5.06$ per side, i.e. $10.1$ for the two-sided window, matching), $21.8$ at $0.65$, $25.2$ at $0.70$, and the Haar-weighted ratio $\int\mathbf 1\,dx\,dy/(y^2\varepsilon) \to 13.5, 27.1, 27.3$ at $\rho = 0.6204, 0.65, 0.70$; $\min_{\Omega}|\nabla R|/|z - z_0| = 0.039$, so $m \ge 0.039\,r_0$.

*Area $1$ (index-2 sublattices).* A pair $(a, b) \in L^2$ with $|\det(a, b)| = 2$ is a basis of one of the three index-2 sublattices $L' \subset L$ (covolume 2). The map $L \mapsto$ (a uniformly chosen index-2 sublattice) sends Haar on unimodular lattices to Haar on covolume-2 lattices (Hecke invariance; standard, recalled), so $\mathbb E_L N^{(1)}_\varepsilon = 3\,\mathbb E_{L'}\#\{\text{bases of } L' \text{ with sides} \le 2,\ |R - \rho| \le \varepsilon\}$, and scaling $L' = \sqrt2\,L''$ with $L''$ unimodular turns this into the previous computation with $R$ replaced by $\sqrt2R(z)$ on $\Omega_2 := \{y \ge 1/2, |z|^2 \le 2y, |z-1|^2 \le 2y\}$: the same unique critical point $z_0$, minimum $\sqrt2\rho_* = 0.8774$, Hessian $\sqrt2\rho_*I$, so $\mathrm{Leb}\{z \in \Omega_2 : |\sqrt2R - \rho| \le \varepsilon\} \le C_3''\varepsilon$ (computed: $\mathrm{Leb}/\varepsilon = 14.9$ at $\rho = 0.90$, $12.5$–$14.6$ at $1.0$, stable in $\varepsilon$; minimum of $\sqrt2R$ on $\Omega_2$ is $0.8774$).

Together: $\mathbb E_L N_\varepsilon \le C_3\varepsilon$ with $C_3 := (192/\pi)C_3' + 3\cdot(96/\pi)\cdot C_3''\cdot(\text{Jacobian factor } 4)$, an absolute constant.

**Assembly of Lemma R.** $\Pr(\text{ring}) = \mathbb E_L\Pr_\tau(\text{ring} \mid L) \le 256\pi w^2\,\mathbb E_LN_{17w}(L) \le 256\pi\cdot 17\,C_3\,w^3 =: C_Rw^3$. $\square$

*Remark.* The three factors of $w$ are: one from the shape (circumradius of a basis triangle pinned to $\rho$ within $17w$), two from the translation (circumcentre within $16w$ of the origin). The sampler confirms $w^3$ (Section 5).

## 2. Lemma G: the glue of a compact-regime facet is near a torsion point of bounded order

**Lemma G (proved; a corollary of h78's Lemmas 4–6).** There are absolute constants $K'$, $C_g$ such that on $E_J \cap \{\rho_J \le 1\}$ (with $\mu \le \mu_0$) there is $k' \le K'$ and a representative $g_{k'}$ of $k'g \bmod L$ with
$$|g_{k'}| \le C_g/J \le C_g'\,\mu, \qquad C_g' := C_g/0.19 .$$

*Proof.* Lemma 4 of h78 gives $\xi = n\xi_0 \in L^*$, $0 < |\xi| \le \Xi$, $n \le 2\Xi$, with $\|\langle\xi, g\rangle\| \le \beta_J = S/(c_fM)$, $M = \lfloor J/2\rfloor$. Lemma 6 of h78 gives, for the geodesic coordinate $\alpha''$ along the line family $F = \{\langle\xi_0, x\rangle \in \mathbb Z\}$, some $k \le K = \lceil 200|\xi_0|\rceil \le 200\Xi + 1$ with $\|k\alpha''\|_{|\xi_0|} < 2K|\xi_0|/N$, $N = \lfloor M'/n'\rfloor$, $M' = \lfloor\theta_0J\rfloor$, $n' \le n$. In the proof of Lemma 6, for $m = jn'$ the point $mg$ lies within $m\beta_J/|\xi| \le 2m\beta_J$ of a line of $F$, and its foot, translated by a lattice vector onto $F_0 = \{\langle\xi_0, x\rangle = 0\}$, sits at position $j\alpha'' \bmod |\xi_0|$ along $F_0$; since $F_0 \cap L = \mathbb Zu_0$ with $|u_0| = |\xi_0|$, the distance of that foot to $L$ is exactly $\|j\alpha''\|_{|\xi_0|}$. With $j = k$ and $k' := kn' \le (200\Xi + 1)\cdot 2\Xi =: K'$:
$$|k'g \bmod L| \le \|k\alpha''\|_{|\xi_0|} + 2k'\beta_J < \frac{2K|\xi_0|}{N} + \frac{2K'S}{c_f(J/2 - 1)} \le \frac{C_g}{J},$$
because $N \ge \theta_0J/(2\Xi) - 2$ and $|\xi_0| \le \Xi$. Finally $J \ge J_{\min} \ge 0.19/\mu$ (h78, Lemma 1). $\square$

Define, for a lattice $L$, the glue event
$$G(L) := \{g \in \mathbb R^2/L : \exists\,k' \le K' \text{ with } |k'g \bmod L| \le C_g'\mu\}, \qquad \Pr_g(G(L)) \le \sum_{k' \le K'}k'^2\,\pi(C_g'\mu)^2 =: C_G\,\mu^2$$
(the endomorphism $g \mapsto k'g$ of the torus has degree $k'^2$ and multiplies measure by $k'^2$ on the preimage of a set; the bound holds for every $L$).

## 3. Lemma G$'$: the ring inclusion

**Lemma G$'$ (proved).** On $E_J \cap \{\rho_J \le 1\}$, with $k'$ and $g_{k'}$ from Lemma G, every point of $(\tau' + L) \cap D_J$ lies in the ring $A(\rho_J, w)$ with $w = C_w\mu$, $C_w := 1.42K'/\rho_* + C_g'$. In particular the three non-collinear coset-$J$ points do.

*Proof.* $k' \le K' \le J/2$ for $\mu \le \mu_0$ ($J \ge 0.19/\mu$). By (0.1) with $m = k'$ and the representative $g_{k'}$: $|P - g_{k'}| \ge \rho_{J-k'}$ for every $P \in \tau' + L$, so $|P| \ge \rho_{J-k'} - |g_{k'}| \ge \rho_J - 1.42k'\mu/\rho_J - C_g'\mu \ge \rho_J - C_w\mu$ (h78, Lemma 3). With $|P| < \rho_J$ this is $P \in A(\rho_J, C_w\mu)$. $\square$

## 4. Proof of Theorem R

Fix $L$ with $\ell_1 > 1/2$ (otherwise no compact-regime facet, h78 Lemma 1). For each $J$ the variables $\tau' = \tau + Jg$, $g$, $\varphi$ are independent and uniform given $L$. By Lemmas G and G$'$,
$$E_J \cap \{\rho_J \le 1\} \subset \{g \in G(L)\} \cap R_J, \qquad R_J := \{\rho_J \le 1\} \cap \{(\tau' + L) \cap A(\rho_J, C_w\mu) \text{ holds three non-collinear points}\},$$
where $G(L)$ depends on $g$ only and $R_J$ on $(\tau', \varphi)$ only. Hence
$$\Pr(E_J \cap \{\rho_J \le 1\} \mid L) \le \Pr_g(G(L))\cdot\Pr_{\tau', \varphi}(R_J \mid L) \le C_G\mu^2\;\mathbb E_\varphi\Pr_{\tau'}\bigl(\text{ring}(\rho_J(\varphi), C_w\mu) \mid L\bigr).$$
The events $E_J$ are disjoint; $\rho_J \le 1$ together with $\rho_J \ge \rho_*$ confines $J$ to at most $(1 - \rho_*^2)/(2\mu) + 1 \le 0.31/\mu + 1$ values. Averaging over $L$ and applying Lemma R for each fixed value of $\rho = \rho_J(\varphi) \in [\rho_*, 1]$ (Lemma R is uniform in $\rho$ on that range):
$$\Pr\Bigl(\bigcup_{J: \rho_J \le 1}E_J\Bigr) \le \Bigl(\frac{0.31}{\mu} + 1\Bigr)\,C_G\mu^2\,\sup_{\rho \in [\rho_*, 1]}\mathbb E_L\Pr_\tau\bigl(\text{ring}(\rho, C_w\mu)\bigr) \le \Bigl(\frac{0.31}{\mu} + 1\Bigr)C_G\,C_R\,C_w^3\,\mu^5 \le C_A'\mu^4 .$$
The thin regime is h78's Proposition B: $\le C_B\mu^3$. $\square$

**Exponent accounting.** The compact-regime factors are: glue $\mu^2$ (two Diophantine conditions on $g$, Lemmas 4–6 of h78, equivalently "$g$ within $C\mu$ of a torsion point of bounded order", Lemma G), ring $\mu^3$ (Lemma R with $w \asymp \mu$), and a factor $\mu^{-1}$ from the number of admissible first indices $J$ (the rings $A(\rho_J, C_w\mu)$ for consecutive $J$ overlap, so the sum over $J$ is a genuine loss, not an artefact): $\mu^{2 + 3 - 1} = \mu^4$. The brief's heuristic "$\mu^2 \times \mu^3 = \mu^5$" forgot the sum over $J$; the data say $\mu^4$ for the compact regime (Section 5), so Theorem R's compact bound is sharp in the exponent.

**Why the thin regime stays at $\mu^3$.** In h78's Proposition B the translation window for the line $\Lambda_1$ ("chord $> \ell_1$ at $m = 0$, $\le \ell_1$ at $m = 1$") pins $\theta_0$ to a window of length $O(\mu)$ *for each $J$*, and for $\rho_J > 1$ the admissible $J$ range over an interval of length $\ell_1^2/(8\mu) + 2$ (pinned spacing $s = 1/\ell_1$, Lemma 7 of h78); the windows for different $J$ are disjoint and tile a set of measure $O(\ell_1^2)$, so the union over $J$ costs a full power and no ring factor is available (the two coset lines are already pinned by the glue). The data (Section 5) show the thin-regime share of facets *growing* as $\mu$ decreases ($0.11, 0.18, 0.21, 0.23$ at $\mu = 0.1, 0.05, 0.03, 0.02$), consistent with a thin exponent below the compact one, and its measured exponent over $\mu \in [0.02, 0.1]$ is $3.2$–$3.9$ with large errors: whether the thin regime is $\mu^3$ (Proposition B sharp) or $\mu^4$ is not decided by the data; the sampling cost of deciding it is about $2\cdot10^8$ samples at $\mu = 0.02$ (outside this budget). Consequence for the record: **the "$16\mu^4$ law" of sections 106 and 118 is the compact-regime law; the overall small-$\mu$ behaviour is a thin-regime term of exponent between 3 and 4 plus $16\mu^4$**, and the proved overall bound is $\mu^3$.

## 5. Numerics (files `ring.py` (h78's, unchanged), `ring_out.txt`, `levelset.py`, `levelset_out.json`, `facets_ring.py`, `f01.json`, `f005.json`, `f003.json`, `f003b.json`, `f002.json`, `PREDICTION.txt`, `REGISTERED.sha256`)

**(a) Lemma R.** $2^{20}$ scrambled-Sobol Haar lattices per $\rho$ (after dropping $y \ge 64$: $1032932$), ring of width $w$ centred at radius $\rho$, three non-collinear points required:

| $\rho$ | $P(0.2)$ | $P(0.1)$ | $P(0.05)$ | $P(0.025)$ | $P(0.0125)$ | fitted exponent |
|---|---|---|---|---|---|---|
| 0.62 | $1.43\cdot10^{-2}$ | $1.75\cdot10^{-3}$ | $2.14\cdot10^{-4}$ | $2.6\cdot10^{-5}$ | $1.9\cdot10^{-6}$ (2 hits) | 3.18 |
| 0.65 | $2.37\cdot10^{-2}$ | $3.63\cdot10^{-3}$ | $4.62\cdot10^{-4}$ | $6.0\cdot10^{-5}$ | $7.7\cdot10^{-6}$ (8) | 2.91 |
| 0.70 | $2.59\cdot10^{-2}$ | $3.71\cdot10^{-3}$ | $5.12\cdot10^{-4}$ | $6.9\cdot10^{-5}$ | $5.8\cdot10^{-6}$ (6) | 3.00 |
| 0.80 | $3.59\cdot10^{-2}$ | $5.06\cdot10^{-3}$ | $6.49\cdot10^{-4}$ | $7.7\cdot10^{-5}$ | $1.36\cdot10^{-5}$ (14) | 2.88 |

Exponent $3$ at every radius, as Lemma R predicts. Level-set factor (R5): $\mathrm{Leb}\{|R - \rho| \le \varepsilon\}/\varepsilon$ converges as $\varepsilon \downarrow 0$ to $10.2, 21.8, 25.2, 25.2$ at $\rho = 0.6204, 0.65, 0.70, 0.80$, and the Haar-weighted version to $13.5, 27.1, 27.3$; at the Morse point the limit $10.2$ agrees with the Hessian $\rho_*I$ ($\pi\cdot 2\varepsilon/\rho_*\cdot$ both sides $= 4\pi\varepsilon/\rho_*$ restricted to $R \ge \rho_*$, i.e. $2\pi\varepsilon/\rho_* = 10.13\varepsilon$).

**(b) Facets.** h58's sampler, unchanged; per facet: $J$, $\rho_J$, $\ell_1$, all coset-$J$ points in $D_J$, the realised ring width $w_{\rm real} := \rho_J - \min|P_i|$, the reduced $|kg \bmod L|$ for $k \le 10$, and the predicted width $w_{\rm pred} := \min_{k \le \min(10, J/2)}(\rho_J - \rho_{J-k} + |g_k|)$ with its minimiser $k_{\rm best}$:

| $\mu$ | samples | facets | $P$ | compact $P$ | thin $P$ | thin share | $w_{\rm real}/\mu$ med / 90 % / max | $w_{\rm pred}/\mu$ med / max | $w_{\rm real} \le w_{\rm pred}$ | $k_{\rm best} = 1$ | $|g_{k_{\rm best}}|/\mu$ med |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.10 | $1.05\cdot10^6$ | 1493 | $1.42\cdot10^{-3}$ | $1.27\cdot10^{-3}$ | $1.58\cdot10^{-4}$ | 0.111 | 1.12 / 1.89 / 3.53 | 2.83 / 7.15 | 100 % | 98 % | 1.42 |
| 0.05 | $4.19\cdot10^6$ | 410 | $9.78\cdot10^{-5}$ | $8.06\cdot10^{-5}$ | $1.72\cdot10^{-5}$ | 0.176 | 1.07 / 1.88 / 3.73 | 2.88 / 7.36 | 100 % | 93 % | 1.47 |
| 0.03 | $1.68\cdot10^7$ | 237 | $1.41\cdot10^{-5}$ | $1.12\cdot10^{-5}$ | $2.92\cdot10^{-6}$ | 0.207 | 1.11 / 2.2 / 3.5 | 2.8 / 7.2 | 100 % | 92 % | 1.44 |
| 0.02 | $1.68\cdot10^7$ | 43 | $2.56\cdot10^{-6}$ | $1.97\cdot10^{-6}$ | $6.0\cdot10^{-7}$ | 0.233 | 1.14 / 2.06 / 2.32 | 2.67 / 5.76 | 100 % | 95 % | 1.26 |

Local exponents: compact $3.97$ ($0.1 \to 0.05$), $3.87$ ($0.05 \to 0.03$), $4.29 \pm 0.4$ ($0.03 \to 0.02$); thin $3.2$, $3.15$, $3.9 \pm 0.9$. The ring inclusion of Lemma G$'$ holds in every one of the 2183 facets ($w_{\rm real} \le w_{\rm pred}$), the realised width is $\approx 1.1\mu$ (the ring factor acts at width $O(\mu)$ as the proof says), and the torsion order is $1$ in $92$–$98$ % of facets with $|g| \approx 1.4\mu$ (Lemma G).

**Registered clauses** (`PREDICTION.txt`, sha `b6bf36f2…`, 18:41:18 UTC, before the $\mu = 0.02$ run was read; the first $2^{24}$ attempts died on memory and were rerun at $2^{22}$ per rep, noted in the file): (1) thin share at $0.02$ in $[0.25, 0.45]$: $0.233$ ($10/43$), **fail** by $0.017$ (one facet); (2) $P(0.02) \in [2.0, 4.0]\cdot10^{-6}$: $2.56\cdot10^{-6}$, pass; (3) compact exponent $0.03 \to 0.02$ in $[3.5, 4.5]$: $4.29$, pass; (4) thin exponent in $[2.5, 3.7]$: $3.9 \pm 0.9$, **fail** as a point value, inside the error; (5) ring inclusion in every facet and median $w_{\rm real}/\mu \in [0.8, 1.5]$: $100$ %, $1.14$, pass. $3$ of $5$; the two failures are the thin-regime statistics with $10$ facets.

## 6. What the manuscript should say

Replace "$P_{\rm facet} \approx 16\mu^4$ computed, the ring factor $w^3$ not proved" by: "In the compact regime ($\rho_J \le 1$) $P \le C\mu^4$ is proved ([gapH93/PROOF.md]: the glue is within $C\mu$ of a torsion point of bounded order, the three points then lie in a ring of width $O(\mu)$, and three coset points in a ring of width $w$ have probability $\le C_Rw^3$ by a circumcentre argument and the Morse structure of the circumradius on the modular surface); the measured compact-regime exponent is $4.0$. The thin regime ($\ell_1 \le 0.53$) is bounded by $C\mu^3$ (Proposition B) and its measured exponent lies between $3$ and $4$; its share of facets grows from $11$ % at $\mu = 0.1$ to $23$ % at $\mu = 0.02$, so the overall small-$\mu$ law is not a pure $16\mu^4$. For $J < \infty$ only $a > 3/2$ is needed."


*Note (main session, 22:50 UTC; referee h104):* in the level-set table the value at $\rho = 0.80$ is $34.7$, not $25.2$.
