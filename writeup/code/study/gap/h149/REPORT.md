# Referee of h145 (the vertex-law constant as a lattice-space integral), fork h149, loops 953–956, 26 Dec 2026, 03:50 UTC

Object: `writeup/code/study/gap/h145/PROOF.md` (GAP_25DEC.md section 182). Own code: `ref_cf.py` (Lemma CF, exact rationals), `ref_ie.py` (elementary claims of the inclusion–exclusion), `ref_haar.py` (Haar Monte Carlo of $F$ on the fundamental domain), `ref_direct.py` (brute-force value of $\gamma^{-1/3}\int_0^1 m$ without Lemma CF). Outputs `ref_cf.json`, `ref_ie.json`, `ref_haar.json`, `ref_direct.json`.

## 1. Lemma CF: holds (proved; Lagrange's theorem recalled)

Argument of h145: if $1 \le k < k_0$ had $\|k\beta\| \le \|k_0\beta\|$ then $k^2\gamma + \|k\beta\| < k_0^2\gamma + \|k_0\beta\|$, against minimality. So $\|k\beta\| > \|k_0\beta\|$ for all $k < k_0$: $k_0$ is a best approximation of the second kind in Khinchin's sense ($|q\beta - p| < |q'\beta - p'|$ for all $0 < q' < q$), and every best approximation of the second kind is a convergent denominator (Khinchin, *Continued Fractions*, Theorem 16; Lagrange). Only this direction is used, so the exception of the converse (the zeroth convergent when $\{\beta\} > 1/2$) is immaterial. Correct. Semiconvergents are not record lows of $\|k\beta\|$ (they are best approximations of the first kind only), so they never arise.

Check (`ref_cf.py`, exact `Fraction` arithmetic, $\beta$ random with denominator $2^{53}$, brute force over $k \le 4K_D$ with $K_D = \lfloor(3/2)^{1/3}\gamma^{-1/3}\rfloor + 2$, convergents by the Euclidean algorithm):

| $\gamma$ | sections | ties | $k_0$ not a record low | $k_0$ not a convergent | $k_0^3\gamma > 3/2$ |
|---|---|---|---|---|---|
| $10^{-4}$ | $20\,000$ | $0$ | $0$ | $0$ | $0$ |
| $10^{-6}$ | $20\,000$ | $0$ | $0$ | $0$ | $0$ |

## 2. Lattice-space representation and equidistribution: holds (proved modulo the recalled theorem)

Matrix: $(k, n)\begin{pmatrix}1 & -\beta\\0 & 1\end{pmatrix}\begin{pmatrix}\gamma^{1/3} & 0\\0 & \gamma^{-1/3}\end{pmatrix} = (k\gamma^{1/3}, (n - k\beta)\gamma^{-1/3})$, determinant $1$ (`ref_ie.py`: image and determinant checked). The point $k = 0$ gives $|w| \ge \gamma^{-1/3}$, never the minimum once $\gamma^{-1/3} > (3/2)^{2/3}$, and $k < 0$ is the mirror image, so $\gamma^{-1/3}m(\beta) = F(L_{\beta,\gamma})$ exactly (for $m$ without cutoff; with the cutoff $W$ the two agree once $W \ge (3/2)^{1/3}\gamma^{-1/3}$ by Lemma D, h147). $F$ is continuous on the space of lattices (locally the minimum of finitely many continuous functions, since $u^2 + |w| \to \infty$) and $0 < F \le (3/2)^{2/3}$ (Minkowski, body of area $\tfrac83t^{3/2} = 4$).

Horocycle: with the rows as complex numbers, $\tau = \omega_1/\omega_2 = -\beta - i\gamma^{2/3}$, i.e. the lattice is the point $-\beta + i\gamma^{2/3}$ of the upper half plane up to orientation (`ref_ie.py`: $\mathrm{Im}\,\tau = \gamma^{2/3}$ to machine precision). As $\beta$ runs over $[0, 1)$ this is the closed horocycle at height $y = \gamma^{2/3}$, of length $1/y = \gamma^{-2/3} \to \infty$: the expanding direction is $y \to 0$ (long closed horocycles), the classical setting of Sarnak (1981, *Comm. Pure Appl. Math.* 34) and Zagier (1981, Eisenstein series and the Riemann zeta function; rate $y^{1/2}$ for smooth test functions, $y^{3/4 - \varepsilon}$ under RH), also Dani–Smillie for the general statement. The theorem gives $\int_0^1 f(L_\beta)\,d\beta \to \int_X f\,d\mu$ for $f \in C_c(X)$; since the measures are probability measures and the limit is a probability measure, there is no escape of mass, and the convergence extends to bounded continuous $f$ (weak convergence of probability measures). $F$ is bounded and continuous, so the step is correct. The limit $C$ exists and equals $\int_X F\,d\mu$. Verdict: holds, modulo the recalled theorem (a classical theorem, not a conjecture). One could also quote Marklof–Strömbergsson or the Farey-fraction form (Boca–Cobeli–Zaharescu), but the horocycle statement is the cleanest and exactly what is used.

## 3. Inclusion–exclusion for $P(F > t)$: holds (proved; Siegel and the basis mean value recalled)

Checked line by line.

- $F(L) > t$ iff $L \cap B_t = \{0\}$; only primitive points matter: correct.
- $A(t) = \tfrac83t^{3/2}$: $2\int_{-\sqrt t}^{\sqrt t}(t - u^2)\,du$; Monte Carlo at $t = 0.7$ gives $1.5632$ against $1.5618$ (`ref_ie.py`).
- For $A < 4$ any two independent primitive points $v, w \in B_t$ form a basis: $\mathrm{conv}\{\pm v, \pm w\} \subset B_t$ has area $2|\det(v, w)|$ and $\det$ is an integer, so $|\det| = 1$. Every primitive point is then $\pm v, \pm w, \pm(v \pm w)$ (if $x = av + bw \in B_t$ is independent of $v$ and of $w$ both $|a|$ and $|b|$ are $1$). If both $v + w$ and $v - w$ were in $B_t$, the hull of the eight points is, in the basis $v, w$, the square $[-1, 1]^2$ of area $4|\det| = 4$: excluded for $A < 4$. So $N \le 3$ and any two of the $N$ pairs form a basis. Correct, and this is what PROOF.md uses.
- Algebra $P(N = 0) = 1 - \mathbb EN + \mathbb EN_2 - \mathbb EN_3$ with $N_2 = \binom N2$, $N_3 = \binom N3$: checked on random $(p_0, \dots, p_3)$.
- Siegel: $\mathbb E\#\{\text{primitive } v \in K\} = \mathrm{area}(K)/\zeta(2)$, pairs $\pm v$ give $A/(2\zeta(2)) = 3A/\pi^2$: correct. Basis mean value with the measure $\delta(\det - 1)\,dv\,dw$ normalised so that the covolume is $\zeta(2)$: the consistency check in PROOF.md (summing over a fundamental interval of $w$ along the line $\det(v, w) = 1$ recovers Siegel's primitive formula) is correct, since $\delta(\det(v, w) - 1)\,dw = d\ell/|v|$ and the fundamental interval has length $|v|$.
- Counting: ordered positively oriented bases per unordered pair of pairs $= 4$, per triple $= 12$ (brute force in `ref_ie.py`); for an ordered basis exactly one of $v + w$, $v - w$ can lie in $B_t$ when $A < 4$. So $\mathbb EN_2 = J_2/(4\zeta(2)) = 3J_2/(2\pi^2)$, $\mathbb EN_3 = J_3/(12\zeta(2)) = J_3/(2\pi^2)$: correct.
- Scaling: $B_t = \mathrm{diag}(t^{1/2}, t)B_1$, $\det D = t^{3/2}$, $dv\,dw = t^3dv'dw'$, $\delta(t^{3/2}\det' - 1) = t^{-3/2}\delta(\det' - t^{-3/2})$, so $J_i(t) = t^{3/2}G_i(t^{-3/2})$: correct.
- Vanishing for $t < 1$: for $v = (a, y_1)$, $w = (b, y_2) \in B_1$, $|\det| \le |a|(1 - b^2) + |b|(1 - a^2) = (|a| + |b|)(1 - |a||b|)$, whose maximum on $[0, 1]^2$ is $1$ (at $(1, 0)$; grid maximum $1.0000$, random search $0.9958$); on $B_t \times B_t$ the maximum is $t^{3/2} < 1$, so no basis fits and $\mathbb EN_2 = \mathbb EN_3 = 0$. Correct.
- Head integral $\int_0^1(1 - 8t^{3/2}/\pi^2)\,dt = 1 - 16/(5\pi^2) = 0.6757722$: correct ($8/\pi^2 \cdot 2/5 = 0.3242278$).
- $C = \int_0^TP(F > t)\,dt$ with $T = (3/2)^{2/3}$ and $A(T) = 4$, so $N \le 3$ on the whole range: correct.

I did not recompute $G_2$, $G_3$; instead the Haar Monte Carlo checks the tail integral $\int_1^TP(F > t)\,dt = \mathbb E\max(F - 1, 0)$ directly (section 4).

## 4. Numerics (own code)

| quantity | value | reference | pull |
|---|---|---|---|
| $\int_XF\,d\mu$, Haar MC, $2\cdot10^5$ lattices (fundamental domain $dx\,dy/y^2$, rotation uniform, exact enumeration of the box $\lvert u\rvert \le \sqrt T$, $\lvert w\rvert \le T$) | $0.69340 \pm 0.00068$ | $c' = 0.6925431$ | $+1.3\sigma$ |
| $P(F > 1)$, same samples | $0.19038 \pm 0.00088$ | $1 - 8/\pi^2 = 0.18943$ | $+1.1\sigma$ |
| $\int_1^TP(F > t)\,dt = \mathbb E\max(F - 1, 0)$ | $0.01695 \pm 0.00010$ | h145 quadrature $0.0167738$ | $+1.8\sigma$ |
| $\max F$ observed | $1.25911$ | Minkowski $1.31037$; h145 observed $1.2591$ | |
| $\gamma^{-1/3}\int_0^1m$, $\gamma = 10^{-9}$, $4\cdot10^5$ random $\beta$, brute force $k \le 4584$ | $0.69255 \pm 0.00048$ | $c'$ | $+0.0\sigma$ |
| same, $\gamma = 10^{-12}$, $2\cdot10^5$, $k \le 45\,796$ | $0.69283 \pm 0.00068$ | $c'$ | $+0.4\sigma$ |
| $\max k_0^3\gamma$ in the two runs | $1.291$, $1.284$ | Lemma D $3/2$; h139 sharp $4/3 = 1.333$ | |
| $k_0 > K_D$ | never | | |

All within two standard errors of $c'$ and of h145's quadrature. The observed $\max F = 1.25911$ (same value in h145's independent sampler) suggests the supremum of $F$ is attained at a specific lattice near $2^{1/3} = 1.2599$; not pursued, outside the brief.

## 5. The identity step (section 4 of PROOF.md): a derivation within the local model, not an independent proof

What it does: the vertex probability $\rho(\gamma) = P(0 \text{ is a vertex})$ of the parabola model of h133 is decomposed by the direction $d = (q, p)$ of the right edge at $0$; each direction has the manuscript's depth parameter $\lambda_d = \kappa t^3 = 2\gamma(1 + p^2/q^2)^{-3/2}(q^2 + p^2)^{3/2} = 2\gamma q^3$ (exact: the curvature of $y = \gamma x^2$ at slope $p/q$ is $2\gamma(1 + p^2/q^2)^{-3/2}$); the directions tangent in $[x, x + dx]$ at fixed $q$ are the primitive $(q, p)$ with $p$ in an interval of length $2\gamma q\,dx$, of density $1/\zeta(2)$; the edge probability of a direction is taken to be $P_{\rm edge}(2\gamma q^3)$; the sum over $q$ is a Riemann sum for $\tfrac{6}{\pi^2}\cdot\tfrac13(2\gamma)^{1/3}\int_0^\infty\lambda^{-1/3}P_{\rm edge}\,d\lambda = 2^{4/3}I\gamma^{1/3}/\pi^2$ (Jacobian checked: $\lambda = 2\gamma q^3$, $2\gamma q\,dq = \tfrac13(2\gamma)^{1/3}\lambda^{-1/3}d\lambda$; convergence by $P_{\rm edge} \le \min(1, 4/\lambda)$, Lemma 0 of the vertex manuscript).

Definition of $I$ in VERTEX_THEOREMS_25DEC.md: $E(\lambda, s; \varphi, \theta_0) = 1$ iff the first non-empty lattice line with normal $v$ inside the curve carries at least two lattice points, $P^{(s)}(\lambda) = \int E\,d\varphi\,d\theta_0$, $P_{\rm edge}(\lambda) = \int_0^1P^{(s)}\,ds$, $I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}\,d\lambda = 2.712521697793$, $C_v = 2I/\pi^2$, and in the hyperbola band $c' = 2^{1/3}C_v = 2^{4/3}I/\pi^2 = 0.6925430942$ (conventions as PROOF.md states them; verified).

Assessment. (i) $P_{\rm edge}$ is the $s$-average of the edge probability; for one fixed direction $(q, p)$ the phase $s_v = \{N_v/t^2\}$ is deterministic, so writing $P_{\rm edge}(2\gamma q^3)$ per direction silently averages over $s$ along the $p$-window. In the vertex manuscript that average is justified by Lemma 5/5B (equidistribution of $s_v$ over the directions of a cell, with the Weil–Estermann bound or the elementary Lemma 5B); PROOF.md does not say so. (ii) The identification of the manuscript's phases $(\varphi, \theta_0)$ for the parabola model with the uniform $(\alpha, \beta)$ of h133 is asserted ("by construction"), not derived; PROOF.md says as much ("I did not re-derive $E$ from the parabola"). (iii) The Riemann-sum limit in $q$ is fine given (i). So section 4 is a **derivation within the local model with two recalled steps from the vertex manuscript**, and it is right to label the identity $c' = C$ "proved within the model, confirmed numerically"; it is not an independent analytic proof of $2^{4/3}I/\pi^2 = \int_XF\,d\mu$. The integral does reduce exactly (Jacobian and constants are right), the content is in (i)–(ii).

A cleaner route to a theorem, for the record: the vertex manuscript's Theorem 1 (vertex count $\sim C_v\Omega(K)r^{2/3}$ on average over real dilations, "proved modulo routine assembly", with its local version over arcs $\Sigma_i$) applied to a parabola arc, together with h133's exactness $L_x = \Phi(\alpha_x, \beta'_x; \gamma_x)$ and the equidistribution of the phases over a block (Theorem K's input), gives $\sum_x\rho(\gamma_x) \sim c'\sum_x\gamma_x^{1/3}$ on blocks, hence $\lim\gamma^{-1/3}\rho(\gamma) = c'$ by the monotone structure of $\rho$ in $\gamma$ ($\rho$ is continuous in $\gamma$, Theorem 1 of h139). That would make $c' = C$ a theorem modulo the vertex manuscript's Theorem 1, without touching $P_{\rm edge}$ at all. Not done here.

## 6. Labels and what is short of "proved"

| statement | h145 label | referee |
|---|---|---|
| Lemma CF | proved (Lagrange recalled) | holds; $40\,000/40\,000$ exact |
| $\gamma^{-1/3}m(\beta) = F(L_{\beta,\gamma})$, $L$ unimodular, horocycle at height $\gamma^{2/3}$ | proved | holds (matrix, height and length checked) |
| $C = \int_XF\,d\mu$ | proved modulo equidistribution of expanding closed horocycles | holds; the extension from $C_c$ to bounded continuous $F$ is standard (no escape of mass) |
| $P(F > t) = 1 - 3A/\pi^2 + \mathbb EN_2 - \mathbb EN_3$, $A < 4$ | proved (Siegel, basis mean value recalled) | holds; every elementary step rechecked, including $N \le 3$, the $4$ and $12$, the scaling and the vanishing below $t = 1$ |
| $C = 0.692547 \pm 0.000005$ | computed | consistent: own tail integral $0.01695 \pm 0.00010$ against $0.0167738$; own Haar mean $0.69340 \pm 0.00068$; own direct integral $0.69255 \pm 0.00048$ |
| $c' = C$ | proved within the model | **derived within the model** (two recalled steps: the $s$-average over the $p$-window, Lemma 5/5B of the vertex manuscript; the phase identification $(\varphi, \theta_0) \leftrightarrow (\alpha, \beta)$), confirmed to five decimals; suggest the label "derived within the local model, confirmed numerically to $5$ decimals" |

Needed for "proved" of $c' = C$: either (a) the route of section 5 through the vertex manuscript's Theorem 1 on a parabola arc, or (b) an explicit derivation of $E(\lambda, s; \varphi, \theta_0)$ from the parabola model with the $(\alpha, \beta)$ phases and the $s$-equidistribution over the $p$-window stated as a lemma (Lemma 5B gives it without Weil). Needed for more digits of $C$: split the $[1, T]$ quadrature at the onset of $E_3$ and integrate the inner one-dimensional overlaps exactly (noted by h145, not done).

Nothing in h145 is wrong; the only correction is the label of the final identity (derived within the model, not proved within it) and the missing mention of the $s$-averaging lemma.
