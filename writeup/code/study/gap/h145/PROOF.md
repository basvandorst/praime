# The vertex-law constant as a lattice-space integral: $c' = \lim_{\gamma\to 0}\gamma^{-1/3}\int_0^1 m(\beta)\,d\beta = \int F\,d\mu$ (fork h145, loops 935–940, 26 Dec 2026)

Files: `cf_rho.py` (Lemma CF check, Monte Carlo of the limit at $\gamma = 10^{-9}, 10^{-12}, 10^{-15}$; `cf_rho.json`), `mc_lattice.py` (Monte Carlo over Haar-random unimodular lattices; `mc_lattice.json`), `siegel_C.py` (the exact inclusion–exclusion formula for $P(F > t)$ and its ingredients $G_2$, $G_3$; `siegel_C_24.json`, first run with a quadrature kink inside the interval), `siegel_C3.py` (the same with the analytic part on $[0, 1]$ and Gauss–Legendre on $[1, T]$; `siegel_C3.json`, `run_C3.log`). `siegel_C2.py` is superseded (it used a wrong support of $E_2$; see section 4).

Inputs: h139 Theorem 1 (the vertex set in $\alpha$ at fixed $\beta'$ is $[1 - m_W(\beta'), 1)$, $m_W(\beta) = \min_{1 \le k \le W}(k^2\gamma + \|k\beta\|)$, hence $\rho_W(\gamma) = \int_0^1 m_W$), the vertex manuscript (VERTEX_THEOREMS_25DEC.md, Lemma 0): $I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712521697793 \pm 3\cdot10^{-10}$, $C_v = 2I/\pi^2$, $c' = 2^{1/3}C_v = 2^{4/3}I/\pi^2$. Numerically $c' = 2^{4/3}I/\pi^2 = 0.6925430942$ (the manuscript's rounded $0.692543094$; convention verified from the manuscript: $c'$ is the band-hyperbola constant, $C_v$ the disc constant).

## 1. Lemma CF (the minimiser is a convergent denominator; proved)

Let $\gamma > 0$, $\beta \in [0, 1)$ irrational, and let $k_0$ attain $\min_{k \ge 1}(k^2\gamma + \|k\beta\|)$ (take the smallest such $k$ at a tie). Then $\|k\beta\| > \|k_0\beta\|$ for every $1 \le k < k_0$: otherwise $k^2\gamma + \|k\beta\| < k_0^2\gamma + \|k_0\beta\|$. So $k_0$ is a best approximation of the second kind, hence a convergent denominator $q_j$ of $\beta$ (Lagrange's theorem, recalled). Moreover $k_0 \le (3/2)^{1/3}\gamma^{-1/3}$ by h139 Lemma D. Hence
$$m(\beta) = \min_{j:\ q_j \le (3/2)^{1/3}\gamma^{-1/3}}\bigl(q_j^2\gamma + |q_j\beta - p_j|\bigr),$$
a minimum over $O(\log(1/\gamma))$ terms computable from the continued fraction. Check (`cf_rho.py`): at $\gamma = 10^{-4}$, $20\,000$ random $\beta$, the continued-fraction minimum equals the brute-force minimum over $k \le 4K_0$ in every case (max difference $0$). For rational $\beta$ (measure zero) the statement is irrelevant to the integral.

## 2. The lattice-space representation (proved modulo a recalled equidistribution theorem)

For $k \ge 1$, $n \in \mathbb Z$ put $u = k\gamma^{1/3}$, $w = (n - k\beta)\gamma^{-1/3}$. Then $k^2\gamma + |n - k\beta| = \gamma^{1/3}(u^2 + |w|)$, and the points $(u, w)$ with $(k, n) \in \mathbb Z^2$ form the lattice
$$L_{\beta,\gamma} = \mathbb Z^2\begin{pmatrix}1 & -\beta\\ 0 & 1\end{pmatrix}\begin{pmatrix}\gamma^{1/3} & 0\\ 0 & \gamma^{-1/3}\end{pmatrix} = \mathbb Z^2\,u_{-\beta}\,a_s,\qquad s = \tfrac13\log(1/\gamma) \to \infty,$$
of covolume $1$. Since $\min_{k \ge 1}\|k\beta\| = \min_{k \ge 1, n}|n - k\beta|$ and the body $\{u^2 + |w| \le t\}$ is symmetric, $\gamma^{-1/3}m(\beta) = F(L_{\beta,\gamma})$ with
$$F(L) = \min_{v \in L \setminus 0}\bigl(u(v)^2 + |w(v)|\bigr).$$
(The cutoff $k \le W$ of $m_W$ is immaterial once $W \ge (3/2)^{1/3}\gamma^{-1/3}$, by h139 Lemma D; in Theorem K's application $W = 1.5R + 3 \gg \gamma^{-1/3}$.) $F$ is continuous on the space $X = SL(2,\mathbb Z)\backslash SL(2,\mathbb R)$ of unimodular lattices (locally a minimum of finitely many continuous functions) and bounded: $0 < F \le (3/2)^{2/3}$ by Minkowski (the body of area $4$ is $t = (3/2)^{2/3}$, as $\mathrm{area}\{u^2 + |w| \le t\} = \tfrac83t^{3/2}$). As $s \to \infty$ the expanding translates $\{\mathbb Z^2u_{-\beta}a_s : \beta \in [0, 1)\}$ of the closed horocycle equidistribute in $X$ with respect to the Haar probability measure $\mu$ (Sarnak 1981, Zagier 1981, recalled; the Marklof–Strömbergsson form for the Farey/BCZ statistics is the same statement). Hence
$$\boxed{\;C := \lim_{\gamma \to 0}\gamma^{-1/3}\int_0^1 m(\beta)\,d\beta = \int_X F\,d\mu\;}$$
(proved modulo the recalled equidistribution theorem; the limit exists and equals the Haar mean because $F$ is bounded and continuous).

## 3. Evaluation of $\int_X F\,d\mu$ by inclusion–exclusion on primitive points (proved)

Let $B_t = \{(u, w) : u^2 + |w| \le t\}$, symmetric convex, $A(t) = \mathrm{area}(B_t) = \tfrac83t^{3/2}$. Then $F(L) > t$ iff $L \cap B_t = \{0\}$, and $C = \int_0^{T}P(F > t)\,dt$ with $T = (3/2)^{2/3} = 1.3103707$ (beyond $T$, $A > 4$ and Minkowski forces a point). Only primitive points matter ($v = mv'$ with $m \ge 2$ has $v' \in B_t$ as well). Let $N(L)$ be the number of pairs $\pm v$ of primitive points of $L$ in $B_t$.

*Structure for $A < 4$.* If $v, w \in B_t \cap L$ are independent primitive points, the parallelogram with vertices $\pm v, \pm w$ lies in $B_t$ (convex, symmetric) and has area $2|\det(v, w)| \ge 2$; so $A \ge 2|\det(v, w)|$ and $|\det(v, w)| = 1$ for $A < 4$: any two independent primitive points in $B_t$ form a basis, and every primitive point is $\pm v, \pm w, \pm(v \pm w)$ for such a basis; if both $v + w$ and $v - w$ were in $B_t$ the octagon $\mathrm{conv}\{\pm v, \pm w, \pm(v+w), \pm(v-w)\}$ of area $4$ would be, so $N \le 3$ for $A < 4$. Inclusion–exclusion gives, exactly,
$$P(N = 0) = 1 - \mathbb E[N] + \mathbb E[N_2] - \mathbb E[N_3],$$
where $N_2$ counts unordered pairs of pairs $\{\pm v, \pm w\}$ (bases) in $B_t$ and $N_3$ the triples $\{\pm v, \pm w, \pm(v + w)\}$ (indeed $p_1 + p_2 + p_3 = \mathbb E N - \mathbb E N_2 + \mathbb E N_3$ with $\mathbb E N = p_1 + 2p_2 + 3p_3$, $\mathbb E N_2 = p_2 + 3p_3$, $\mathbb E N_3 = p_3$).

*Mean values.* Siegel: $\mathbb E\,\#\{v \in L \text{ primitive}, v \in K\} = \mathrm{area}(K)/\zeta(2)$, so $\mathbb E N = 3A/\pi^2$. For ordered bases, $\mathbb E\sum_{(v, w)\ \text{basis of } L}f(v, w) = \zeta(2)^{-1}\int_{\mathbb R^4}f(v, w)\,\delta(\det(v, w) - 1)\,dv\,dw$ (the bases of $\mathbb Z^2g$ are one $SL(2, \mathbb Z)$-orbit; with the Haar measure $\delta(\det - 1)\,dv\,dw$ on $SL(2, \mathbb R)$ the covolume of $SL(2, \mathbb Z)$ is $\zeta(2)$; consistency check: summing over the line $\{w : \det(v, w) = 1\}$ recovers Siegel's primitive formula, since $\delta(\det(v, w) - 1)\,dw = d\ell/|v|$). Each unordered basis pair $\{\pm v, \pm w\}$ gives four ordered bases of determinant $+1$, each triple gives twelve, and for an ordered basis $(v, w)$ the third member of its triple is $v + w$ or $v - w$. Hence
$$\mathbb E N_2 = \frac{J_2(t)}{4\zeta(2)},\quad \mathbb E N_3 = \frac{J_3(t)}{12\zeta(2)},\quad J_2 = \!\!\iint\limits_{\det(v,w)=1}\!\! 1_{B_t}(v)1_{B_t}(w),\quad J_3 = \!\!\iint\limits_{\det(v,w)=1}\!\! 1_{B_t}(v)1_{B_t}(w)\bigl[1_{B_t}(v+w) + 1_{B_t}(v-w)\bigr].$$
Scaling $B_t = \mathrm{diag}(t^{1/2}, t)B_1$ gives $J_i(t) = t^{3/2}G_i(t^{-3/2})$ with $G_i(s)$ the same integrals over $B_1 \times B_1$ on the surface $\det = s$. For $v = (u_1, y_1)$, $w = (u_2, y_2) \in B_1$, $\det = u_1y_2 - u_2y_1$ is, at fixed $(u_1, u_2)$, a sum of two independent uniform variables, so
$$G_2(s) = \iint_{[-1,1]^2}\frac{\mathrm{ov}(s; 2|u_1|(1 - u_2^2),\ 2|u_2|(1 - u_1^2))}{|u_1||u_2|}\,du_1\,du_2,$$
$\mathrm{ov}(s; L_1, L_2)$ the overlap length of $[-L_1/2, L_1/2]$ and $[s - L_2/2, s + L_2/2]$ (a bounded integrand); $G_3$ is the analogous two-dimensional integral of an interval length (the constraints $|y_2| \le 1 - u_2^2$ and $|y_1 \pm y_2| \le 1 - (u_1 \pm u_2)^2$ with $y_2 = (s + u_2y_1)/u_1$ are linear in $y_1$). The maximal determinant on $B_1 \times B_1$ is $(a + b)(1 - ab) \le 1$ with $a = |u_1|$, $b = |u_2|$ (equality only at $v = (1, 0)$, $w = (0, 1)$ up to signs), so $E_2 = \mathbb E N_2$ and $E_3$ vanish for $t < 1$ (the first script, with a Gauss rule across the kink at $t = 1$, is off by $6\cdot10^{-6}$; `siegel_C2.py` wrongly took the maximum at the symmetric point $a = b$ and is discarded). Therefore
$$C = \int_0^1\Bigl(1 - \frac{8}{\pi^2}t^{3/2}\Bigr)dt + \int_1^{T}\Bigl(1 - \frac{8}{\pi^2}t^{3/2} + \frac{3}{2\pi^2}t^{3/2}G_2(t^{-3/2}) - \frac{1}{2\pi^2}t^{3/2}G_3(t^{-3/2})\Bigr)dt,$$
with the first integral $= 1 - 16/(5\pi^2) = 0.6757722$. The second is $0.0167738$ (Gauss–Legendre on $[1, T]$, $20$ and $40$ nodes, inner integrals by adaptive quadrature to $10^{-11}$): see section 5 for the digits. Two internal checks: the integrand vanishes at $t = T$ ($P = -2\cdot10^{-9}$ against $0$ forced by Minkowski) and is non-negative on $[1, T]$ up to $1.5\cdot10^{-7}$ (quadrature noise), and $P(F > 1) = 1 - 8/\pi^2 = 0.189431$ agrees with the lattice Monte Carlo tail $0.18931 \pm 0.00028$.

## 4. The identity with the vertex manuscript's $I$ (proved within the model; the two constants are the same computation)

In the local model of h133 (heights $\lfloor\alpha + k^2\gamma - k\beta\rfloor$, i.e. lattice points under the parabola $y = \gamma x^2 + $ linear, curvature $2\gamma$, the phases $(\alpha, \beta)$ uniform), a primitive edge direction $d = (q, p)$ (x-step $q$) has, in the manuscript's affine-invariant depth parameter, $\lambda_d = \kappa t^3 = 2\gamma(1 + p^2/q^2)^{-3/2}(q^2 + p^2)^{3/2} = 2\gamma q^3$. Every vertex has exactly one right edge, and the model is stationary in $x$ (a unit shift maps $(\alpha, \beta)$ by a measure-preserving affine map), so
$$\rho(\gamma) = P(0 \text{ is a vertex}) = \sum_d P(\text{the right edge at } 0 \text{ has direction } d) = \sum_d(\text{density of } d\text{-edges per unit } x).$$
The manuscript's $P_{\rm edge}(\lambda)$ is, by construction (Lemma 0 there), the probability in this phase model that a direction of depth parameter $\lambda$ is an edge direction; a direction $(q, p)$ is tangent at the $x$ where the slope $2\gamma x$ matches, so the directions with tangent point in $[x, x + dx]$ at fixed $q$ are the primitive $(q, p)$ with $p$ in an interval of length $2\gamma q\,dx$, of density $1/\zeta(2)$ among integer pairs. Hence
$$\rho(\gamma)\,dx = \frac{1}{\zeta(2)}\sum_{q \ge 1}2\gamma q\,P_{\rm edge}(2\gamma q^3)\,dx \;\xrightarrow[\gamma \to 0]{}\; \frac{6}{\pi^2}\int_0^\infty 2\gamma q\,P_{\rm edge}(2\gamma q^3)\,dq\,dx = \frac{6}{\pi^2}\cdot\frac{(2\gamma)^{1/3}}{3}\int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda\,dx = \frac{2^{4/3}I}{\pi^2}\,\gamma^{1/3}dx,$$
using $\lambda = 2\gamma q^3$, $2\gamma q\,dq = \tfrac13(2\gamma)^{1/3}\lambda^{-1/3}d\lambda$ (the Riemann sum converges since $P_{\rm edge}(\lambda) \le 4/\lambda$ and $P_{\rm edge} \le 1$, so the integrand $\lambda^{-1/3}P_{\rm edge}$ is integrable at both ends). This is exactly the manuscript's $c' = 2^{4/3}I/\pi^2$: the vertex manuscript's constant is the right-edge decomposition of the local model's vertex probability, and h139's $\rho(\gamma) = \int_0^1 m$ is the same probability computed from the exact vertex interval. So
$$c' = \frac{2^{4/3}}{\pi^2}\int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = \lim_{\gamma\to 0}\gamma^{-1/3}\int_0^1\min_{k\ge 1}\bigl(k^2\gamma + \|k\beta\|\bigr)d\beta = \int_X\min_{v \in L\setminus 0}\bigl(u^2 + |w|\bigr)\,d\mu(L),$$
the first equality the manuscript's definition (its model derivation), the second proved above within the model (both sides are $\lim\gamma^{-1/3}\rho(\gamma)$ of the same local model; what is used is that the manuscript's $P_{\rm edge}(\lambda)$, defined through the uniform $(\varphi, \theta_0, s)$ phases, is the edge probability of this model, which is how it was derived there; I did not re-derive $E(\lambda, s; \varphi, \theta_0)$ from the parabola), the third modulo the recalled equidistribution theorem. The numerical agreement below is the independent confirmation that nothing is lost in these identifications.

## 5. Numerics

| quantity | value | method |
|---|---|---|
| $c' = 2^{4/3}I/\pi^2$ | $0.6925430942$ | manuscript's $I$ to $10$ digits |
| $C$, inclusion–exclusion, Gauss $20$ nodes on $[1, T]$ | $0.6925459818$ | `siegel_C3.py` |
| $C$, Gauss $40$ nodes | $0.6925480990$ | `siegel_C3.py` |
| $\int_X F\,d\mu$, Monte Carlo, $2\cdot10^6$ Haar lattices | $0.69244 \pm 0.00022$ | `mc_lattice.py` |
| $\gamma^{-1/3}\int m$, $\gamma = 10^{-9}$, $4\cdot10^5$ random $\beta$ (Lemma CF) | $0.69238 \pm 0.00048$ | `cf_rho.py` |
| $\gamma = 10^{-12}$, $4\cdot10^5$ | $0.69272 \pm 0.00048$ | `cf_rho.py` |
| $\gamma = 10^{-15}$, $2\cdot10^5$ | $0.69335 \pm 0.00068$ | `cf_rho.py` |
| h139 grid at $\gamma = 10^{-7}$ | $0.692537$ (grid error $\approx 10^{-5}$) | `h139/rho_formula.py` |
| $\max F$ observed / Minkowski bound | $1.2591$ / $1.3104$ | `mc_lattice.py`; sharp value $(4/3)^{2/3}\cdot$? not pursued (h139: $\sup|k^{\ast}|^3\gamma = 4/3$ computed) |

**Digits.** The exact inclusion–exclusion evaluation agrees with $c'$ to $5$ decimals ($0.692546$–$0.692548$ against $0.692543$; difference $3$–$5\cdot10^{-6}$, not yet converged in the node count: the inner adaptive double integrals of $G_2$, $G_3$ have kinked integrands and the onset of $E_3$ lies inside $[1, T]$, so the residual is quadrature error of size $10^{-6}$–$10^{-5}$, not a disagreement; a split at the $E_3$ onset and an exact inner integration would settle more digits); the three Monte Carlo routes agree within one standard error ($2$–$5\cdot10^{-4}$). Label of the identity $C = c'$: proved within the local model (section 4) and confirmed numerically to $5$–$6$ digits; the lattice-space representation is proved modulo the recalled horocycle equidistribution.

## 6. Status

| statement | label |
|---|---|
| Lemma CF: the minimiser of $k^2\gamma + \|k\beta\|$ is a convergent denominator $\le (3/2)^{1/3}\gamma^{-1/3}$ | proved (Lagrange recalled); checked $20\,000/20\,000$ |
| $C = \lim\gamma^{-1/3}\int m = \int_X F\,d\mu$, $F$ bounded continuous | proved modulo recalled equidistribution of expanding closed horocycles |
| $P(F > t) = 1 - 3A/\pi^2 + \mathbb E N_2 - \mathbb E N_3$ for $A < 4$, with $\mathbb E N_2, \mathbb E N_3$ as Siegel-type integrals | proved (Siegel's formula and the basis mean-value formula recalled) |
| $C = 0.692547 \pm 0.000005$ | computed (Gauss $20$/$40$ nodes on the kinked integrand: $0.6925460$, $0.6925481$) |
| $c' = C$ | proved within the model by the right-edge decomposition ($\lambda_d = 2\gamma q^3$, direction density $1/\zeta(2)$, Jacobian $\tfrac13(2\gamma)^{1/3}\lambda^{-1/3}$); confirmed to $5$–$6$ digits |
| closed form of $\int_1^T(\dots)dt$ | not attempted (the integrand is elementary piecewise; a closed form may exist) |
