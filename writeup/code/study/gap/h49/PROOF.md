# gapH49: the vertex count for almost all real radii (loops 457–461, fork, hand-off)

Setting as in h41/PROOF.md and sections 70, 72, 73: $K \subset \mathbb R^2$ compact, strictly convex, $\partial K$ of class $C^3$ with curvature $\kappa \in [\kappa_{\min}, \kappa_{\max}] \subset (0, \infty)$, $0 \in \operatorname{int} K$. $P_r = \operatorname{conv}(rK \cap \mathbb Z^2)$, $f_0(r)$ its number of vertices, $C_v = 2I/\pi^2 = 0.54967$, $\Omega(K) = \int_{\partial K} \kappa^{1/3}\,ds$. Notation of h41: for primitive $v$, $t = |v|$, $h(v)$ the support function, $N_v$ with $N_v^2 \equiv -1 \pmod{t^2}$, $s_v = \{N_v/t^2\}$, $G_v(r) = r h(v)$, $\varphi = \{G_v\}$, $m_0 = \lfloor G_v \rfloor$, $\theta_0 = \{m_0 N_v/t^2 - r\tau_v\}$, $\lambda_v(r) = \kappa_v t^3/r$, $E_v(r) = \mathbf 1[v$ is an edge normal of $P_r]$, $E(\lambda, s; \varphi, \theta_0)$ the model indicator.

## Theorem A (almost all real radii; proved modulo the routine assembly of h41)

Let $H = H(R) \to \infty$ with $H = o(R^{1/3})$. For every $\delta > 0$,
$$\frac{1}{H}\,\bigl|\{r \in [R, R+H] : |r^{-2/3} f_0(r) - C_v\Omega(K)| > \delta\}\bigr| \longrightarrow 0 \qquad (R \to \infty).$$
Consequently $\{r > 0 : |r^{-2/3}f_0(r) - C_v\Omega(K)| > \delta\}$ has Lebesgue density $0$. **The disc is included.**

The proof is: variance over the window $= o(f_0^2)$ (Proposition B) plus the mean theorem (sections 70, 72) plus Chebyshev.

## Lemma 1 (each direction is a linear flow on $\mathbb T^2$; exact)

$m_0 N_v/t^2 \equiv m_0 s_v = (G_v - \varphi)s_v \pmod 1$, hence
$$\theta_0 = \{ s_v G_v - s_v\{G_v\} - r\tau_v\}, \qquad E_v(r) = F_v\bigl(G_v(r) \bmod 1,\ s_v G_v(r) \bmod 1\bigr),$$
with $F_v(x, y) = E(\lambda_v, s_v; x, y - s_v x - c_v)$ on $\mathbb T^2$, $c_v = r\tau_v$ frozen at $r = R$ (error $O(H/t)$ in $\theta_0$, as in h41 Lemma 3(ii)). $F_v$ is well defined on the torus: $E(\lambda, s; 1^-, \theta) = E(\lambda, s; 0, \theta + s)$ (raising $m_0$ by one re-indexes the lines $j \mapsto j+1$ and shifts $\theta_0$ by $s$), so $F_v(1^-, y) = F_v(0, y)$. Thus along $r$ the point $(G_v, s_vG_v)$ moves on the line of direction $h(v)(1, s_v)$: $E_v(r)$ is a Riemann-integrable function of a linear flow on $\mathbb T^2$ (this is h41's Lemma 3 restated; $F_v$ is the indicator of a set bounded by finitely many smooth curves, with $J(\Lambda)$ pieces).

## Lemma 2 (a pair of directions is a linear flow on $\mathbb T^4$)

$E_v(r)E_w(r) = (F_v \otimes F_w)(r\,\omega_{vw})$ with $\omega_{vw} = (h_v, h_v s_v, h_w, h_w s_w)$. For $k \in \mathbb Z^4$, $\langle k, \omega_{vw}\rangle = h_v A + h_w B$, $A = k_1 + k_2 s_v$, $B = k_3 + k_4 s_w$.

(a) If $0 < |k_2| \le t_v/\sqrt 2$ then $|A| \ge 1/(\sqrt 2\,t_v)$ (h41 Lemma 4: $k_2 N_v \equiv m \pmod{t^2}$ with $|m| < t/\sqrt2$ forces $t^2 \mid m^2 + k_2^2 < t^2$); $A = 0$ iff $k_1 = k_2 = 0$ when $|k_2| < t_v^2$. Same for $B$.

(b) Erdős–Turán–Koksma on $\mathbb T^4$: for $Q \le T/\sqrt 2$ the discrepancy of $\{r\omega_{vw} : r \in [R, R+H]\}$ is
$$D_4 \ll \frac1Q + \sum_{0 < \|k\|_\infty \le Q} \frac{1}{\rho(k)} \min\Bigl(1, \frac{1}{H|h_vA + h_wB|}\Bigr), \qquad \rho(k) = \prod \max(1, |k_i|).$$
Terms with $B = 0$ (so $(k_3,k_4) = 0$, $(k_1,k_2) \ne 0$): $|h_vA| \ge h_{\min} t_v/(\sqrt2 t_v) \gg 1$, sum $\ll (\log Q)^2/H$ (the single-direction bound of h41 Lemma 3); likewise $A = 0$.

(c) Definition. The pair $(v, w)$ is **$Q$-resonant** if some $k$ with $\|k\|_\infty \le Q$, $A \ne 0 \ne B$ has $|h_vA + h_wB| < Q^5/H$. For a non-resonant pair every remaining term is $\le 1/(\rho(k) Q^5)$, at most $(2Q+1)^4$ of them, so
$$D_4(v,w) \ll 1/Q + (\log Q)^2/H .$$

(d) For a non-resonant pair, with $F_v \otimes F_w$ an indicator of a set in $\mathbb T^4$ whose boundary has finite 3-dimensional Minkowski content (bounded in terms of $J(\Lambda)$ only), the Koksma-type bound for such sets gives
$|\frac1H\int E_vE_w\,dr - \int F_v \int F_w| \ll D_4^{1/4} + (\text{h41 Lemma 2 exceptional measure}) + O(J H/T)$, and the same for the single means with $D_2^{1/2}$; hence
$$|\operatorname{Cov}_r(E_v, E_w)| \ll Q^{-1/4} + H^{-1/4}\log Q + J(\Lambda)\,(T/R + \Lambda/T^2 + H/T) = o(1)$$
uniformly over non-resonant pairs. (A smoothing of $E$ by $C^\infty$ functions $E^\pm$ with $\int (E^+ - E^-) \le \eta$ gives the same conclusion without Koksma.)

## Lemma 3 (resonant pairs are few; proved for every $K$, input: section 72)

Let $\mathcal D$ be the set of primitive $v$ with $\lambda_v(R) \in [\varepsilon_0, \Lambda]$, i.e. $t \in [c_1T, c_2T]$, $T = R^{1/3}$, $D = |\mathcal D| \asymp T^2$. Fix $(k_1, k_2) \ne 0$ with $|k_i| \le Q$ and put $X_v = h(v)(k_1 + k_2 s_v)$.

**Claim (no concentration).** For every interval $I$ of length $\eta \le 1$,
$$\#\{v \in \mathcal D : X_v \in I\} \ll Q\,T^{-1/12} D + \eta T + T^{2/3},$$
with the implied constant depending on $K$ only.

*Proof.* Case $k_2 = 0$: $X_v = k_1 h(v)$ and $\{v : h(v) \in [x, x + \eta/|k_1|]\}$ is the set of lattice points in the shell between $xK^\circ$ and $(x + \eta/|k_1|)K^\circ$ ($K^\circ$ the polar body, $C^2$ with positive curvature). By the lattice point theorem for such bodies, $N(cK^\circ) = c^2|K^\circ| + O(c^{2/3})$, the shell holds $\ll \eta T + T^{2/3}$ points.

Case $k_2 \ne 0$: $X_v = T\,\Phi(v/T, s_v)$ with $\Phi(x, s) = h(x)(k_1 + k_2 s)$ and $\partial_s\Phi = k_2 h(x)$, $|\partial_s \Phi| \ge h_{\min} c_1 > 0$. So $X_v \in I$ forces $s_v$ into an interval $J(v/T)$ of length $\le \eta/(T h_{\min}c_1)$ around a smooth function $s_0(x)$ with $|\nabla s_0| \le C Q$. Cut the annular region into cells of angular width and relative radial width $T^{-1/8}$. Over a cell, $J(x)$ is contained in one interval of length $\le \eta/T + CQT^{-1/8}$. By the sector theorem of section 72 (discrepancy of $s_v$ over a cell of angular width $|\Sigma|$ and radial width $\delta$: $\ll (\log T)^2 T^{-1/3}/(|\Sigma|\delta) = (\log T)^2 T^{-1/12}$ here), the number of $v$ in the cell with $s_v$ in that interval is $\le \#(\text{cell})\cdot O(QT^{-1/8} + (\log T)^2 T^{-1/12})$. Sum over cells. $\square$

**Corollary (count of resonant pairs).** With $\eta = Q^5/H$,
$$\#\{(v, w) \in \mathcal D^2 \ \text{$Q$-resonant}\} \le \sum_{\|k\|_\infty \le Q} \sum_{w} \#\{v : X_v^{(k_1,k_2)} \in -Y_w^{(k_3,k_4)} + (-\eta, \eta)\} \ll Q^4 \cdot D \cdot (QT^{-1/12}D + \eta T + T^{2/3}) \ll Q^5 T^{-1/12} D^2 .$$
Choose $Q = \min(\lfloor \log T\rfloor, \lfloor H^{1/6}\rfloor) \to \infty$; then $\eta = Q^5/H \le H^{-1/6} \to 0$ and the resonant pairs are $o(D^2)$. Hypothesis (D) of the brief is therefore a theorem for every admissible $K$: **the disc satisfies it too** (its same-norm pairs are exact resonances, $\sum_{n \le T^2} r_2(n)^2 \asymp T^2\log T = o(D^2)$ of them).

## Proposition B (variance)

Write $f_0(r) = \sum_{v \in \mathcal D} E_v(r) + \Delta(r)$, where $\Delta$ counts edges with $\lambda_v(r) \notin [\varepsilon_0, \Lambda]$: $|\Delta(r)| \le C(\varepsilon_0^{2/3} + \Lambda^{-1/3})R^{2/3}$ deterministically (directions with $t \le (\varepsilon_0 R/\kappa_{\max})^{1/3}$ are at most $C\varepsilon_0^{2/3}R^{2/3}$; an edge with normal $v$ has length $\ge t$ and the perimeter of $P_r$ is $\le CR$, h41 Lemma 6(d)); the $O(DH/R)$ directions that cross the band edge during the window are absorbed. Then
$$\operatorname{Var}_r\Bigl(\sum_{v\in\mathcal D} E_v\Bigr) = \sum_{v,w} \operatorname{Cov}_r(E_v, E_w) \le D + \#\{\text{resonant}\} + D^2 \sup_{\text{non-res}} |\operatorname{Cov}| = o(D^2) = o(R^{4/3})$$
by Lemmas 2(d) and 3. Hence $\operatorname{Var}_r(r^{-2/3}f_0) \le 2R^{-4/3}\operatorname{Var}(\sum E_v) + 2C^2(\varepsilon_0^{2/3} + \Lambda^{-1/3})^2 \to 0$ after $\varepsilon_0 \to 0$, $\Lambda \to \infty$.

## Proof of Theorem A

By sections 70, 72, 73 the window mean of $r^{-2/3}f_0$ tends to $C_v\Omega(K)$; by Proposition B its variance tends to $0$; Chebyshev gives the window statement, and covering $[X/2, X]$ by windows gives density zero. $\square$

## What separates "almost all $r$" from "every $r$"

Two lemmas, both quantitative, neither needed above:

**(L) Oscillation lemma (deterministic).** For every $\varepsilon > 0$ there is $c > 0$ with $\sup_{|r' - r| \le cR^{-1/3}} |f_0(r') - f_0(r)| \le \varepsilon R^{2/3}$ for all $r \in [R, 2R]$. The scale is forced: the phase $\varphi_v = \{rh(v)\}$ moves by $h(v)\,\Delta r \asymp T\Delta r$, so $f_0$ decorrelates at $\Delta r \asymp R^{-1/3}$ (measured below). The increase side is trivial (each entering lattice point adds at most one vertex; $\le C\Delta r\,R$ points enter). The decrease side (vertices swallowed by entering points) is bounded by the number of primitive directions in the normal cones of the new vertices, which is the pointwise-in-$r$ distribution of the hull's directions: not available from averaged input.

**(V) Variance with a rate.** With (L), an exceptional $r$ forces an exceptional interval of length $cR^{-1/3}$, so Chebyshev needs $H\cdot\operatorname{Var}_r(r^{-2/3}f_0) < cR^{-1/3}$, i.e.
$$\operatorname{Var}_{r \in [R, R+H]} f_0(r) = o(R/H).$$
The conjectured truth (section 75) is $\asymp R^{2/3}$, so there is room $R^{1/3}/H$, but the proof above only gives $o(R^{4/3})$: its loss is the $Q^{-1/4}$ of Lemma 2(d) and the $o(1)$ resonance threshold. A bound $o(R/H)$ needs power-saving versions of both: Fourier decay of $E$ instead of Koksma, and resonance counting at threshold $H^{-1+\varepsilon}$ with a power saving, i.e. a small-gap count for the values $h(v)(k_1 + k_2 s_v)$ at scale $1/H$ (heuristically $\asymp T^3Q^3/H$ pairs: at the edge of what is needed). For the disc the same-norm exact resonances contribute $O(T^2\log T) = O(R^{2/3}\log R)$, harmless for (V) as well; the disc's difficulty is only the constant in the variance law, not (V).

**Honest status.** Theorem A: proved modulo the routine assembly of h41 (same status as sections 70, 72, 73), for every admissible $K$ including the disc. Every $r$: open, reduced to (L) and (V).

## Numerical checks (conc.py, lipschitz.py; disc and the rotated ellipse of h47, $a = 1$, $b = 0.6$, angle $0.3$; all primitive $v$ with $T \le t < 2T$)

No concentration (Claim): maximal count in a window of length $\eta$, divided by $D$; "rand" is $\eta D/\text{range}$.

| $T$ | $D$ | body | $k = (1,0)$, $\eta = 0.1$ | $\eta = 0.01$ | $k = (0,1)$, $\eta = 0.1$ | $\eta = 0.01$ |
|---|---|---|---|---|---|---|
| 50 | 14312 | disc | 0.0061 (rand 0.0020) | 0.0034 | 0.0140 | 0.0140 |
| 100 | 57272 | disc | 0.0027 (0.0010) | 0.0014 | 0.0070 | 0.0070 |
| 200 | 229256 | disc | 0.0012 (0.0005) | 0.0004 | 0.0035 | 0.0035 |
| 50 | 14312 | ellipse | 0.0050 (0.0014) | 0.0011 | 0.0120 | 0.0070 |
| 100 | 57272 | ellipse | 0.0021 (0.0007) | 0.0005 | 0.0059 | 0.0035 |
| 200 | 229256 | ellipse | 0.0009 (0.0004) | 0.0002 | 0.0030 | 0.0017 |

All ratios fall like $1/T$ (the Claim gives $o(1)$; the disc's $k = (0,1)$ column is $\eta$-independent: it is the dihedral orbit of one norm, $8/D$-type atoms, $\to 0$).

Resonant pairs $\#\{(v,w), v \ne w : |X_v + Y_w| < \eta\}/D^2$:

| $T$ | body | $k = (1,0,-1,0)$, $\eta = 10^{-3}$ | $k = (0,1,0,-1)$, $\eta = 10^{-3}$ | exact pairs $/D$ for $(1,0,-1,0)$ |
|---|---|---|---|---|
| 50 | disc | $9.4\cdot10^{-4}$ | $2.0\cdot10^{-3}$ | 13.5 |
| 100 | disc | $2.6\cdot10^{-4}$ | $6.2\cdot10^{-4}$ | 15.0 |
| 200 | disc | $7.2\cdot10^{-5}$ | $1.9\cdot10^{-4}$ | 16.5 |
| 50 | ellipse | $1.1\cdot10^{-4}$ | $3.3\cdot10^{-4}$ | 1.000 |
| 100 | ellipse | $3.5\cdot10^{-5}$ | $1.3\cdot10^{-4}$ | 1.000 |
| 200 | ellipse | $1.3\cdot10^{-5}$ | $4.2\cdot10^{-5}$ | 1.000 |

The disc's resonant pairs are dominated by exact same-norm coincidences, $\approx (13.5 \to 16.5) D$, growing like $\log T$ as $\sum r_2(n)^2$ predicts; divided by $D^2$ they vanish like $\log D/D$. The ellipse's single exact partner per $v$ is $-v$ (its lattice symmetry, $|\Gamma| = 2$). All pair fractions $\to 0$: (D) holds for both bodies, as proved.

Oscillation (ellipse, random $r \in [R, 1.01R]$, $\Delta r = c R^{-1/3}$):

| $R$ | $c$ | max $\lvert\Delta f_0\rvert$ | sd $\Delta f_0$ | sd of $f_0$ (section 75 law) | $f_0$ | points entering |
|---|---|---|---|---|---|---|
| 3000 (60 radii) | 0.25 / 1 / 4 | 40 / 52 / 46 | 13 / 18 / 18 | 12 | 606 | 197 / 780 / 3145 |
| 12000 (40 radii) | 0.25 / 1 / 4 | 52 / 78 / 78 | 19 / 30 / 29 | 19 | 1527 | 495 / 1981 / 7916 |

$f_0$ is already decorrelated at $\Delta r = 0.25R^{-1/3}$ (sd of the difference equals the sd of $f_0$), confirming the scale in (L); the maximal observed oscillation is $0.07 f_0$ and $0.03 f_0$, far below the number of entering points, consistent with (L) but not a proof of it.

Files: `PROOF.md`, `conc.py`, `conc_{50,100,200}.json`, `lipschitz.py`, `lip_{3000,12000}.json`, `ellipse_hull.py` (copy of h47).
