# Lemma ($L^1$ of the pair total): the written $L^2$ step of the Farey route

Fork h169, loops 1053–1056, 26 Dec 2026, about 04:45–05:20 UTC. Deliverable for Theorem K, Section 7.6.3 of `THEOREM_K_26DEC.md`: the one step that h164 left "plausible, not written out" (item (c) of h159, open item 8). Files: `l2lemma_check.py` (+ `.log`, `.json`).

## 0. Setting and notation (as in 7.6)

$\gamma = \gamma_x$ frozen on a sub-block, $u := \gamma^{1/3}$, $T_0 = (3/2)^{2/3}u$, $K_0 = (3/2)^{1/3}u^{-1}$, $\rho = c'u$ with $c' = 0.6925431$, so $\rho K_0 = (3/2)^{1/3}c' = 0.79274$. Smoothing scale $\delta = \varepsilon\rho$, degree $N = 1/\delta$. The variables $(t, \beta') \in \mathbb T^2 = (\mathbb R/\mathbb Z)^2$ are the two phases of the exponential sums $S(r, R) = \sum_x e(rt_x + R\beta'_x)$. $N(t, \beta')$ is the number of primitive $(k, j)$, $1 \le k < K_0$, with $(t, \beta') \in E_{k,j} = \{|k\beta' - j| < t - k^2\gamma,\ t \le T_0\}$; by Lemma F2 $N \le 3$ and $\mathbf 1[N \ge 1] = N - \binom N2 + \binom N3$.

**Pieces.** A *piece* is an unordered pair $p = \{(k, j), (k', j')\}$ of primitive points with $1 \le k, k' < K_0$, $kj' - k'j = \pm1$ and $(k + k')(T_0 - \gamma kk') > 1$ (Lemma F3: every overlapping pair is of this kind). Its region is
$$R_p = \{(t, \beta'): |k\beta' - j| < t - k^2\gamma,\ |k'\beta' - j'| < t - k'^2\gamma,\ t \le T_0\} = E_{k,j} \cap E_{k',j'},$$
and $C_2 := \binom N2 = \sum_p \mathbf 1_{R_p}$ **exactly** (every pair of primitive points with both events is a piece by Lemma F3; no Möbius expansion is needed because the pieces are indexed by primitive points directly). Likewise $C_3 := \binom N3 = \sum_q \mathbf 1_{R_q}$ over triples $q$ of pairwise neighbouring primitive points. $C_2 \in \{0, 1, 3\}$ and $C_3 \in \{0, 1\}$, with the pointwise identities
$$C_2^2 = C_2 + 6C_3,\qquad C_3^2 = C_3. \tag{0.1}$$

**Five forms, five intervals.** On $R_p$ we have $|k\beta' - j| < T_0$ and $k^2\gamma < t \le T_0$, so $R_p$ is also the intersection of the five *interval* conditions
$$\ell_1 = t \in I_1 = [0, T_0],\quad \ell_2 = (k\beta' - j) - t \in I_2 = [-2T_0, -k^2\gamma],\quad \ell_3 = (k\beta' - j) + t \in I_3 = [k^2\gamma, 2T_0],$$
and $\ell_4, \ell_5$ the same with $(k', j')$. (The region is unchanged: the added bounds $\pm 2T_0$ are implied by the others. The interval form matters for the periodisation, see Remark 2.)

**Vaaler majorants.** For an interval $I = [a, b] \subset \mathbb R$ and degree $N$ let $V^\pm_{I,N}$ be the Beurling–Selberg majorant/minorant: $V^+ = \tfrac12\bigl(B(N(w - a)) + B(N(b - w))\bigr)$, $V^- = -\tfrac12\bigl(B(N(a - w)) + B(N(w - b))\bigr)$ with Beurling's entire function $B$ ($B \ge \operatorname{sgn}$, $\int(B - \operatorname{sgn}) = 1$, $\hat B$ supported in $[-1, 1]$). Recalled facts (Vaaler 1985, Montgomery *Ten lectures* Ch. 1), checked numerically in `l2lemma_check.py` (`beurling`):

- (V1) $V^- \le \mathbf 1_I \le V^+$, spectra in $[-N, N]$, $\int(V^+ - \mathbf 1_I) = \int(\mathbf 1_I - V^-) = 1/N$.
- (V2) $0 \le V^+ \le C_V := \sup B = 1.2917$ (numerically, `sup_B`; the maximum of $B$ is $1.2917$ at $y = 0.303$, so $B \not\le 1 + o(1)$ near the jump), and $D := V^+ - V^- \le C_D := \sup_y(B(y) + B(-y)) = 2.000$ (`sup_B_plus_Bminus`).
- (V3) tails: for $w \notin I$ at distance $d \ge 1/N$ from $I$, $V^+(w) \le \dfrac{1.25}{\pi^2N^2d^2}$ and $D(w) \le \dfrac{2.5}{\pi^2N^2d^2}$; this uses $0 \le B(y) - \operatorname{sgn}(y) \le 1.25/(\pi^2y^2)$ for $|y| \ge 1$ (from $B(y) - 1 = \tfrac{2\sin^2\pi y}{\pi^2}\bigl(\tfrac1y - \psi'(1 + y)\bigr)$ for $y > 0$ and $B(y) + 1 = \tfrac{2\sin^2\pi y}{\pi^2}\bigl(\psi'(|y|) - \tfrac1{|y|}\bigr)$ for $y < 0$, both $\sim \sin^2(\pi y)/(\pi y)^2$; the ratio $(B - \operatorname{sgn})\pi^2y^2$ on $|y| \ge 1$ has maximum $1.207$, `max_tail_ratio_abs_x_ge_1`; the constant $1$ claimed by the asymptotics alone is not uniform).

**Majorant and minorant of a piece.** With $V_i^\pm := V^\pm_{I_i, N}(\ell_i(t, \beta'))$,
$$M_p := \prod_{i=1}^5 V_i^+,\qquad m_p := M_p - \sum_{i=1}^5 D_i\prod_{l \ne i}V_l^+,\qquad D_i := V_i^+ - V_i^-.$$
Then $m_p \le \mathbf 1_{R_p} \le M_p$ on $\mathbb R^2$: the upper bound is (V1); for the lower bound telescope
$$\prod_i V_i^+ - \prod_i \mathbf 1_i = \sum_i (V_i^+ - \mathbf 1_i)\prod_{l < i}\mathbf 1_l\prod_{l > i}V_l^+ \le \sum_i D_i\prod_{l \ne i}V_l^+,$$
using $0 \le \mathbf 1_l \le V_l^+$ and $0 \le V_i^+ - \mathbf 1_i \le D_i$. Each of $M_p, m_p$ is a product of functions of the linear forms $\ell_i$, so its Fourier transform on $\mathbb R^2$ is supported in the zonotope $\sum_i [-N, N]\,\nabla\ell_i$ with $\nabla\ell_1 = (1, 0)$, $\nabla\ell_{2,3} = (\mp1, k)$, $\nabla\ell_{4,5} = (\mp1, k')$: frequencies $(r, R)$ with
$$|r| \le 5N,\qquad |R| \le 2N(k + k') \le 4NK_0. \tag{0.2}$$
This is the frequency box $B$ of 7.6.3, $|B| = (10N + 1)(8NK_0 + 1) \approx 80N^2K_0 = 80K_0/(\varepsilon\rho)^2$ (the h164 count). The constants $c_1 = 5$ and $c_2 = 4$ are the number of forms containing $t$ (all five, coefficient $\pm1$) and the sum of the $\beta'$-coefficients $2k + 2k' \le 4K_0$; they come from Vaaler's degree $N$ per form alone, not from the geometry of the region.

**Periodisation.** The functions on $\mathbb T^2$ are $\tilde M_p(t, \beta') = \sum_{(m, n) \in \mathbb Z^2} M_p(t + m, \beta' + n)$ and likewise $\tilde m_p$; the sum converges absolutely (Remark 2), $\tilde m_p \le \mathbf 1_{R_p} \le \tilde M_p$ on $\mathbb T^2$ (the region $R_p$ has no other lattice translate meeting $[0, 1)^2$ since $T_0 < 1/4$), and by Poisson the Fourier coefficients of $\tilde M_p$ at $(r, R) \in \mathbb Z^2$ are $\hat M_p(r, R)$: $\tilde M_p$ is a trigonometric polynomial with spectrum in $B$. Define the **pair totals**
$$\tilde P := \sum_p \tilde M_p \ \ge\ C_2\ \ge\ \tilde P^- := \sum_p \tilde m_p,\qquad \tilde D := \tilde P - \tilde P^- = \sum_p\sum_i \widetilde{D_i\prod_{l \ne i}V_l^+} \ \ge 0,$$
and $\mathcal L(F) := \sum_{(r, R)}|\hat F(r, R)|$ for a trigonometric polynomial $F$ on $\mathbb T^2$ (the $L^1$ norm of its coefficients). The block-count fluctuation in 7.6.5 is bounded by $\mathcal L(\tilde P)\max|S| + \mathcal L(\tilde P^-)\max|S|$ for the pair part.

## 1. Statement

**Lemma L (L¹ of the pair total).** Let $\gamma$, $\varepsilon \in (0, 1/8]$, $\delta = \varepsilon\rho$, $N = 1/\delta$ be as above, with $\gamma$ so small that $T_0 < 1/4$. Then:

(a) *(exact second moment)* $\displaystyle\|C_2\|_{L^2(\mathbb T^2)}^2 = \int_{\mathbb T^2}C_2 + 6\int_{\mathbb T^2}C_3 = (0.019750 + 6\cdot0.000293)\,u\,(1 + o(1)) = 0.021508\,u = 0.031057\,\rho$ (measures of 7.6.2, two codes; the $o(1)$ is the $\gamma \to 0$ convergence of the measures).

(b) *(smoothing error)* $\displaystyle\|\tilde P - C_2\|_{L^1(\mathbb T^2)} \le \|\tilde D\|_{L^1} =: c_E\,\varepsilon\rho$ with $c_E$ bounded by an absolute constant (h159, h164 (c): $c_E \approx 2$; here measured `smoothing_error_L1_over_eps_rho`, `Dtot_L1_over_eps_rho`).

(c) *(sup norm of the error total)* $\|\tilde D\|_{L^\infty(\mathbb T^2)} \le C_\infty$, an absolute constant: $C_\infty \le 5C_V^4C_D\,(33.2 + 150\varepsilon^2) + O(\varepsilon^4\gamma^{2/3}) \le 1.0\cdot10^3$ for $\varepsilon \le 1/8$ (Section 2.3, crude; measured $11.7$–$13.2$ at $\gamma = 10^{-3}$, `sup_Dtot`).

(d) *(the $L^1$ bound)* 
$$\mathcal L(\tilde P) \le |B|^{1/2}\|\tilde P\|_2 \le |B|^{1/2}\bigl(\|C_2\|_2 + \|\tilde D\|_2\bigr) \le \sqrt{80K_0\cdot0.031057\,\rho}\;\frac{1 + \sqrt{32.2\,C_\infty c_E\,\varepsilon}}{\varepsilon\rho}\,(1 + o(1)) = \bigl(1.770 + O(\sqrt\varepsilon)\bigr)\frac{K_0}{\varepsilon},$$
and the same bound holds for $\mathcal L(\tilde P^-) \le \mathcal L(\tilde P) + \mathcal L(\tilde D)$ with $\mathcal L(\tilde D) \le |B|^{1/2}\sqrt{C_\infty c_E\varepsilon\rho} = O(\sqrt\varepsilon)\,K_0/\varepsilon$. In particular $\mathcal L(\tilde P), \mathcal L(\tilde P^-) \le 4.2\,K_0/\varepsilon$ as soon as $32.2\,C_\infty c_E\varepsilon \le 1.9$, i.e. for $\varepsilon \le \varepsilon_0 := 0.059/(C_\infty c_E)$; for $\varepsilon \to 0$ the constant is $1.770$.

(e) *(triples)* For the triple total $\tilde P_3 = \sum_q \tilde M_q$ (seven forms: $t$ and $(k\beta' - j) \mp t$ for the three points) the box is $|r| \le 7N$, $|R| \le 2N(k + k' + k'') \le 6NK_0$, $|B_3| \approx 168N^2K_0$, $\|C_3\|_2^2 = \int C_3 = 0.000293\,u$, and
$$\mathcal L(\tilde P_3) \le \sqrt{168K_0\cdot0.000293\,u}\,\frac{1 + O(\sqrt\varepsilon)}{\varepsilon\rho} = \bigl(0.298 + O(\sqrt\varepsilon)\bigr)\frac{K_0}{\varepsilon}.$$

(f) *(consequence for 7.6.3)* $L^1_{\rm total} \le \mathcal L(\text{singles}) + \mathcal L(\tilde P^{\pm}) + \mathcal L(\tilde P_3^{\pm}) \ll K_0\bigl(\log K_0\log(1/\varepsilon) + 1/\varepsilon\bigr)$ with the pair and triple constants $1.77 + 0.30 = 2.07$ (asymptotic) and $\le 4.2 + 0.7$ (uniform for $\varepsilon \le \varepsilon_0$) in front of $K_0/\varepsilon$.

**Reconciliation of the constants.** h164 wrote $4.2K_0/\varepsilon$ from $\|\tilde P\|_2^2 \le 2\|C_2\|_2^2 + 2\|\tilde P - C_2\|_2^2$ and $C_2^2 \le 3C_2$: $\sqrt{80\cdot0.7927\cdot6\cdot0.01975/0.6925}/0.7927 = 4.15$. The brief's $2.94$ drops the factor $2$ (triangle inequality instead of $(a + b)^2 \le 2a^2 + 2b^2$) but keeps $C_2^2 \le 3C_2$: $\sqrt{80\cdot0.7927\cdot3\cdot0.01975/0.6925}/0.7927 = 2.94$. The identity (0.1) gives the exact $\|C_2\|_2^2 = (0.01975 + 6\cdot0.00029)u = 0.02151u$ against $0.05925u$, hence $1.77$. At finite $\varepsilon$ the term $\|\tilde D\|_2$ is not small: measured at $\gamma = 10^{-3}$, the Cauchy–Schwarz bound is $3.87K_0/\varepsilon$ at $\varepsilon = 0.3$ and $6.18K_0/\varepsilon$ at $\varepsilon = 0.6$ (Section 4), so the uniform $4.2$ holds at $\varepsilon = 0.3$ there and fails at $0.6$; the theorem uses $\varepsilon = Y^{-c} \to 0$. All three are the same order $K_0/\varepsilon$; the range $\eta < 1/27$ of 7.6.5 uses only the order. (`constants` in the json.)

## 2. Proof

### 2.1 Parts (a), (d), (e): Parseval and Cauchy–Schwarz

$C_2$ takes the values $0, 1, 3$ ($N = 0, 1$; $N = 2$; $N = 3$) and $C_3$ the values $0, 1$, so $C_2^2 = C_2 + 6C_3$ pointwise; integrating over $\mathbb T^2$ gives (a) with the measures of 7.6.2 ($\int C_2 = 0.019750u$, $\int C_3 = 0.000293u$ at $\gamma = 10^{-8}$; here recomputed at $\gamma = 10^{-6}$ with $2\cdot10^6$ grid points, `momentsA_1e-6`: `C2`, `C3`, `C2sq`, and `C2sq_identity` $= C_2 + 6C_3$ agree).

$\tilde P$ is a trigonometric polynomial with spectrum in $B$ (Section 0: each $\tilde M_p$ has spectrum in the box (0.2), which does not depend on $p$ beyond $k + k' \le 2K_0$). Cauchy–Schwarz over the $|B|$ frequencies and Parseval on $\mathbb T^2$:
$$\mathcal L(\tilde P) = \sum_{(r, R) \in B}|\hat{\tilde P}(r, R)| \le |B|^{1/2}\Bigl(\sum|\hat{\tilde P}|^2\Bigr)^{1/2} = |B|^{1/2}\|\tilde P\|_{L^2(\mathbb T^2)}.$$
Write $\tilde P = C_2 + (\tilde P - C_2)$ with $0 \le \tilde P - C_2 \le \tilde D$; then $\|\tilde P\|_2 \le \|C_2\|_2 + \|\tilde D\|_2$ and $\|\tilde D\|_2^2 \le \|\tilde D\|_\infty\|\tilde D\|_1 \le C_\infty c_E\varepsilon\rho$ by (b), (c). With $\|C_2\|_2^2 = 0.031057\rho$ the ratio $\|\tilde D\|_2^2/\|C_2\|_2^2 \le C_\infty c_E\varepsilon/0.031057 = 32.2\,C_\infty c_E\varepsilon$. Insert $|B| = 80N^2K_0 = 80K_0/(\varepsilon\rho)^2$ and $K_0 = 0.79274/\rho$:
$$|B|^{1/2}\|C_2\|_2 = \frac{\sqrt{80\cdot0.79274\cdot0.031057}}{\varepsilon\rho} = \frac{1.4033}{\varepsilon\rho} = 1.770\,\frac{K_0}{\varepsilon}.$$
For $\tilde P^- = \tilde P - \tilde D$, $\mathcal L(\tilde P^-) \le \mathcal L(\tilde P) + \mathcal L(\tilde D)$ and $\mathcal L(\tilde D) \le |B|^{1/2}\|\tilde D\|_2 \le |B|^{1/2}\sqrt{C_\infty c_E\varepsilon\rho}$, which is the $O(\sqrt\varepsilon)K_0/\varepsilon$ term. This is (d). For (e) replace five forms by seven ($|r| \le 7N$, $|R| \le 2N(k + k' + k'')$), $C_2$ by $C_3$ with $C_3^2 = C_3$, and note that the triple regions $R_q = E_{k,j} \cap E_{k',j'} \cap E_{k'',j''}$ are again exactly the level sets $\{N = 3\}$ by Lemma F2–F3; the sup-norm and smoothing-error arguments of 2.2–2.3 apply verbatim (seven factors, $C_V^6$ in place of $C_V^4$).

### 2.2 Part (b): the smoothing error

$\tilde P - C_2 = \sum_p(\tilde M_p - \mathbf 1_{R_p}) \le \sum_p(\tilde M_p - \tilde m_p) = \tilde D$, all terms $\ge 0$, so $\|\tilde P - C_2\|_1 \le \|\tilde D\|_1 = \sum_p\sum_i\int_{\mathbb R^2}D_i\prod_{l \ne i}V_l^+$ (the integral of a periodisation over $\mathbb T^2$ is the integral over $\mathbb R^2$). For the term $(p, i)$ pick a form $\ell_{i'}$ not parallel to $\ell_i$ and use $(w, s) = (\ell_i, \ell_{i'})$ as coordinates (Jacobian $J = |\det(\nabla\ell_i, \nabla\ell_{i'})| \in \{k, k', k + k', |k - k'|\} \ge 1$). Bound three of the four remaining factors by $C_V$ and keep the one, $V^+_{i''}$, whose form restricts $s$ to the cross-section of $R_p$ (for $i$ a form of the point $(k, j)$ take $i''$ among the forms of $(k', j')$, and conversely; for $i = 1$ take any): 
$$\int_{\mathbb R^2}D_i\prod_{l \ne i}V_l^+ \le \frac{C_V^3}{J}\int D_i(w)\,dw\;\sup_w\int V^+_{i''}\,ds \le \frac{C_V^3}{J}\cdot\frac2N\cdot\bigl(\text{width of } R_p \text{ in } \ell_{i''} + \tfrac1N\bigr)$$
by (V1) ($\int D_i = 2/N$, $\int V^+ = |I| + 1/N$, with $|I|$ replaced by the width of the cross-section since the other factors vanish off it up to tails). Summed over the five edges of $R_p$ this is the band volume $\asymp \delta \times$ (perimeter of $R_p$)/$J$, i.e. h159's $\asymp \delta\rho/k_{\min}$ per piece, and over the $\le K_0^2$ pieces (of which $\approx 0.3K_0^2$ have non-empty regions) it is $\asymp \varepsilon\rho$ (h159, confirmed by h164 (c)). The constant $c_E$ enters (d) only through $\sqrt{C_\infty c_E\varepsilon}$; measured in Part B: $c_E = 0.86$ at $\varepsilon = 0.3$ (`Dtot_L1_over_eps_rho`).

### 2.3 Part (c): the sup norm of $\tilde D$

Fix $(t, \beta') \in [0, 1)^2$. Every term of $\tilde D$ is of the form $e_{p, i}(t + m, \beta' + n)$, $e_{p,i} := D_i\prod_{l \ne i}V_l^+ \ge 0$. By (V2)–(V3), if the point violates the interval condition $\ell_{l^\ast} \in I_{l^\ast}$ by $v$ (distance of $\ell_{l^\ast}$ to $I_{l^\ast}$), then
$$e_{p,i} \le C_V^4C_D\cdot\frac{2.5}{\pi^2N^2v^2}\quad\text{(for } i \ne l^\ast \text{ the factor } V^+_{l^\ast}\text{, for } i = l^\ast \text{ the factor } D_{l^\ast}\text{)},\qquad e_{p,i} \le C_V^4C_D \text{ always},$$
so $\sum_i e_{p,i} \le 5C_V^4C_D\min(1, 2.5/(\pi^2N^2v_p^2))$ with $v_p$ the largest violation among the five forms. Three groups of terms:

*(i) Translates $m \ne 0$.* Then $\ell_1 = t + m \notin [0, T_0]$ by at least $|m| - T_0 \ge |m|/2$, and the two conditions $\ell_2 \in I_2$, $\ell_3 \in I_3$ cannot both hold (they would force $t + m \in (k^2\gamma + |k(\beta' + n) - j|, 2T_0 - |k(\beta' + n) - j|)$, an interval inside $(0, 2T_0)$, while $|t + m| \ge 1/2 > 2T_0$), so a second form is violated by $\ge |m|/2$ as well. (Quantitatively: if $\ell_2$ is within $|m|/2$ of $I_2$ then $\ell_3 = \ell_2 + 2(t + m)$ is off $I_3$ by $\ge 3|m|/2 - 4T_0 \ge |m|/2$.) Hence $\sum_i e_{p,i} \le 5C_V^4C_D\,(10/(\pi^2N^2m^2))^2$, the sum over $n$ is dominated by the $\le 4|m|/k + 2$ values of $n$ with $|k(\beta' + n) - j| \le 2|m|$ (for larger $|n|$ both $\ell_2, \ell_3$ are off by $\gtrsim k|n|$, tails $\sum(kn)^{-4}$), and $\sum_{m \ne 0}(4|m|/k + 2)m^{-4} \le 14$: the total over the $\le K_0^2$ pieces is $\le 5C_V^4C_D\cdot14\cdot100\,K_0^2\delta^4/\pi^4 \ll \varepsilon^4\gamma^{2/3}$. Negligible.

*(ii) $m = 0$, near terms.* Call $p$ *near at level $s$* if both of its points lie in the convex symmetric body $\mathcal B_s := \{(k, n) \in \mathbb R^2: k^2\gamma + |n - k\beta'| < s\}$, of area $\tfrac83s^{3/2}\gamma^{-1/2} = 4(s/T_0)^{3/2}$. If $p$ is not near at level $t + v$ then one of its points has $k^2\gamma + |k\beta' - j| \ge t + v$, so $\ell_2$ or $\ell_3$ (or $\ell_4, \ell_5$) is violated by $\ge v$. Dyadic shells $v \in [2^a\delta, 2^{a+1}\delta)$, $a \ge 0$, together with the pieces near at level $t + \delta$ (violation $< \delta$, bound $5C_V^4C_D$ each). Take the representative $t \in [-1/2, 1/2)$ (so that the translates $m \ne 0$ of group (i) have $|t + m| \ge 1/2$); for $t < 0$ the levels $t + v$ are lower and every count below is smaller. *Counting lemma*: a convex symmetric body of area $A$ contains at most $A$ pairs $\pm v$ of primitive lattice points (order the primitive points in a half-plane by angle; consecutive pairs have $|\det| \ge 1$; the polygon through $\pm v_1, \dots, \pm v_n$ has $2n$ edges and area $\ge n$; it lies inside the body). So the pieces near at level $t + 2^{a+1}\delta$ number at most $\tbinom{A_a}{2} \le A_a^2/2$ with $A_a = 4\bigl((t + 2^{a+1}\delta)/T_0\bigr)^{3/2} \le 4(1 + 2^{a+1}\delta/T_0)^{3/2}$, as long as the points have $k < K_0$ (true for pieces). With $\delta/T_0 = c'\varepsilon/(3/2)^{2/3} = 0.528\varepsilon$:
$$\sum_{\text{near}} \le 5C_V^4C_D\Bigl[\tfrac12A_{-1}^2 + \sum_{a \ge 0}\tfrac12A_a^2\cdot\frac{2.5}{\pi^2 4^a}\Bigr],\qquad A_a \le 4(1 + 1.06\cdot2^a\varepsilon)^{3/2},\quad A_{-1} \le 4(1 + 0.53\varepsilon)^{3/2}.$$
For $2^a\varepsilon \le 1$: $A_a \le 4\cdot2.06^{3/2} = 11.8$, $A_a^2 \le 139.2$, and $\tfrac12A_{-1}^2 + \tfrac{1.25}{\pi^2}\sum_a 139.2\cdot4^{-a} \le 8(1 + 0.53\varepsilon)^3 + 23.5 \le 33.2$ for $\varepsilon \le 1/8$. For $2^a\varepsilon > 1$ (shells beyond $T_0$): $A_a \le 4(2.06\cdot2^a\varepsilon)^{3/2} = 11.8(2^a\varepsilon)^{3/2}$ while $2^{a+1}\delta \le 1.25T_0$, i.e. $2^a\varepsilon \le 1.2$ (one shell: $\tfrac{1.25}{\pi^2}\cdot139.2\,\varepsilon^3 2^a \le 42\varepsilon^2$); beyond that level the count is bounded by the strip $|k| < K_0$: $A_a \le 4K_0(t + 2^{a+1}\delta) \le 16K_0 2^a\delta = 12.7\cdot2^a\varepsilon$, so a shell costs $\tfrac{1.25}{\pi^2}A_a^2 4^{-a} \le 20.4\,\varepsilon^2$. Only shells with $v \le 4T_0$ (three of them) are of this single-violation kind: for a point with $|k\beta' - j| \ge 4T_0$ (one of the piece's points, $\beta'$-translates $n \ne 0$ included, since $|k(\beta' + n) - j|$ runs over all representatives) both $\ell_2$ and $\ell_3$ are violated by $\ge |k\beta' - j|/2 =: w/2$, and the pieces with $w \in [s, 2s)$ number $\le 8K_0^2s^2$ with the product tail $(2.5\cdot4/(\pi^2N^2s^2))^2 \cdot 5C_V^4C_D$: summed over dyadic $s \ge 4T_0$ this is $\le 5C_V^4C_D\cdot\tfrac{800}{\pi^4}K_0^2\delta^4/(16T_0^2)\cdot\tfrac43 \le 5C_V^4C_D\cdot0.12\,\varepsilon^4$ ($K_0^2\delta^2 = 0.628\varepsilon^2$, $\delta^2/T_0^2 = 0.279\varepsilon^2$). Total over (ii)+(iii): $\le 5C_V^4C_D\bigl(33.2 + 42\varepsilon^2 + 61\varepsilon^2 + 0.12\varepsilon^4\bigr) \le 5C_V^4C_D(33.2 + 104\varepsilon^2)$.

Altogether $\|\tilde D\|_\infty \le C_\infty := 5C_V^4C_D\,(33.2 + 150\varepsilon^2) \le 10\cdot35\cdot C_V^4 \le 1.0\cdot10^3$ for $\varepsilon \le 1/8$, with $C_V = \sup B = 1.2917$ ($C_V^4 = 2.78$) and $C_D = 2$. (The displayed constant in (c) is this bound; it is crude by two orders of magnitude, see Part B: `sup_Dtot` $= 11.7$–$13.2$. Only its finiteness enters (d).)

**Remark 1 (what was missing in h159/h164).** h164 called this step "plausible: Vaaler tails decay like $\delta^2/\mathrm{dist}^2$, regions at spacing $\asymp 1/K_0^2$, off-band sum $O(\varepsilon^2)$". The written proof confirms the shape (the shells beyond $T_0$ contribute $O(\varepsilon^2\log(1/\varepsilon))$), but the main contribution to the sup norm is the $O(1)$ pieces near the point (depth $\le 3$ gives $\le 3$ overlapping pieces, the enlarged body of area $4(1 + O(\varepsilon))^{3/2}$ gives $\le 6$ pieces within one smoothing scale, and the dyadic shells up to $T_0$ give a convergent geometric series). The counting lemma (area $A$ $\Rightarrow$ at most $A$ primitive pairs) is the angular-ordering argument of h164's Lemma F2, used here with area slightly above $4$.

**Remark 2 (half-spaces do not periodise; the interval form is needed).** 7.6.3 and h159 describe the pair majorant as a product of five majorants of *half-spaces* ("$|u| < t - k^2\gamma$, $t \le T_0$: five half-spaces"). A Beurling–Selberg majorant of a half-line $\{w > c\}$ decays only like $1/(N^2(c - w)^2)$ on the wrong side, and the product of the four cone majorants is $\approx 1$ on the whole cone $t > \max(|u| + k^2\gamma, |u'| + k'^2\gamma)$; its periodisation in $t$ (needed because $t$ is a phase mod $1$) then diverges: the copy at $t + m$ carries $\asymp m^2$ lattice points $(j, j')$ in the cone, each damped only by $1/(N^2m^2)$ from the $t \le T_0$ factor. With the *interval* conditions $I_2, \dots, I_5$ of Section 0 (bounds $\pm 2T_0$, implied on the region) every translate $m \ne 0$ violates two forms by $\ge |m|/2$ and the periodisation converges absolutely (group (i) above). The frequency box (0.2) is the same for both descriptions, so nothing else in 7.6 changes; the same remark applies to the singles of 7.6.3 (forms $t$, $du \mp t$: use $du \mp t \in [\mp\ldots]$ intervals of length $\le 2T_0$). This is a correction to the wording, not to any constant.

**Remark 3 (Möbius not needed for pairs).** Indexing the pieces by primitive points removes the Möbius expansion $\sum_{d \mid (k, j)}\mu(d)$ for the pair and triple terms (h164's sign-convention remark). It is still needed for the singles, where the sum over all $j$ for fixed $k$ is periodised in $j$; for pairs the periodisation is in $(t, \beta')$ only. Without this, the unsigned sum of the Möbius-expanded pair terms has sup norm $\asymp K_0$ near $\beta' = 0$ (the nested events of $(d, dj)$, $d < \sqrt{t/\gamma}$), and the sup-norm argument (c) would give only $\|\tilde D\|_2^2 \ll K_0\varepsilon\rho$, which is not $o(\|C_2\|_2^2)$ unless $\varepsilon < 1/K_0$. The primitive indexing is therefore essential to (c), and it is available because of Lemma F3.

## 3. Where it goes in THEOREM_K_26DEC.md

1. **Section 7.6.3, heading:** "(proved modulo Vaaler's construction and the $L^2$ step of Addendum 2)" $\to$ "(proved modulo Vaaler's construction; the $L^2$ step is Lemma L, [h169](../gap/h169/LEMMA.md))".
2. **Section 7.6.3, paragraph *Pairs and triples*:** replace "five half-spaces in the forms $u \mp t$, $u' \mp t$, $t$, all with unit coefficients, no tilt. Product of five Vaaler majorants, sum minus $4$ for the minorant; periodising over all $(j, j')$ reproduces the pair indicator exactly because the widths are below $1/2$ and no non-neighbour pairs overlap." by "five interval conditions $t \in [0, T_0]$, $u \mp t \in [\ldots]$, $u' \mp t \in [\ldots]$ of length $\le 2T_0$ (Lemma L, Remark 2: half-space majorants would not periodise in $t$); pieces indexed by primitive Farey-neighbour pairs, so $\binom N2 = \sum_p\mathbf 1_{R_p}$ exactly by Lemma F3 and no Möbius expansion is needed (Remark 3); majorant $\prod_{i \le 5}V_i^+$, minorant $\prod V_i^+ - \sum_i(V_i^+ - V_i^-)\prod_{l \ne i}V_l^+$ (not 'sum minus 4', which is not integrable over the torus)". Keep "Frequencies $|r| \le 5/\delta$, $|R| \le 2(k + k')/\delta \le 4K_0/\delta$" (unchanged, now derived from the zonotope (0.2)).
3. **Section 7.6.3, display $L^1(\tilde P) \le 4.2K_0/\varepsilon$:** replace by
   $$\mathcal L(\tilde P) \le |B|^{1/2}\bigl(\|C_2\|_2 + \|\tilde D\|_2\bigr) = \bigl(1.77 + O(\sqrt\varepsilon)\bigr)K_0/\varepsilon \le 4.2\,K_0/\varepsilon\quad(\varepsilon \le \varepsilon_0),$$
   "with $\|C_2\|_2^2 = \int\binom N2 + 6\int\binom N3 = 0.02151\,\gamma^{1/3}$ exactly ($C_2^2 = C_2 + 6C_3$), $\|\tilde D\|_2^2 \le \|\tilde D\|_\infty\|\tilde D\|_1 \le C_\infty c_E\varepsilon\rho$ (Lemma L (b), (c)); triples $\le (0.30 + O(\sqrt\varepsilon))K_0/\varepsilon$." Delete the sentence "The bound on $\|\tilde P - \binom N2\|_2^2$ uses the sup-norm … written in outline only (Addendum 2)."
4. **Status table, row "Farey route $L^1$ bookkeeping":** "proved modulo Vaaler (recalled) and the $L^2$ sup-norm step (outline, Addendum 2); constants fixed by h164" $\to$ "proved modulo Vaaler (recalled); $L^2$ step written out in Lemma L (h169): pairs $(1.77 + O(\sqrt\varepsilon))K_0/\varepsilon$, triples $0.30$; constants of h164 ($4.2$) recovered as the uniform bound for $\varepsilon \le \varepsilon_0$".
5. **Status table, row "Theorem K … (Farey route)":** "proved modulo the pair $(1/6, 2/3)$, Vaaler's construction and the written form of the $L^2$ step" $\to$ "proved modulo the pair $(1/6, 2/3)$ and Vaaler's construction (both recalled)".
6. **Open item 8:** mark closed: "Written out as Lemma L (h169, 05:20 UTC): $\|\tilde D\|_\infty \le C_\infty$ by dyadic shells around the point with the counting lemma (area $A$ $\Rightarrow$ at most $A$ primitive pairs); two corrections to the wording of 7.6.3 (interval conditions in place of half-spaces, primitive indexing in place of Möbius for the pairs), no change of range."
7. **Addendum 2, last sentence** "and the written form of the $L^2$ step (open item 8)" $\to$ delete; add *Addendum 3* pointing to Lemma L.
8. **Section 7.6.5 / the header paragraph listing the Farey range inputs:** drop "and the $L^2$ sup-norm step" from the input list.

Also for `GAP_25DEC.md` section 197/200 summaries and `PLAN_GAP_25DEC.md`: the Theorem K label becomes "proved modulo the pair $(1/6, 2/3)$ and Vaaler (recalled)". The range stays $\eta < 1/27$.

## 4. Numerical check (`l2lemma_check.py`, `l2lemma_check.json`)

Beurling's function (`beurling`): $\sup B = 1.29169$, $\sup_y(B(y) + B(-y)) = 2.0000$, $\max_{|y| \ge 1}(B(y) - \operatorname{sgn}y)\pi^2y^2 = 1.207$, $\int(B - \operatorname{sgn}) = 1.000$ (numerical, on $[-30, 30]$).

Part A ($\gamma = 10^{-6}$, $2\cdot10^6$ grid points in $\beta'$, exact in $t$, units $\gamma^{1/3}$; `momentsA_1e-6`):

| $\int N$ | $\int C_2$ | $\int C_2^2$ | $\int C_2 + 6\int C_3$ | $\int C_3$ | union | $\rho$ | depth $4$ points |
|---|---|---|---|---|---|---|---|
| $0.637266$ | $0.019743$ | $0.021498$ | $0.021498$ | $0.0002925$ | $0.617816$ | $0.692555$ | $0$ |

The identity (0.1) holds to machine precision on the grid; the measures agree with 7.6.2 ($0.63727$, $0.01974$, $0.00029$, $0.61782$, $c' = 0.69254$). At $\gamma = 10^{-3}$ (`momentsA_1e-3`, $4\cdot10^5$ points): $\int C_2 = 0.019151$, $\int C_3 = 0.000189$, $\int C_2^2 = 0.020287$: the finite-$\gamma$ values used for Part B.

Part B ($\gamma = 10^{-3}$: $K_0 = 11.447$, $T_0 = 0.13104$, $\rho = 0.069254$; grid $512 \times 8192$ in $(t, \beta')$, which resolves the box $|r| \le 5N$, $|R| \le 4NK_0$ for $\varepsilon \ge 0.3$; $100$ pieces with $\beta'$-translates; the FFT of the grid function gives the coefficients; `smoothed_eps_*`):

| quantity | $\varepsilon = 0.6$ ($N = 24.1$) | $\varepsilon = 0.3$ ($N = 48.1$) |
|---|---|---|
| $\max\lvert C_2 - \binom N2\rvert$ (pieces vs. independent depth count) | $0$ | $0$ |
| $\min(\tilde P - C_2)$, $\min(C_2 - \tilde P^-)$ | $> 0$, $> 0$ | $> 0$, $> 0$ |
| $\int C_2 / u$, $\int C_2^2/u$ (grid) | $0.01869$, $0.01978$ | same |
| $\int\tilde P/u$, $\|\tilde P\|_2^2/u$ | $0.2009$, $0.2618$ | $0.0892$, $0.1026$ |
| $\|\tilde P - C_2\|_1/(\varepsilon\rho)$, $\|\tilde D\|_1/(\varepsilon\rho)$ ($= c_E$) | $0.438$, $1.30$ | $0.339$, $0.864$ |
| $\sup\tilde D$, $\sup\tilde P$ | $13.2$, $4.22$ | $11.7$, $4.45$ |
| energy of the FFT outside the box $B$ | $2.6\cdot10^{-11}$ | $7.7\cdot10^{-15}$ |
| $\lvert B\rvert$: formula $80N^2K_0$ / grid count | $530\,385$ / $530\,923$ | $2\,121\,539$ / $2\,119\,767$ |
| $\mathcal L(\tilde P)$ measured, in units $K_0/\varepsilon$ | $0.666$ | $0.377$ |
| Cauchy–Schwarz bound $\sqrt{\lvert B\rvert\,\|\tilde P\|_2^2}$, units $K_0/\varepsilon$ | $6.18$ | $3.87$ |
| $\sqrt{\lvert B\rvert\,\|C_2\|_2^2}$, units $K_0/\varepsilon$ (the $\varepsilon \to 0$ constant) | $1.70$ | $1.70$ |
| largest $\lvert r\rvert$, $\lvert R\rvert$ with a coefficient $> 10^{-9}$ (box: $5N$, $4NK_0$) | $256^\ast$, $662$ ($120$, $1102$) | $182$, $1192$ ($241$, $2204$) |

$^\ast$ the $t$-grid is not periodised in $t$ (tails of order $N^{-2}$ at $t = 0^+$ vs $1^-$ differ), which leaves $10^{-9}$-size leakage up to the Nyquist frequency; its energy fraction is $10^{-11}$. The spectrum in $\beta'$ stays well inside the box because the pieces with $k + k'$ near $2K_0$ have tiny regions.

Reading: (1) the pieces reproduce $\binom N2$ exactly (Lemma F3, no Möbius); (2) majorant and minorant bracket $C_2$ everywhere on the grid; (3) the smoothing error is $\approx 0.35\,\varepsilon\rho$ (majorant) and $c_E \approx 0.9$–$1.3$ for $\tilde D$; (4) $\sup\tilde D \approx 12$, two orders below the crude $C_\infty$ and consistent with a handful of near pieces at $C_V^5 = 3.6$ each; (5) the spectrum is inside the box (0.2) and $|B| = 80N^2K_0$ is the right count; (6) the true coefficient $L^1$ is $0.38$–$0.67\,K_0/\varepsilon$, the Cauchy–Schwarz bound $3.9$–$6.2\,K_0/\varepsilon$ at these large $\varepsilon$ and $1.77\,K_0/\varepsilon$ in the limit: the order $K_0/\varepsilon$ of 7.6.3 is confirmed from both sides, and Cauchy–Schwarz loses about a factor $10$ at $\gamma = 10^{-3}$.

## 5. Labels

- Lemma L (a), (d), (e): **proved** given the measures (computed) and Vaaler's construction (recalled).
- Lemma L (b): **proved in order** (band volume), constant $c_E$ computed (Part B, h159, h164).
- Lemma L (c): **proved** with an explicit (crude) constant; the counting lemma is the angular-ordering argument already in h164.
- Remarks 2 and 3: corrections to the *wording* of 7.6.3 (half-spaces $\to$ intervals; Möbius $\to$ primitive indexing for pairs); no constant or range changes.
- Not done: Vaaler's optimal torus construction (I used the periodised Beurling–Selberg functions, which have the same degree and $\int(V^+ - V^-) = 2/N$; Vaaler's gives $2/(N + 1)$); a referee pass.
