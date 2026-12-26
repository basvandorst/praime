# The vertices of the integer hull under a hyperbola: the exact constant at every $N$ on part of the range, and a reduction of the rest to one exponential sum

**Abstract.** Let $V(N)$ be the number of vertices of the lower convex hull of the lattice points $(x, \lfloor N/x\rfloor + 1)$, $N^{1/3} < x \le N^{1/2}$. The full integer hull of $\{xy \ge N\}$ is known to have order $N^{1/3}\log N$ vertices (Balog and Bárány, 2026); in a companion manuscript [ref] we showed $V(N) \sim c'N^{1/3}\ln(N^{1/6})$ for almost every $N$ with an explicit constant $c' = 0.692543\ldots$. We prove that on the blocks $X < x \le 2X$ with $X = N^{1/3 + \eta}$, $0 \le \eta < 1/27$, the asymptotic with the exact constant holds at *every* integer $N$, with a power saving, modulo two classical inputs: the exponent pair $(1/6, 2/3)$ and Vaaler's trigonometric approximation. The proof rests on an exact closed form for the local vertex condition, $\{N/x\} \ge 1 - \min_{k \ge 1}(k^2N/x^3 + \|kN/x^2\|)$, which turns the vertex event into a bounded-depth union of triangles indexed by primitive Farey points. For the remaining blocks we prove a reduction, modulo Huxley's lattice-point theorem, a Fresnel-integral law for the passages of small Farey denominator (derived and confirmed numerically) and, on the top block, one computed lemma: the deviation of the block count from its deterministic main term equals, up to an error $O(N^{1/3 - \delta + \varepsilon})$ at every $N$, $\delta = \min(0.0184, \eta/4)$, an explicit sum over Farey cell passages of denominator $k \le 1.14\,XN^{-1/3}$, whose Fourier form (written out with its error for $X > N^{5/12}$) is a single exponential sum with phases $2m\sqrt{N(nk + j)/k}$ and weights that are additive-character sums along the passages (with a quadratic phase correction on the passages of small denominator). The asymptotic with the exact constant at every $N$ on the top of the range is equivalent to this sum being $o(N^{1/3})$. The sum lies in a regime where the phase derivative exceeds the length of the sum at every order, and we explain why no method of the van der Corput, exponent-pair, Kloosterman, large-sieve or lattice-point families applies to it. Numerically the sum shows square-root cancellation at every $N$ tested.

## 1. Introduction

### 1.1 The problem

Let $N$ be a positive integer and consider the lattice points on or above the hyperbola $xy = N$ in the band

$$z < x \le A,\qquad z = \lfloor N^{1/3}\rfloor,\quad A = \lfloor N^{1/2}\rfloor,$$

one point per abscissa: $b^+(x) = (x, \lfloor N/x\rfloor + 1)$. These are the lowest lattice points strictly above the curve. Let $V(N)$ be the number of strict vertices of their lower convex hull (collinear points are not vertices), and let $L_x(N) \in \{0, 1\}$ be the indicator that $b^+(x)$ is such a vertex, so that $V(N) = \sum_{z < x \le A}L_x(N)$.

The integer hull of $\{xy \ge N\}$ has been studied recently. Alcántara, Blanco, Criado and Santos (arXiv 2501.19193, 2025) prove that it has between $2N^{1/3} - 2$ and $CN^{1/3}(\log_2N + 2)$ vertices, $C = 8.205$, and find the next vertex in $O(\log N)$ operations; Balog and Bárány (arXiv 2602.06897, 2026) prove that the number of vertices is of order $N^{1/3}\log N$, with two-sided bounds uniform in $N$, and the same for the hull restricted to $[1, N^{2/3}]^2$ and for the area between the hull and the hyperbola; their upper bound covers each dyadic range of $x$ by one convex set of area below $N$ with $\ll N^{1/3}$ hull vertices, and their Lemma 3.1 places every vertex in the strip $N \le xy \le N + 2N^{1/3}$. Both are order-of-magnitude statements at every $N$. For the disc, Balog and Deshouillers determined the vertex count on average over the radius, with a constant $I = 2.712521697793\ldots$ given by an explicit integral [reference to be completed].

For the hyperbola, an asymptotic with a constant is available at almost every $N$ only, from the companion manuscript [ref]. Writing $\gamma_x = N/x^3$, the *vertex law* proved there states

$$V(N) = \mu(N)\,(1 + o(1)),\qquad \mu(N) = c'N^{1/3}\ln(A/z),\qquad c' = \frac{2^{4/3}I}{\pi^2} = 0.692543094\ldots,$$

for almost every $N$, with local vertex density $c'N^{1/3}/x = c'\gamma_x^{1/3}$ per unit $x$. We are not aware of an asymptotic with a constant at every $N$: the standard tools give the order of magnitude at every $N$ and the constant on average, as in the lattice-point problems from which this one descends.

### 1.2 Results

Throughout, a *block* is $X < x \le 2X$ with $X = N^{1/3 + \eta}$, $0 \le \eta \le 1/6$. In the logarithmic measure of the band ($\ln x$ from $\tfrac13\ln N$ to $\tfrac12\ln N$) the blocks with $\eta$ in an interval of length $\ell$ carry a share $6\ell$ of $\mu(N)$.

The first result is an exact description of the vertex condition. Let $\alpha_x = \{N/x\}$, $\beta'_x = \{N/x^2\}$, $\gamma_x = N/x^3$. Then (Theorem 3.2 below), outside the divisor set of Lemma 2.3 (at most $2.41\,XN^{-1/3}(d(N-1) + d(N) + d(N+1))$ values of $x$ per block),

$$L_x(N) = \mathbf 1\Bigl[\alpha_x \ge 1 - \min_{k \ge 1}\bigl(k^2\gamma_x + \|k\beta'_x\|\bigr)\Bigr].$$

The minimum is attained at some $k^{\ast} \le K_0 := (3/2)^{1/3}\gamma^{-1/3} = 1.1447\,\gamma^{-1/3}$ and is at most $T_0 := (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3}$ (Lemma 3.4, by Minkowski's theorem). The mean of the indicator over the torus is the *exact vertex density*

$$\rho(\gamma) = \int_0^1\min_{k \ge 1}\bigl(k^2\gamma + \|k\beta\|\bigr)\,d\beta,\qquad \gamma^{-1/3}\rho(\gamma) \to c'\quad(\gamma \to 0),$$

so the constant $c'$ has an elementary integral representation.

**Theorem K.** Let $X = N^{1/3 + \eta}$ with $0 \le \eta < 1/27$. Then for every integer $N$ and every $\varepsilon > 0$,

$$\sum_{X < x \le 2X}L_x(N) = \sum_{X < x \le 2X}\rho(\gamma_x)\,\bigl(1 + O(N^{-\delta'})\bigr),\qquad \delta' = \frac1{45} - \frac{3\eta}5 - \varepsilon,$$

with the implied constant depending on $\varepsilon$ only. The proof uses two recalled inputs: the exponent pair $(1/6, 2/3)$ with its derivative conditions, and Vaaler's majorant and minorant. The exceptional set of the local model costs nothing: it is a divisor set (Lemma 2.3, proved), of relative size $N^{-(1/3 - \eta) + \varepsilon}$.

Since $\rho(\gamma_x)/(c'\gamma_x^{1/3}) \to 1$ uniformly on the block when $\eta > 0$, this is the asymptotic $c'N^{1/3}\ln 2$ with the exact constant at every $N$ (no exceptional set of $N$), on $N^{1/3 + \varepsilon} < x \le N^{1/3 + 1/27}$: a share $6/27 = 22.2$ % of $\mu(N)$. With Bourgain's exponent pair $(13/84, 55/84)$ the range is $\eta < 8/189$, with Huxley's $(32/205, 269/410)$ it is $0.0417$, and for a general pair $(k, l)$ it is $\eta < (1 - k - l)/(3(1 - k + l))$; under the exponent-pair conjecture $(\varepsilon, 1/2 + \varepsilon)$ the range is $\eta < 1/9$, i.e. $X \le N^{4/9 - \varepsilon}$, two thirds of the band. At the bottom block ($\eta = 0$) the Farey route gives the relative error $O(N^{-1/45 + \varepsilon})$, and the discrepancy route with $O(1)$ linear pieces (Remark 4.6) gives $O(N^{1/3 - 1/21 + \varepsilon})$; the main term $\sum_{z < x \le 2z}\rho(\gamma_x)$ is the block's deterministic finite-size value, $1.24$–$1.26$ times $c'N^{1/3}\ln 2$ at $N = 10^9$–$10^{10}$.

The second result is a reduction for the rest of the band. Let $\psi(u) = u - \lfloor u\rfloor - 1/2$ and $e(t) = \exp(2\pi it)$.

**Theorem R.** For every integer $N$ and every block with $(2N)^{1/3} < X \le \sqrt N$,

$$\sum_{X < x \le 2X}L_x(N) - \sum_{X < x \le 2X}\rho(\gamma_x) = -\,C_{\rm nar}(N; X) + E(N; X),\qquad |E| \ll N^{1/3 - \min(0.0184,\ \eta/4) + \varepsilon},$$

where $C_{\rm nar}$ is the *narrow-passage sum* of Definition 7.1, an explicit sum of $\asymp N^{1/3}$ passage sums of root-mean-square size about $1$. The error bound uses three inputs: Huxley's lattice-point theorem (2003; the exponent $131/416$); the Fresnel closed form (6.1) for the resolved passages, which is derived from the local law of Proposition 6.2 by a Riemann sum and confirmed under registered predictions but not proved with an explicit error (Proposition 6.3 and the remainder term $0.06N^{1/2}X^{-1/2}$ depend on it); and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4). The exceptional set of the local model is the divisor set of Lemma 2.3 (proved), below $N^{\eta + \varepsilon}$ on every block.

**Theorem N (open).** For every integer $N$ and every block with $X = N^{1/3 + \eta}$, $\eta > 0$,

$$C_{\rm nar}(N; X) = \sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum_{\substack{j \bmod k\\ (j, k) = 1}}\ \sum_nw_{m,k}(j; n)\,e\Bigl(2m\sqrt{N(nk + j)/k}\Bigr) = o\bigl(N^{1/3}\bigr),$$

with $k_1 = 0.44\,\gamma^{-1/6}$, $K_0 = 1.14\,\gamma^{-1/3}$, and weights $w_{m,k}(j; n) = \sum_{x \in I}e(-mjx/k + m\,q(x - x_\ast))$ over explicit sets $I$ of $\approx 0.88\,\gamma^{-2/3}/k$ integers, each a union of at most three runs (Section 6.1); here $q$ is the quadratic correction of Proposition 6.2, and for $k \ge 0.39K_0$ the weights are additive-character sums $\sum_{x \in I}e(-mjx/k)$ up to a relative error $O(|m|\gamma^{1/3})$ (Section 7.2).

By Theorem R, the asymptotic with the exact constant at every $N$ on a block with $\eta > 1/27$ is equivalent to Theorem N on that block, modulo the inputs of Theorem R. Theorem N uniformly over the band, together with Theorem K, would give $V(N) = \mu(N)(1 + o(1))$ at every integer $N$.

### 1.3 What is new

The exact closed form of the vertex condition (Theorem 3.2) and the integral for $c'$ are elementary; we have not found them in print, but we have not searched for them systematically. The Farey route of Section 4 is a new assembly: the complement of the vertex event is an exact union of at most three untilted triangles indexed by primitive Farey points, so that the exponential sums are paid once, through an $L^1$ norm, instead of twice through a square root as in the discrepancy approach. The three-term identity of Section 5 is elementary; what it achieves is to isolate, in $C_{\rm nar}$, the one piece of the single-$N$ fluctuation for which no bound exists, after proving that the other pieces are small on their own. The object left over is new in kind: its phases $2m\sqrt{N(nk + j)/k}$ lie in what we call the random regime, where the derivative of the phase exceeds the length of the sum at every order; it is the $n$-side of a Voronoi-type series sampled at Farey points, at a single argument. We know no result in print on sums of this type.

### 1.4 Labels

Every statement carries one of the labels *proved* (complete here), *proved modulo (named input)* (complete given a named classical theorem or a named computed lemma), *derived* (a valid argument from a statement whose own status is weaker, such as a measured law), *computed* (a number from a script listed in Appendix B), *registered* (predicted in a hashed file before the data were seen), or *open*. Where a numerical statement was reproduced by a second independent code this is said; the others rest on one code.

## 2. Setting and locality

### 2.1 Notation

Band $z < x \le A$; points $b^+(x) = (x, \lfloor N/x\rfloor + 1)$; lower convex hull; strict vertices. Block $[X, 2X]$, $X = N^{1/3 + \eta}$, $0 \le \eta \le 1/6$, with $\asymp X$ points. Local parameters at $x$:

$$\alpha_x = \{N/x\}\ (\text{the offset}),\qquad \beta_x = N/x^2 = B_x + \beta'_x,\ \beta'_x = \{N/x^2\}\ (\text{the slope residue}),\qquad \gamma_x = N/x^3\ (\text{the curvature}).$$

On a block $\gamma \asymp N/X^3 = N^{-3\eta}$, varying by a factor $8$, with $d\gamma/dx = -3\gamma/x$. The *locality radius* is $R(x) = 2x^{3/2}/\sqrt N = 2/\sqrt{\gamma_x}$, the *local window* $R_{\rm loc}(x) = 2.1x^{3/2}/\sqrt N + 1$ (Lemma 2.1), and the *model window* half-width $W = 1.5R + 3 \ge R_{\rm loc}$. $\|t\|$ is the distance to the nearest integer.

### 2.2 Locality

**Lemma 2.1 (edge length; proved).** Let $\ell$ be the $x$-length of a hull edge with right endpoint at abscissa $b$. Then $\ell \le 2b^{3/2}/\sqrt N$. Consequently $b^+(x)$ is a strict vertex of the global lower hull if and only if it is a strict vertex of the lower hull of $\{b^+(x') : |x' - x| \le R\}$, for any $R \ge 2.1\,x^{3/2}/\sqrt N + 1$ and $x \ge 8$.

*Proof.* The edge joins $b^+(a), b^+(b)$, $a < b$, $\ell = b - a$, midpoint $m$. Every point of $\{xy \ge N + 1\}$ lies on or above the edge, so $b^+(m)$, of height at most $N/m + 1$, does. The chord of the convex function $N/x$ over $[a, b]$ exceeds the function at the midpoint by at least $\min f''\cdot\ell^2/8 = N\ell^2/(4b^3)$, and the chord of the two lattice points lies above the chord of the curve. Hence $N/m + 1 \ge N/m + N\ell^2/(4b^3)$, i.e. $\ell \le 2b^{3/2}/\sqrt N$. If $b^+(x)$ is not a global vertex it lies on or above a global edge whose endpoints are within $R$ of $x$, so it is not a strict local vertex; if it is a global strict vertex, the local hull lies above the global one and touches it at $x$, and a local edge through $x$ would force the global hull to be affine across $x$. $\square$

Check: local against global vertex status, $0$ mismatches of $2945$ at $N = 10^7$ (every $x$) and of $2000$ random $x$ at $10^8$; the maximal edge length per $x$-octave divided by $x^{3/2}/\sqrt N$ is $1.72$–$1.95$ against the bound $2$.

### 2.3 The local model

**Lemma 2.2 (parametrisation; proved, exceptional set bounded by Lemma 2.3, proved).** For $|k| \le W$,

$$\frac N{x + k} = (n + \alpha) - k\beta + k^2\gamma - k^3\delta + \dots,\qquad n = \lfloor N/x\rfloor,\ \delta = N/x^4 .$$

The affine part $n - kB$ of the local heights does not change the vertex set, and the remainder after the quadratic term is $\ll X^{1/2}N^{-1/2}$ on the block. Define

$$\Phi(\alpha, \beta'; \gamma) = \text{the strict-vertex indicator at } k = 0 \text{ of the lower hull of } \{(k, \lfloor\alpha - k\beta' + k^2\gamma\rfloor) : |k| \le W\}.$$

Then $L_x(N) = \Phi(\alpha_x, \beta'_x; \gamma_x)$ for all $x$ in the block outside an exceptional set $E_X(N)$, and the exceptional set is a divisor set:

$$|E_X(N)| \le 2.41\,XN^{-1/3}\bigl(d(N - 1) + d(N) + d(N + 1)\bigr)$$

(Lemma 2.3 below, proved from the exact remainder $-k^3\gamma/(x + k)$, Theorem 3.2 and Lemma 3.4 alone). Relative to the block mean $\asymp N^{1/3}$ this is $N^{-(1/3 - \eta) + \varepsilon}$, below every error term in this paper. In exact integer arithmetic the mismatch rate between $L_x$ and $\Phi$ is at most $4\cdot10^{-3}$ per $x$ on blocks at $N = 10^8$, $10^9$ with $X^2/N$ from $0.001$ to $0.9$, and does not grow with $X^2/N$; Section 3.5 describes the fine structure (one tie per divisor and side at most).

**Lemma 2.3 (the exceptional set).** Write $\rho_k = N/(x + k) - (n + \alpha - kB - k\beta' + k^2\gamma)$ for the remainder of the quadratic expansion, where $n = \lfloor N/x\rfloor$ and $N/x^2 = B + \beta'$; then $\rho_k = -k^3\gamma/(x + k)$ exactly. Let $K_1 = 1.2006\,\gamma_x^{-1/3}$ (so $K_1^3\gamma < 2$ and $K_1 > K_0$) and suppose the local window $R_{\rm loc}(x) = 2.1x^{3/2}N^{-1/2} + 1$ of Lemma 2.1 satisfies $R_{\rm loc} \le x/10$ and lies inside the band (true throughout the band for $N \ge 2.2\cdot10^5$). If $L_x(N) \ne \Phi(\alpha_x, \beta'_x; \gamma_x)$, there is an integer $1 \le k \le K_1$ with $(x - k) \mid N$, $(x - k) \mid (N - 1)$ or $(x + k) \mid (N + 1)$. Consequently $|E_X(N)| \le K_1(2X)(d(N-1) + d(N) + d(N+1)) = 2.4012\,XN^{-1/3}(d(N-1) + d(N) + d(N+1))$ on every block, and $|E(N)| \le 2.41\,N^{1/6}(d(N-1) + d(N) + d(N+1))$ on the band.

*Proof.* We use Theorem 3.2 and Lemma 3.4 below, which concern the model indicator $\Phi$ alone and do not depend on this lemma; $m_W(\beta') = \min_{1 \le k \le W}(k^2\gamma + \|k\beta'\|)$ is the quantity of Theorem 3.2. When $\gamma \ge 1/2$ (the first $26$ % of the bottom block, $x < (2N)^{1/3}$) Lemma 3.4 is not available, but then $k^2\gamma \ge 2$ for $k \ge 2$, so the minimiser is $k_0 = 1$ and every inequality below that is needed for $k \ge 2$ holds trivially ($(10/11)k^2\gamma \ge 1.82 > 1$); we assume $\gamma < 1/2$ from now on. Exact heights are $H_k = n - kB + \hat h_k$, $\hat h_k = \lfloor u_k + \rho_k\rfloor$, $u_k = \alpha - k\beta' + k^2\gamma$; the model heights are $n - kB + \lfloor u_k\rfloor$. Say $k$ *flips* if $\hat h_k \ne \lfloor u_k\rfloor$. Since $\{u_k + \rho_k\} = \{N/(x+k)\} = (N \bmod (x+k))/(x+k)$ and $|\rho_k| \le k^3\gamma/(x + k) < 2/(x+k)$ for $|k| \le K_1$: for $k > 0$ ($\rho_k < 0$) a flip means $N \bmod (x+k) = x + k - 1$, i.e. $(x+k) \mid (N+1)$; for $k = -j < 0$ ($\rho_{-j} > 0$) a flip means $N \bmod (x - j) \in \{0, 1\}$, i.e. $(x-j) \mid N$ or $(x-j) \mid (N-1)$. Assume no offset $1 \le |k| \le K_1$ flips; we show $L_x = \Phi$. Write $w_k = \{k\beta'\}$, $n_k = \lfloor k\beta'\rfloor$, so for $k \ge 1$, $\hat h_k = \hat G_k - n_k$ and $\hat h_{-k} = \hat F_k + n_k$ with $\hat G_k = \lfloor\alpha + k^2\gamma - w_k + \rho_k\rfloor$, $\hat F_k = \lfloor\alpha + k^2\gamma + w_k + \rho_{-k}\rfloor$, and $G_k, F_k$ the same without $\rho$. By Lemma 2.1, $L_x = 1$ iff $k\hat h_{-j} + j\hat h_k \ge 1$ for all $1 \le j, k \le R_{\rm loc}$ (chord test).

(a) $\Phi = 0$. Then $\alpha < 1 - m_W(\beta')$, so for a minimiser $k_0 \le K_0 < K_1$ (Lemma 3.4), $G_{k_0} + F_{k_0} \le 0$ (the necessity half of Theorem 3.2). As $\pm k_0$ do not flip, $\hat h_{k_0} + \hat h_{-k_0} = G_{k_0} + F_{k_0} \le 0$: the pair $(k_0, k_0)$ fails the chord test, and $L_x = 0$.

(b) $\Phi = 1$. Then $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for all $1 \le k \le W$, hence for all $k \le R_{\rm loc} \le W$, and $\alpha \ge 1 - 1.3104\gamma^{1/3}$ (Lemma 3.4). The sufficiency half of Theorem 3.2 gives $F_j \ge 1$ and $G_k \ge 0$ for all $1 \le j, k \le W$. Since $\rho_{-j} > 0$ only raises a floor, $\hat F_j \ge F_j \ge 1$. For $k \le K_1$, $k$ does not flip, so $\hat G_k = G_k \ge 0$. For $K_1 < k \le R_{\rm loc} \le x/10$ we need $\alpha + k^2\gamma - w_k - k^3\gamma/(x+k) \ge 0$; with $w_k < 1$ and $k/(x+k) \le 1/11$ it suffices that $\alpha \ge 1 - (10/11)k^2\gamma$, which holds because $(10/11)k^2\gamma \ge (10/11)K_1^2\gamma = 1.3104\gamma^{1/3}$. Hence for all $1 \le j, k \le R_{\rm loc}$,
$$k\hat h_{-j} + j\hat h_k = k\hat F_j + j\hat G_k + (kn_j - jn_k) = k\hat F_j + j\hat G_k + jw_k - kw_j \ge k(1 - w_j) + jw_k > 0,$$
an integer, hence $\ge 1$: $L_x = 1$.

(c) A mismatch therefore forces one of the three divisibilities at some $1 \le k \le K_1(x) \le K_1(2X)$; each divisor of $N$ or $N - 1$ in $[X - K_1(2X), 2X]$ and each divisor of $N + 1$ in $[X, 2X + K_1(2X)]$ accounts for at most $K_1(2X)$ values of $x$. With $K_1(2X) = 2.4012\,XN^{-1/3}$ the block bound follows, and $\sum X \le \sqrt N$ over the dyadic blocks gives the band bound. $\square$

The proof uses no exponent pair and no discrepancy estimate. At the two ends of the band the hull is truncated and the window of the lemma leaves the band; this changes at most $1.15N^{1/6} + 4$ values of $L_x$ (in practice one, the last point), below every error term. A registered check at seven $N$ up to $2\cdot10^{11}$ (including $d(N) = 1248$ and $d(N-1) = 1248$), $28$ blocks, found $277$ mismatches, every one at a divisor of $N$ or $N - 1$ at distance exactly the deciding offset, with the bound met by a factor $10^2$ to $10^5$.

$\Phi$ is well defined on the torus $(\alpha, \beta') \in (\mathbb R/\mathbb Z)^2$: $\alpha \to \alpha + 1$ shifts all heights by $1$ and $\beta' \to \beta' + 1$ shifts the height at $k$ by $-k$, both affine.

## 3. The boundary function

Fix $(\beta', \gamma)$ and write $h_k(\alpha) = \lfloor\alpha + c_k\rfloor$, $c_k = -k\beta' + k^2\gamma$, so $h_0 = 0$ on $[0, 1)$. With $d_k = h_k - h_0$, the point $0$ is a strict vertex of the lower hull iff

$$\min_{k > 0}\frac{d_k}k > \max_{j > 0}\frac{-d_{-j}}j .\tag{3.1}$$

### 3.1 One interval

**Lemma 3.1 (proved).** For fixed $(\beta', \gamma)$ the vertex status at $0$ is non-decreasing in $\alpha \in [0, 1)$. Hence $\{\alpha : \Phi = 1\} = [a(\beta'), 1)$ for a function $a(\beta') \in [0, 1]$: one cyclic interval with the fixed endpoint $1 \equiv 0$.

*Proof.* Each $h_k$, $k \ne 0$, is non-decreasing on $[0, 1)$, jumping by $1$ once, at $\alpha = 1 - \{c_k\}$, or not at all. The left side of (3.1) is non-decreasing in each $d_k$, $k > 0$, and the right side non-increasing in each $d_{-j}$, so the truth value of (3.1) passes at most once, from false to true. $\square$

Check: $1140$ random sections, each with exactly one upward jump. The mean interval length $1 - \mathbb E_{\beta'}a$ is $0.1137, 0.05103, 0.024532$ at $R = 30, 100, 300$ against $c'\gamma^{1/3} = 0.1139, 0.05103, 0.024531$.

### 3.2 The exact formula

**Theorem 3.2 (proved).** Let $m_W(\beta') = \min_{1 \le k \le W}(k^2\gamma + \|k\beta'\|)$. Then for every $\beta'$ and every $\gamma > 0$,

$$a(\beta') = 1 - m_W(\beta'),$$

i.e. the vertex set in $\alpha$ is $[1 - m_W(\beta'), 1)$. For $\gamma < 1/2$ it is never empty.

*Proof.* Write $w_k = \{k\beta'\}$, $n_k = \lfloor k\beta'\rfloor$, so $h_k = \lfloor\alpha + k^2\gamma - w_k\rfloor - n_k$ and $h_{-k} = \lfloor\alpha + k^2\gamma + w_k\rfloor + n_k$. The vertex condition is $k\,h_{-j} + j\,h_k \ge 1$ for all $1 \le j, k \le W$.

*Necessity.* The pair $(k, k)$ requires $\lfloor t - w_k\rfloor + \lfloor t + w_k\rfloor \ge 1$ with $t = \alpha + k^2\gamma$ (the $n_k$ cancel). For $t < 1$ the first floor is $0$ iff $t \ge w_k$ and the second is $1$ iff $t + w_k \ge 1$, so the sum is $\ge 1$ iff $t \ge \max(w_k, 1 - w_k) = 1 - \|k\beta'\|$. Hence a vertex at $\alpha$ forces $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for every $k \le W$.

*Sufficiency.* Let $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for all $k \le W$. Put $F_j = \lfloor\alpha + j^2\gamma + w_j\rfloor$, $G_k = \lfloor\alpha + k^2\gamma - w_k\rfloor$. Case analysis on $w_j \lessgtr 1/2$ gives $F_j \ge 1$ and $G_k \ge 0$. Then, using $kn_j - jn_k = jw_k - kw_j$,

$$k\,h_{-j} + j\,h_k = kF_j + jG_k + jw_k - kw_j \ge k(1 - w_j) + jw_k > 0,$$

and an integer $> 0$ is $\ge 1$. $\square$

Check: $\max|(1 - a) - m_W| \le 6\cdot10^{-14}$ on $32\,000$ sections at $R = 10$–$300$ (floating-point noise).

Theorem 3.2 makes $a$ one minus a minimum of finitely many continuous piecewise-linear functions of $\beta'$ with integer slopes $\pm k$; in $\gamma$ it is concave and piecewise linear.

**Corollary 3.3 (the deciding offset; proved).** On a linear piece of $a$, $a(\beta') = 1 - k_0^2\gamma - \|k_0\beta'\|$ for the minimising $k_0 =: |k^{\ast}|$, so $|a'| = |k^{\ast}|$ there, and $\gamma k^{\ast 2} \le 1 - a(\beta')$ for every $\beta'$.

The natural guess $|k^{\ast}| \le \gamma^{-1/3} + 1$ is false ($|k^{\ast}| = 30$ at $R = 300$, where $\gamma^{-1/3} = 28.2$; $69$ at $R = 1000$, where $\gamma^{-1/3} = 63.0$). The right statement is:

### 3.3 Lemma D

**Lemma 3.4 (proved by Minkowski's theorem).** For every $\beta'$ and every $\gamma \in (0, 1/2)$ with $W \ge (3/2)^{1/3}\gamma^{-1/3}$,

$$1 - a(\beta') = m_W(\beta') \le T_0 = (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3},\qquad |k^{\ast}| \le K_0 = (3/2)^{1/3}\gamma^{-1/3} = 1.1447\,\gamma^{-1/3},$$

so $|k^{\ast}|^3\gamma \le 3/2$ and $|\partial a/\partial\gamma| = k^{\ast 2} \le 1.3104\,\gamma^{-2/3}$.

*Proof.* Let $t = m_W(\beta')$. The lattice $\Lambda = \{(k, n - k\beta')\}$ has determinant $1$; the body $B_t = \{(k, y) : k^2\gamma + |y| \le t\}$ is convex, symmetric, of area $\tfrac83t^{3/2}\gamma^{-1/2}$. A nonzero lattice point in $B_t$ has $k \ne 0$ (for $k = 0$, $|n| \le t < 1$ forces $n = 0$) and gives $k^2\gamma + \|k\beta'\| \le t$ with $|k| \le \sqrt{t/\gamma} \le W$, possible only with equality by the definition of $t$; so the interior of $B_t$ contains no nonzero lattice point and Minkowski gives $\tfrac83t^{3/2}\gamma^{-1/2} \le 4$. $\square$

The sharp constant is $\sup|k^{\ast}|^3\gamma = 4/3$ (computed over all rationals $\beta' = p/q$, $q \le 600$, attained at $(1, 2)$); everything below uses the proved $3/2$. Measured: $\mathbb E_{\beta'}|k^{\ast}|\,\gamma^{1/3} = 0.414, 0.409, 0.408$ at $R = 30, 100, 300$, i.e. the mean deciding offset is $0.41$ of the maximum. The number of linear pieces of $a$ is $P \ll \gamma^{-2/3}\alpha(\gamma^{-2/3})$ by Lemma 3.4 and the Davenport–Schinzel bound for lower envelopes of segments (recalled); measured $P = 0.28\,R^{4/3}$ to $1$–$2$ % for $R = 100$–$2000$.

### 3.4 The density and the constant

**Proposition 3.5 (proved in the model; the identification with $c'$ proved modulo horocycle equidistribution and the assembly of the almost-every law in the companion manuscript [ref]).** Under $(\alpha, \beta')$ uniform on $[0, 1)^2$ and fixed $\gamma$,

$$\mathbb E\,\Phi(\cdot, \cdot; \gamma) = \rho_W(\gamma) = \int_0^1\min_{1 \le k \le W}\bigl(k^2\gamma + \|k\beta\|\bigr)\,d\beta,\qquad \lim_{\gamma \to 0}\gamma^{-1/3}\rho_W(\gamma) = c' = \frac{2^{4/3}I}{\pi^2}.$$

The first equality is Theorem 3.2 integrated over $\beta$. For the limit: the minimiser is a convergent denominator of $\beta$, and $\gamma^{-1/3}m(\beta)$ is a continuous bounded function of the lattice $\Lambda$ scaled by $\gamma^{1/3}$ on the modular surface; equidistribution of expanding closed horocycles (Sarnak, Zagier; recalled) gives the limit as an integral over the surface, which the right-edge decomposition of $\rho$ identifies with the Balog–Deshouillers constant. Numerically $\gamma^{-1/3}\rho = 0.692555, 0.692537$ at $\gamma = 10^{-6}, 10^{-7}$ and $0.6925437$ at $10^{-8}$, against $c' = 0.6925431$; an inclusion–exclusion quadrature over the Farey structure of $m$ gives $0.6925481$ and a Haar Monte Carlo $0.69244 \pm 0.00022$.

### 3.5 Remark: the fine structure of the exceptional set

With the per-$x$ window of Lemma 3.4, the model indicator $\mathbf 1[\alpha_x \ge a_x]$ equals the true vertex indicator at every $x$ of a block except at distance exactly $|k^{\ast}|$ from a divisor $d \mid N$ in the block, where the dropped cubic term of Lemma 2.2 puts a height on the other side of an integer (model $0$, true $1$, with $\alpha = a$ to $4$–$6$ decimals); this happens at rate $0.4$–$0.5$ per divisor; in addition the truncation of the hull at the end of the band produces exactly one mismatch, at the last point $x = A$. So

$$V(N) - \sum_x\mathbf 1[\alpha_x \ge a_x] = O(d(N))\ \text{over the band},\qquad O(1)\ \text{on the top block},$$

below every error term of Theorems K and R. (Derived; checked at $N$ near $10^9$ in eight structured families and in the registered check reported after Lemma 2.3.) This remark describes which elements of the divisor set of Lemma 2.3 are actual mismatches; the proofs use only Lemma 2.3.

## 4. Theorem K: the Farey route

Write $t = 1 - \alpha_x$. By Theorem 3.2 the vertex event is $t \le m(\beta'_x)$, $m(\beta) = \min_{k \ge 1}(k^2\gamma + \|k\beta\|)$ (the restriction $k \le W$ is immaterial: $k^2\gamma > 9 > t$ beyond $W$).

### 4.1 The exact decomposition

By Lemma 3.4 (for $\gamma \ge 1/2$, on the first $26$ % of the bottom block, trivially: $T_0 > 1 > t$ and $K_0 < 1.45$, so only $k = 1$ occurs), $L_x = 1$ forces $t \le T_0$ and

$$L_x = \mathbf 1[t \le T_0] - \mathbf 1\bigl[t \le T_0,\ t > m(\beta')\bigr],\qquad \{t > m(\beta')\} = \bigcup_{k \ge 1}\bigcup_jE_{k,j},\quad E_{k,j} = \{|k\beta' - j| < t - k^2\gamma\}.$$

$E_{k,j}$ is non-empty only for $k < K_0$; in the $(\beta', t)$-plane it is a triangle with apex at the Farey point $(j/k, k^2\gamma)$, width $2(t - k^2\gamma)/k$ at level $t$, cut off at $t = T_0$.

**Lemma 4.1 (multiples are redundant; proved).** If $(k, j) = (dk', dj')$, $d \ge 2$, then $E_{k,j} \subset E_{k',j'}$. So the union is over primitive $(k, j)$.

**Lemma 4.2 (depth at most $3$; proved).** The primitive $(k, j)$ with $(t, \beta') \in E_{k,j}$ are the primitive lattice points with $k \ge 1$ of the open convex symmetric body $B_t = \{(k, n) : k^2\gamma + |n - k\beta'| < t\}$, of area $\tfrac83t^{3/2}\gamma^{-1/2} \le 4$ for $t \le T_0$. An open symmetric convex body of area $\le 4$ contains at most three pairs $\pm v$ of primitive lattice points: four pairs $\pm v_1, \dots, \pm v_4$ ordered by angle in a half-plane have consecutive determinants that are positive integers, so the octagon they span, if convex, has area $\ge 4$; if some $v_i$ lies in the hull of its neighbours, $v_i = av_{i-1} + bv_{i+1}$ with $a + b \le 1$ forces $\det(v_{i-1}, v_{i+1}) \ge 2$ and the remaining hexagon has area $\ge 4$; an open body containing these points has area $> 4$. Hence the number $N(t, \beta')$ of primitive events is $\le 3$ and

$$\mathbf 1[N \ge 1] = N - \binom N2 + \binom N3\quad\text{exactly.}$$

Check: $7000$ random symmetric convex polygons of area $< 4$, maximum $3$ primitive pairs; grids of $4\cdot10^6$ and $3\cdot10^6$ points at $\gamma = 10^{-6}, 10^{-8}$, maximal primitive depth $3$. Without primitivity the depth is unbounded ($114$ and $525$ at $\beta' = 0$ against $K_0 = 115, 532$).

**Lemma 4.3 (overlaps are Farey neighbours; proved).** Two primitive events overlap at level $t$ only if $D := |kj' - k'j| < (k + k')(T_0 - \gamma kk')$. In units $\gamma^{1/3}$ the right side has supremum $K_0T_0 = 3/2 < 2$ on $0 < k, k' < K_0$, so $D = 1$: every overlapping pair is a pair of Farey neighbours, with $k + k' > 1/T_0 = 0.763\,\gamma^{-1/3}$. Check: all $818\,813$ and $409\,431$ depth-$2$ grid points at $\gamma = 10^{-6}$ have $D = 1$; $\min(k + k') = 77, 355$ against $76.3, 354.2$.

### 4.2 The measures

In units of $\gamma^{1/3}$, integrated over $t \in [0, T_0]$ and $\beta' \in [0, 1)$, two independent codes give (at $\gamma = 10^{-8}$):

| quantity | value | exact or limit |
|---|---|---|
| $\rho = T_0 - \lvert\bigcup E\rvert$ | $0.692540$ | $c' = 0.692543$ |
| union $\lvert\bigcup E\rvert$ | $0.617831$ | $T_0 - c' = 0.617828$ |
| singles $\int N$ | $0.637288$ | $\frac6{\pi^2}\frac8{15}(3/2)^{5/3} = 0.637288$ |
| pairs $\int\binom N2$ | $0.019750$ | |
| triples $\int\binom N3$ | $0.000293$ | |

The singles integral is elementary (each primitive $j$ contributes $(T_0 - k^2\gamma)^2/k$). The overlap correction pairs $-$ triples $= 0.0195\,\gamma^{1/3}$ is $2.8$ % of $\rho$: the pair and triple terms must be carried. The main term of Theorem K is therefore $\sum_x\rho(\gamma_x)$ with $\rho$ the exact integral; the vertex law is not an input.

### 4.3 Band-limited approximation

Fix $\varepsilon \in (0, 1)$, $\delta = \varepsilon\rho$. Cut the block into sub-blocks of relative length $\varepsilon/6$ and freeze $\gamma$ at each centre: $k^2\gamma$ moves by at most $0.95\,\delta$ and $T_0$ by $0.3\,\delta$, absorbed by smoothing at scale $3\delta$.

*Singles.* With $\mathbf 1[\gcd(j, k) = 1] = \sum_{d \mid (j, k)}\mu(d)$, the $(k, d)$ term is a region cut out by three half-planes in the linear forms $t$, $du \mp t$, $u = (k/d)\beta' - j'$. The majorant is the product of three one-dimensional Vaaler majorants band-limited to $|\xi| \le 1/\delta$; the minorant is $V_1^- + V_2^- + V_3^- - 2$. Periodising in $j'$ gives trigonometric polynomials in $(t, \beta')$ with frequencies $|r| \le 3/\delta$, $|R| \le 2k/\delta$. The smoothing error is $\propto 1/d$ per $(k, d)$ and totals $\ll \varepsilon\rho^2K_0 \asymp \varepsilon\rho$ (using $\rho K_0 = 0.79$). The $L^1$ norm of the coefficients of one triangle grows like $2.4\ln(1/\varepsilon) + 0.3$ (computed: $3.2, 5.3, 8.4$ at $\varepsilon = 0.3, 0.1, 0.03$), so the singles total $\ll K_0\log K_0\log(1/\varepsilon)$.

*Pairs and triples.* By Lemma 4.3 a pair is indexed by primitive Farey neighbours, so $\binom N2 = \sum_p\mathbf 1_{R_p}$ exactly, with $R_p$ given by five interval conditions of length $\le 2T_0$ in $t$, $u \mp t$, $u' \mp t$; majorant $\prod_{i \le 5}V_i^+$, minorant $\prod V_i^+ - \sum_i(V_i^+ - V_i^-)\prod_{l \ne i}V_l^+$. Frequencies $|r| \le 5/\delta$, $|R| \le 4K_0/\delta$, a box $B$ of $|B| = 80K_0/(\varepsilon\rho)^2$ points. The $L^1$ norm is bounded in total, not termwise: writing the sum $\tilde P$ of the pair polynomials as $C_2 + \tilde D$, $C_2 = \binom N2$,

$$\mathcal L(\tilde P) \le |B|^{1/2}\bigl(\|C_2\|_2 + \|\tilde D\|_2\bigr) = \bigl(1.77 + O(\sqrt\varepsilon)\bigr)K_0/\varepsilon \le 4.2\,K_0/\varepsilon\quad(\varepsilon \le \varepsilon_0),$$

with $\|C_2\|_2^2 = \int\binom N2 + 6\int\binom N3 = 0.02151\,\gamma^{1/3}$ exactly (since $C_2 \in \{0, 1, 3\}$, $C_2^2 = C_2 + 6C_3$) and $\|\tilde D\|_2^2 \le \|\tilde D\|_\infty\|\tilde D\|_1$, $\|\tilde D\|_1 = c_E\varepsilon\rho$ by the band volume, $\|\tilde D\|_\infty \le C_\infty \le 10^3$ by dyadic shells around a point and the counting lemma (a body of area $A$ holds at most $A$ primitive pairs); $\varepsilon_0 = 0.059/(C_\infty c_E)$. Triples give $(0.30 + O(\sqrt\varepsilon))K_0/\varepsilon$ with seven forms. Altogether

$$L^1_{\rm total} \ll K_0\bigl(\log K_0\log(1/\varepsilon) + 1/\varepsilon\bigr),$$

and the one-dimensional term $\sum_x\mathbf 1[t_x \le T_0]$ has $L^1 = O(\log(1/\varepsilon))$. On a $512 \times 8192$ grid at $\gamma = 10^{-3}$ the pieces equal $\binom N2$ exactly, the bracketing holds, the spectrum lies inside the box (energy outside $10^{-11}$), and the measured coefficient $L^1$ is $0.38$–$0.67\,K_0/\varepsilon$ against the bound $3.87$ at $\varepsilon = 0.3$. *Label: proved modulo Vaaler's construction.*

### 4.4 The exponential sums

Every fluctuation term is a combination of $S(r, R) = \sum_{x \in \text{sub-block}}e(rN/x + RN/x^2)$, $(r, R) \ne (0, 0)$, $|r| \le 7K_0/\varepsilon$, $|R| \le 5K_0^2/\varepsilon$. With $f(x) = rN/x + RN/x^2$, $f^{(j)}(x) = (-1)^jj!\,rNx^{-j-1}[1 + (j + 1)R/(rx)]$:

- (i) $|r| \ge 8|R|/X$: the bracket lies in $[1/2, 3/2]$ for $j \le 3$ and is $\ge 3/8$ for $j = 4$, so the $A$- and $B$-process conditions of $(1/6, 2/3) = A(1/2, 1/2)$ hold; $|S| \ll (|r|N/X^2)^{1/6}X^{2/3} \le 1.4\,\varepsilon^{-1/6}N^{1/9}X^{1/2}$.
- (ii) $|R| \ge 8|r|X$: $|S| \ll 1.4\,\varepsilon^{-1/6}N^{1/18}X^{1/2}$; when $|f'| < 1/2$, Kusmin–Landau gives $\ll 4X^3/(|R|N) \le N^{1/9}X^{1/2}$ for $X \le N^{4/9}/1.7$.
- (iii) mixed: $f''$ vanishes only at $x_0 = -3R/r$, $f'''$ at $4x_0/3$; excise $|x - x_0| \le \lambda^{-1/3}$, $\lambda = |R|N/X^5$, and apply the second-derivative test on dyadic shells: $|S| \ll 2(8X^4/N)^{1/3} + 2.6\,N^{1/6}\varepsilon^{-1/2}$, both $\le N^{1/9}X^{1/2}$ for $N^{1/3} \le X \le N^{4/9}$, $\varepsilon \ge N^{-2/9}$.

So $\max|S| \ll \varepsilon^{-1/6}N^{1/9}X^{1/2}$ per sub-block, and summing the $6/\varepsilon$ sub-blocks costs $(6/\varepsilon)^{1/3}$. *Label: proved modulo the exponent pair $(1/6, 2/3)$.*

### 4.5 The range

Fluctuation $\le L^1_{\rm total}\max|S| \ll (K_0/\varepsilon)\varepsilon^{-1/2}N^{1/9}X^{1/2}$; main term $\asymp c'N^{1/3}\ln 2$; smoothing error $\ll \varepsilon\rho X \asymp \varepsilon N^{1/3}$. With $K_0 \asymp N^\eta$,

$$\frac{\text{error}}{\text{main}} \ll \varepsilon + \varepsilon^{-3/2}N^{3\eta/2 - 1/18}.$$

Choosing $\varepsilon = N^{-(1/18 - 3\eta/2)/(5/2)}$ gives the relative error $N^{-\delta'}$, $\delta' = 1/45 - 3\eta/5$, positive iff $\eta < 1/27$. For a general pair $(k, l)$ the requirement $K_0(N^{2/3}/X)^kX^l \ll N^{1/3}$ gives $\eta < (1 - k - l)/(3(1 - k + l))$. This proves Theorem K. $\square$

### 4.6 Remark: the discrepancy route

A more direct assembly bounds $|\sum_x\Phi - X\rho|$ through the two-dimensional discrepancy $D$ of the points $(\alpha_x, \beta'_x)$ (Erdős–Turán–Koksma with the same Weyl sums, saving $D \ll N^{-\delta(\eta) + \varepsilon}$, $\delta(\eta) = \tfrac1{21} + \tfrac{4\eta}7$ for the pair $(1/6, 2/3)$) and the variation of the boundary function: cutting $[0, 1)$ in $\beta'$ into $m$ strips, the region $\{\alpha \ge a(\beta')\}$ is bracketed by rectangles and

$$\Bigl|\sum_x\Phi - X\rho\Bigr| \le 2X\sqrt{\mathrm{Var}(a)\,D},\qquad \mathrm{Var}(a) = \mathbb E_{\beta'}|k^{\ast}| \le K_0 .$$

The $\gamma$-variation across the block is handled by $N^{\varepsilon'}$ sub-blocks with the Lipschitz bound $|\partial_\gamma a| \le 1.31\,\gamma^{-2/3}$ of Lemma 3.4 (which moves the boundary by at most $5.7\,\rho/m'$ over a sub-block of relative length $1/m'$). This gives Theorem K for $\eta < 1/51$ with $\delta' = \tfrac1{42} - \tfrac{17\eta}{14} - \varepsilon$ (and $\eta < 2/135$, $\delta' = \tfrac1{42} - \tfrac{45\eta}{28} - \varepsilon$, with the cruder bounds $\mathrm{Var}(a) \le W$, $|\Delta a| \le W^2\Delta\gamma$ and $N^{\eta + \varepsilon'}$ sub-blocks); its main term is $X\rho(\gamma)$ with $\rho$ the exact integral of Proposition 3.5. The two savings cross at $\eta = 1/387$: below it the discrepancy route is sharper. A second assembly treats each linear piece of $a$ separately (on a piece of slope $k$ the region is axis-parallel in the coordinates $(\alpha - k\beta', \beta')$) and pays the number $P$ of pieces instead of $\sqrt{\mathrm{Var}(a)}$: with the shifted Weyl sums $\sum_xe(hN/x + (h' - hk)N/x^2)$, which obey the same bound, it gives the error $PXN^{-\delta(\eta) + \varepsilon}$; at the bottom block $P = O(1)$ and the error is $O(N^{1/3 - 1/21 + \varepsilon})$, while for $\eta > 0$ the count $P \asymp \gamma^{-2/3}$ makes it no better than Bound A. A Koksma–Hlawka bound does not apply here: $\Phi$ is the indicator of a region with a tilted boundary, which has infinite Hardy–Krause variation. Under the exponent-pair conjecture the discrepancy route stops at $X = N^{2/5}$ (it pays a power of $R$ for the boundary); the Farey route at $N^{4/9}$.

### 4.7 The obstruction at $4/9$

The factor $K_0 \asymp X/N^{1/3}$ in the $L^1$ norm is intrinsic to any band-limited treatment of the vertex region: the boundary $t = m(\beta')$ has about $K_0^2$ local minima (the Farey points with $k < K_0$), any approximation at the resolution the triangles need has $\gg K_0^3$ frequencies and $\|\Phi\|_2^2 = \rho \asymp 1/K_0$, and the decomposition realises the Cauchy–Schwarz value $\sqrt{|B|\rho} \asymp K_0$. With $L^1 \asymp K_0$ the requirement is $\max|S| \ll N^{2/3}/X$, which the exponent-pair bound $(N^{2/3}/X)^kX^l$ meets iff $\eta < (1 - k - l)/(3(1 - k + l))$; even the conjectural pair $(0, 1/2)$ stops at $\eta = 1/9$, $X = N^{4/9}$. A mean-value estimate over $k$ saves at most $\sqrt{K_0}$ while losing the cancellation in $x$. The top third of the band, $x > N^{4/9}$, is out of reach of every frequency-by-frequency method; Section 7.4 locates the wall exactly.

### 4.8 Numerics

Single-$N$ block counts ($N = 10^9 + 7$, law $c'N^{1/3}\ln 2 = 480.0$ per block; $N = 10^{10} + 19$, law $1034.2$):

| block | $N = 10^9 + 7$: count, dev/law | $N = 10^{10} + 19$: count, dev/law |
|---|---|---|
| $[z, 2z)$ | $593$, $+0.235$ | $1304$, $+0.261$ |
| $[2z, 4z)$ | $480$, $0.000$ | $1059$, $+0.024$ |
| $[4z, 8z)$ | $471$, $-0.019$ | $1063$, $+0.028$ |
| $[8z, 16z)$ | $459$, $-0.044$ | $1045$, $+0.010$ |
| $[16z, 32z)$ | $460$ (to $A$), $-0.025$ | $1041$, $+0.007$ |
| $[32z, A]$ | | $561$, $+0.010$ |

Totals $V = 2463$ against $\mu = 2391.9$ (ratio $1.030$) and $V = 6073$ against $5726.2$ ($1.061$). The bottom block carries the finite-size excess ($+24$–$26$ %, the deterministic value $\sum\rho$); the other blocks lie within $4.4$ % of the asymptotic law.

## 5. The three-term identity and the marginal part

### 5.1 The identity

For $\alpha, a \in [0, 1)$, $\mathbf 1[\alpha \ge a] = 1 - a - \psi(\alpha - a) + \psi(\alpha)$. With $a_x = 1 - h_{\gamma_x}(\beta'_x)$, $h_\gamma(\beta) = \min_k(k^2\gamma + \|k\beta\|)$, and $\alpha_x = \{N/x\}$,

$$L_x = (1 - a_x) + \psi(N/x) - \psi(N/x - a_x),$$

and summing over a block and subtracting $\sum_x\rho(\gamma_x)$,

$$\sum_xL_x - \sum_x\rho(\gamma_x) = \underbrace{\sum_x\bigl[h_{\gamma_x}(\beta'_x) - \rho(\gamma_x)\bigr]}_{S} + \underbrace{\sum_x\psi(N/x)}_{\text{marginal}} - \underbrace{\sum_x\psi(N/x - a_x)}_{C_{\rm tilt}}.\tag{5.1}$$

(Proved; identity error $6\cdot10^{-17}$ on a grid, $5\cdot10^{-17}$ at $N = 10^{11}$.) The first term depends on $\beta'_x$ only (the *smooth-cell piece*), the second is the plain hyperbola sawtooth (the *marginal part*), the third couples $\alpha_x$ and $\beta'_x$ (the *tilted part*). The split is not into small pieces: in windows of consecutive $N$, $\mathrm{Var}\,C_{\rm tilt} \approx 4\,\mathrm{Var}(V - \mu)$ and the correlation of the marginal part with $C_{\rm tilt}$ is $-0.955$. At $N = 10^{11}$, $X = 1.2\cdot10^5$: $V - \sum\rho = -10.5$, $S = +0.42$, marginal $= -213.9$, $C_{\rm tilt} = -203.0$. The point of (5.1) is to prove that $S$ and the marginal part are small on their own, so that the fluctuation is carried by $C_{\rm tilt}$ alone, and then to take $C_{\rm tilt}$ apart.

### 5.2 The marginal part

**Proposition 5.1 (proved modulo Huxley's theorem).** For every integer $N$ and every block $X \le \sqrt N$, $\sum_{X < x \le 2X}\psi(N/x) \ll N^{131/416 + \varepsilon}$.

Huxley (*Exponential sums and lattice points III*, Proc. London Math. Soc. (3) 87 (2003), 591–609) bounds $\sum_{M < m \le M_2 \le 2M}\psi(TF(m/M))$ for $F$ in a class defined by bounds and non-vanishing of the first derivatives, uniformly over the class, with $TM = N$ here; we use it as a bound for one sawtooth sum per block with unit weights, which is how (5.1) produces it, and the divisor-problem exponent $23/73$ of papers I–II suffices for every statement below. The 1993 exponent $23/73$ of papers I–II gives the same conclusion with saving $0.01826$ in place of $0.01843$. No exponent pair does this: a pair $(k, l)$ applied to the Fourier expansion of $\psi(N/x)$ needs $k + 3l < 2$ to beat $N^{1/3}$ on the top block, and $(1/6, 2/3)$ gives only $N^{5/14}$.

## 6. The tilted part: Farey cell passages

### 6.1 The partition

**Definition 6.1.** For $x$ in a block let $k = k_x$ be the minimiser of $k^2\gamma_x + \|k\beta'_x\|$ (ties have measure zero), $j = \mathrm{round}(k\beta'_x) \bmod k$, and $n = \mathrm{round}(N/x^2 - j/k)$. The *passage* $(k, n, j)$ is the set $I_{k,n,j}$ of all $x$ in the block with this label; its *level* is $L = n + j/k$, its *crossing* $x_\ast = \sqrt{N/L}$, and $\gamma_\ast = N/x_\ast^3$. The *passage sum* is $B_{k,n,j} = \sum_{x \in I_{k,n,j}}\psi(N/x - a_x)$, so that $C_{\rm tilt} = \sum B_{k,n,j}$ exactly.

A passage is the set of $x$ at which $\{N/x^2\}$ lies in the Farey cell of $j/k$ at level $K_0$, of half-width at most $(T_0 - k^2\gamma)/k$ (the set where $k$ beats every other denominator is narrower than the base of the triangle $E_{k,j}$); since $d(N/x^2)/dx = -2\gamma$, its half-length in $x$ is at most $0.66\,\gamma^{-2/3}/k$ and is $\approx 0.44\,\gamma^{-2/3}/k$ in practice (computed), so $|I| \approx 0.88\,\gamma^{-2/3}/k$ points. Passage sets are unions of at most three runs ($5$–$10$ % of labels occur in two or three disjoint runs, because a larger $k'$ can win on a short sub-run). The number of passages per block is $\sum_{k \le K_0}\varphi(k)$ per sweep of $N/x^2$ through a unit interval times $\tfrac34N/X^2$ sweeps, i.e. $(3/\pi^2)K_0^2\cdot\tfrac34N/X^2 = 0.30\,N^{1/3}$ asymptotically, independent of $X$; measured $0.31$–$0.45\,N^{1/3}$ at $N = 10^{10}$–$10^{12}$ (the constant is not yet reached, the order is).

### 6.2 The local law with the Voronoi phase

**Proposition 6.2 (proved, with explicit errors).** On the passage $(k, n, j)$, with $t = x - x_\ast$,

$$\frac Nx - a_x \equiv c_0 - \frac jk\,x + \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t| \pmod 1,\qquad c_0 = \bigl\{2\sqrt{NL}\bigr\} = \Bigl\{2\sqrt{N(nk + j)/k}\Bigr\},$$

up to $O(\gamma t^3/x + k\gamma t^2/x)$, which is $O(\sqrt{x/N}) + O(k/x)$ on the Fresnel zone $|t| \le 3\gamma_\ast^{-1/2}$ and at most $0.085\,x^2/(Nk^3)$ at the outer end of a passage.

*Proof.* Taylor at $x_\ast$ with $N/x_\ast^2 = L$: $N/x = N/x_\ast - Lt + \gamma_\ast t^2 - \dots$, $N/x^2 = L - 2\gamma_\ast t + \dots$; on the cell $\|k\beta'\| = 2k\gamma_\ast|t| + O(k\gamma t^2/x)$ and $a_x = 1 - k^2\gamma_x - \|k\beta'_x\|$. Then $N/x_\ast - Lt = 2Lx_\ast - Lx = 2\sqrt{NL} - nx - (j/k)x \equiv 2\sqrt{NL} - (j/k)x$, since $nx \in \mathbb Z$. $\square$

The factor $2$ is the point: the phase $2\sqrt{NL}$ with $L = (nk + j)/k$ is the phase of the Voronoi summation formula for the divisor problem. The law has median phase error $0.000$–$0.025$ on blocks at $N = 10^{11}$, $10^{12}$, against $0.23$–$0.41$ for the naive phase $\{N/x_\ast\}$.

### 6.3 The closed form and the resolved passages

Within a residue class $\rho = x \bmod k$ the term $-(j/k)x$ is constant and the remaining phase is $c_0 - j\rho/k + \gamma_\ast(|t| + k)^2 + O(k^2\gamma)$; the class is a progression of step $k\sqrt{\gamma_\ast} \ll 1$ in the scaled variable $v = \sqrt{\gamma_\ast}t$, so a Riemann sum gives

$$B_{k,n,j} = \frac{\gamma_\ast^{-1/2}}k\sum_{\rho = 0}^{k - 1}F_V\bigl(c_0 - j\rho/k\bigr) + O(k),\qquad F_V(c) = \int_{-V}^{V}\psi(c + v^2)\,dv,\quad V \approx 0.44\,\gamma^{-1/6}/k.\tag{6.1}$$

For $V \to \infty$, $F_V \to F(c) = \int_{\mathbb R}\psi(c + u^2)\,du = -\frac1{\pi\sqrt2}\sum_{m \ge 1}\frac{\sin2\pi(mc + 1/8)}{m^{3/2}}$, with $\mathrm{rms}\,F = \frac1{\pi\sqrt2}\sqrt{\zeta(3)/2} = 0.17449$ and $\max|F| = 0.416$. Since $\gcd(j, k) = 1$ the phases run through the $k$-th roots of unity and $\frac1k\sum_\rho F(c_0 - j\rho/k) = k^{-3/2}F(kc_0)$: on a *resolved* passage ($V \ge 1$, i.e. $k \le k_1 = 0.44\,\gamma^{-1/6}$)

$$B_{k,n,j} = \gamma_\ast^{-1/2}k^{-3/2}F(kc_0) + O(k),\qquad kc_0 = \bigl\{2\sqrt{Nk(nk + j)}\bigr\}.\tag{6.2}$$

*Derived; confirmed under registered predictions*: correlation of (6.1) with measured passage sums $0.995$–$1.000$ for $k = 1, 2$, $0.96$–$0.98$ for $k = 3, 5$ when $V \ge 0.67$; the law is dead below $V \approx 0.5$.

**Proposition 6.3 (the resolved part is small; derived).** With $|F| \le 0.416$, $\varphi(k)$ passages of denominator $k$ per sweep and $\tfrac34N/X^2$ sweeps,

$$\Bigl|\sum_{k \le k_1}\sum_{n, j}B_{k,n,j}\Bigr| \le 0.26\,N^{5/12}X^{-1/4} + O(k_1^3N/X^2) = 0.26\,N^{1/3 - \eta/4} + O(0.06\,N^{1/2}X^{-1/2})$$

at $X = N^{1/3 + \eta}$: $o(N^{1/3})$ on the whole band above the bottom, by the trivial bound, with no cancellation.

For $k > k_1$ the passage is shorter than the Fresnel zone, for $k > 0.82K_0$ shorter than $k$ (the residue classes are not populated), and the passage sum is a short sum of $\psi$ along the rotation $j/k$, of root-mean-square $\approx 1$ (measured $0.5$–$1.6$): the *narrow* passages. They number $\asymp 0.3$–$0.45\,N^{1/3}$, and each is bounded only by the discrepancy of the rotation $j/k$ over $|I|$ terms, on average $\asymp\ln^2k$, so the trivial bound on their total is $\asymp 0.3\,N^{1/3}\ln^2K_0$, of the order of the block mean $0.48\,N^{1/3}$ and above it for large $N$. Measured: $\sum|B|$ over narrow passages is $0.29$–$0.76$ of the block mean at $N = 10^{10}$–$10^{12}$, while the net narrow sums are $-43$, $-2.5$, $-52.9$, $-17.4$ over $955$–$2900$ passages: square-root size at every $N$ tested. The trivial bound over the Fresnel bumps does not give $o(\mu)$ on the whole band: in registered tests the $k = 1$ cell carries $0.16$–$0.50$ of the tilted part and the cells $k = 2, \dots, 6$ are as large.

### 6.4 The smooth-cell piece: Theorem S

**Theorem 6.4 (proved modulo Lemma E).** For every integer $N$ and every block with $(2N)^{1/3} < X \le \sqrt N$,

$$|S| = \Bigl|\sum_x\bigl[h_{\gamma_x}(\beta'_x) - \rho(\gamma_x)\bigr]\Bigr| \le 1.0\Bigl(\tfrac34\frac N{X^2} + 6\Bigr) + 1.6\,K_0 + 3\,T_0,\qquad K_0 = 1.1447\,XN^{-1/3}.$$

Unconditionally $|S| \le 3.4X^2N^{-2/3} + 1.0(\tfrac34N/X^2 + 5) + 3T_0$, which is $o(N^{1/3})$ for $\eta < 1/6$; Lemma E is needed on the top block only.

*Proof sketch.* Parametrise by $u_x = N/x^2$, decreasing with steps $\Delta_x = 2\gamma_x(1 + \theta_x/x)$, $|\theta_x| \le 1$; a *sweep* is a maximal run with $u_x \in [n, n + 1)$, at most $\tfrac34N/X^2 + 2$ per block. Extend $\Phi_\gamma(u) = h_\gamma(\{u\}) - \rho(\gamma)$ periodically; its antiderivative $A_\gamma$ is periodic (mean zero), continuous, vanishing at integers. Write $\Phi_{\gamma_x}(u_x)\Delta_x = [A_{\gamma_x}(u_x) - A_{\gamma_x}(u_{x+1})] + R_x$, divide by $\Delta_x$, sum. (i) The $A$-part by summation by parts: two boundary terms $\le 1.75c_AK_0$, the variation of $1/\Delta_x$ against $\sup|A|$ gives $0.76c_AK_0$, the $\gamma$-drift through $\partial_\gamma h_\gamma = k^{\ast 2}$ gives $1.83c_{A'}K_0$. (ii) The remainder: on a step where $\Phi$ is linear, $R_x/\Delta_x = \tfrac12(h(\beta'_x) - h(\beta'_{x+1}))$ exactly, telescoping to $\le 3T_0$ including the drift; the kinks of $h_\gamma$ cost trapezoid errors, and the total slope jump over one period is $J_\gamma \le 1.22/\gamma$ asymptotically, $2/\gamma$ unconditionally (measured $0.87$–$0.89/\gamma$); each kink is met in at most two steps, so the kinks cost $\le 1.0(\tfrac34N/X^2 + 6)$ per block. $\square$

**Lemma E (computed).** With $A'_\gamma(\beta) = \int_0^\beta(k^{\ast 2} - \rho')$: $\sup_\beta|A_\gamma| \le c_A\gamma^{2/3}$, $\sup_\beta|A'_\gamma| \le c_{A'}\gamma^{-1/3}$, $c_A = c_{A'} = 0.25$. Measured at $\gamma = 10^{-3}, \dots, 10^{-6}$: $0.2329, 0.2382, 0.2395, 0.2398$ and $0.2339, 0.2361, 0.2373, 0.2365$, no drift over three decades. The sharp form is $|A_\gamma(\beta)| \le (\rho - \gamma)^2/2$, with the lower bound proved at $\beta = \rho - \gamma$ (sharp to $4$ %); a proof via Möbius counts is outlined but not written. Without Lemma E (trivial $|A| \le T_0$, $|A'| \le K_0^2$) the bound degrades to $\asymp K_0^2 \asymp N^{1/3}$ at the top block.

Numerically the actual $S$ is $O(1)$: $+0.04, -0.27, +0.39, +0.06$ at $N = 10^8$ and $-1.05, -0.55, -0.59, +0.19$ at $N = 10^9$ for $X = N^{0.36}, N^{0.40}, N^{0.45}, N^{0.50}$, against bounds $17$–$102$; $-0.25, +0.42, -0.29$ at $N = 10^{11}$.

## 7. Theorem R and the narrow sum

### 7.1 Assembly of Theorem R

From (5.1), $\sum_xL_x - \sum_x\rho(\gamma_x) = S + \sum_x\psi(N/x) - C_{\rm res} - C_{\rm nar}$ with $C_{\rm tilt} = C_{\rm res} + C_{\rm nar}$ split at $k_1$.

**Definition 7.1.** $C_{\rm nar}(N; X) = \sum_{k_1 < k \le K_0}\sum_{n, j}B_{k,n,j}$, the exact sum of the exact narrow passage sums of the block.

Theorem 6.4 bounds $S$, Proposition 5.1 the marginal part, Proposition 6.3 $C_{\rm res}$; adding the exceptional set of Lemma 2.3 ($\le 2.41\,XN^{-1/3}(d(N-1) + d(N) + d(N+1)) \ll N^{\eta + \varepsilon}$, proved) and the band-end effect ($\le 1.15N^{1/6} + 4$) gives

$$|E| \ll N^{131/416 + \varepsilon} + 0.26\,N^{5/12}X^{-1/4} + 1.0\Bigl(\tfrac34\tfrac N{X^2} + 6\Bigr) + 1.6K_0 + 3T_0 + 0.06\,N^{1/2}X^{-1/2} + 2.41\,XN^{-1/3}\bigl(d(N-1) + d(N) + d(N+1)\bigr) + 1.15N^{1/6} + 4,$$

i.e. $|E| \ll N^{1/3 - \min(0.0184, \eta/4) + \varepsilon}$ on $X = N^{1/3 + \eta}$ (Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below). This proves Theorem R, modulo Huxley's theorem, the Fresnel closed form (6.1) behind Proposition 6.3 (derived), and, on the top block, Lemma E; the exceptional set enters through Lemma 2.3 (proved). $\square$

| piece | bound at every $N$ | saving over $N^{1/3}$ | label |
|---|---|---|---|
| marginal $\sum\psi(N/x)$ | $N^{131/416 + \varepsilon}$ | $N^{-0.0184}$ | proved modulo Huxley |
| resolved passages $C_{\rm res}$ | $0.26\,N^{5/12}X^{-1/4}$ | $N^{-\eta/4}$ | derived |
| smooth-cell $S$ | $1.0(\tfrac34N/X^2 + 6) + 1.6K_0 + 3T_0$ | $N^{-\min(2\eta, 1/3 - \eta)}$ | proved modulo Lemma E; unconditional for $\eta < 1/6$ |
| narrow passages $C_{\rm nar}$ | trivial $0.3$–$0.6\,N^{1/3}\ln^2K_0$ | none | open: Theorem N |

For $\eta < 1/27$ Theorem K already gives the constant; Theorem R adds nothing there. For $\eta \in (1/27, 1/6]$ the exact constant at every $N$ is equivalent to Theorem N.

### 7.2 The exact form of the narrow sum

On a narrow passage the correction $q(t) = \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t|$ satisfies $\max q \le T_0 + 0.43/(k^2\gamma^{1/3})$ (from the cell half-length $t_{\max} \le (T_0 - k^2\gamma)/(2k\gamma)$), which is $\le 3.5\,\gamma^{1/3} = O(1/K_0)$ for $k \ge 0.44\,\gamma^{-1/3} = 0.39K_0$ but of order $1$ for $k$ near $k_1$ ($2.2 + T_0$ at $k = k_1$). We therefore keep $q$ inside the weights. Expanding $\psi$ in its Fourier series and using that $q$ depends on $x$ and not on $c_0$,

$$B_{k,n,j} = \sum_{m \ne 0}\frac{-e(mc_0)}{2\pi im}\,G_m(I_{k,n,j}, j/k) + E_q,\qquad G_m(I, j/k) = \sum_{x \in I}e\bigl(-mjx/k + m\,q(x - x_\ast)\bigr),\quad |G_m| \le |I|,$$

with $|E_q| = O(|I|/M) + O(1)$ on truncating at $|m| \le M$ and smoothing the cut (Vaaler). For $k \ge 0.39K_0$ the phase $mq$ may be dropped at a relative cost $22|m|\gamma^{1/3}$, and $G_m$ is then the additive-character sum $\sum_{x \in I}e(-mjx/k)$, bounded by $\min(|I|, 1/(2\|mj/k\|))$. $G_m$ depends on $j$ only through $mj \bmod k$ and on the end points of $I$ (and, for $k < 0.39K_0$, on the quadratic phase along $I$), not on $c_0$. Hence

$$C_{\rm nar} = \sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum^{\ast}_{j \bmod k}\ \sum_ne\bigl(2m\sqrt{N(nk + j)/k}\bigr)\,G_m(I_{k,n,j}, j/k) + \sum E_q,$$

the sum of Theorem N, with $w_{m,k}(j; n) = G_m(I_{k,n,j}, j/k)$. *Derived.* The truncation bookkeeping is written out for $\eta > 1/12$ (with $M$ chosen passage by passage the total $\sum E_q$ is $O(N^{1/3 - \eta + 1/12})$); for smaller $\eta$ Theorem R is read with $C_{\rm nar}$ as the exact sum of passage sums, and the Fourier form is the structural description. An earlier version dropped $q$ from the weights for all narrow passages on the strength of the bound $\max q \le 3.5\gamma^{1/3}$, which holds only for $k \ge 0.39K_0$.

At the top of the band ($X$ near $\sqrt N$) the level $L$ runs over an interval of length $\tfrac34N/X^2 \le 1$, so there is at most one $n$ per $(k, j)$, and where several $n$ exist the phase $f(n) = 2m\sqrt{N(n + j/k)}$ has $f'(n) \approx mX \gg 1$: the $n$-sum is not a van der Corput sum, and its Poisson dual is the $x$-sum we started from (Voronoi self-duality). So at the top of the band

$$C_{\rm nar} \approx \sum_{m \ne 0}\frac{-1}{2\pi im}\sum_{k_1 < k \le K_0}\ \sum^{\ast}_{M}w_{m,k}(M \bmod k)\,e\bigl(2m\sqrt{NM/k}\bigr),$$

$M = nk + j$ over the $\varphi(k)$ residues coprime to $k$ in one interval of length $k$.

### 7.3 The random regime

Fix $m$ and $k \approx K_0 \approx N^{1/6}$ at the top of the band. The $j$-sum is $\sum_{M \in [nk, nk + k)}w(M)\,e(g(M))$ with $g(M) = 2m\sqrt{NM/k} = m\sqrt N\,\phi(M/k)$, $\phi(u) = 2\sqrt u$ smooth on a unit interval. Hence

$$g^{(d)}(M)\,k^d \asymp m\sqrt N\quad\text{for every fixed order } d \ge 1:$$

$g' \approx mN^{1/3} \gg k$, $g'' \approx \tfrac m2N^{1/6} \gg 1$, and the $d$-th derivative times the $d$-th power of the length never drops to the length. Consequences:

- *Van der Corput's derivative tests* need $g^{(d)}k^d \lesssim k$: never. The second-derivative test gives $k\sqrt{g''} + 1/\sqrt{g''} \approx N^{1/4} \gg k$.
- *Weyl differencing* of order $d$ produces differences of size $m\sqrt N(h/k)^d \gg k$ for every $h \ge 1$ and every $d$. A Taylor expansion to a quadratic Weyl sum with coefficient $\beta(k) = C/k^2$, $C \approx \tfrac m4\sqrt N$, whose equidistribution over $k \sim K_0$ *is* provable (second-derivative test in $k$, since $6C/k^4 \approx N^{-1/6}$), fails because the cubic and all higher Taylor terms have size $\sqrt N(j/k)^d$, not small.
- *Exponent pairs* need $g' \le$ length: $g' \approx N^{1/3} \gg N^{1/6}$; any pair $(p, q)$ gives $(g')^pk^q \ge k$.
- *The B-process* turns the $k$ terms into $|g''|k \approx mN^{1/3}/4 \gg k$ dual terms, longer than the original; its dual *is* the $x$-side of the passage, the geometric sum $G_m$, which has no further cancellation to give.
- *Kloosterman-type methods* do not apply: per $(m, k)$ the sum over $j \bmod k$ carries an additive character $e(-mjx/k)$ times a phase that is not polynomial in $j$; no multiplicative inverse appears.
- *Lattice-point methods* treat one sawtooth $\psi(f(x))$ through the geometry of one curve; the tilted part is $K_0$ different sawtooths on disjoint Bohr sets, and applied line by line Huxley's exponent gives only $\eta < 1/3 - 131/416 \approx 1/54$, weaker than Theorem K.
- *Large sieve and mean squares over the Fourier box*: the mean square of $\sum_xe(rN/x + RN/x^2)$ over the box is its diagonal to $1$ % (registered), but as a bound on the narrow sum it loses a factor $10^5$–$10^7$, because the weights are not flat over the box.
- *Averaging over $N$* is what every mean-value method uses; the single-$N$ statement forbids it, and a sixth-moment route is circular (one bad $N$ inflates the dyadic sixth moment by $150\ell^3$ in the normalisation used).

No part of the narrow range is negligible trivially. For $k$ just above $k_1$, $|I| \gg k$ and each full period of the rotation contributes $\approx\psi(kc_0)$, so the passage sum is $\approx(|I|/k)\psi(kc_0)$, up to $0.88\,N^{1/3}/k^2$ at the top of the band; measured at $N = 10^{10}$ the ranges $k_1 < k \le K_0^{3/4}$ and $k > K_0^{3/4}$ carry $\sum|B| = 156$ and $301$ (at $X = 10^5$), with net sums $-21.7$ and $-2.5$. Theorem N is a statement about all $k \in (k_1, K_0]$.

*The analogy.* The untruncated Voronoi series $\sum_nd(n)n^{-3/4}\cos(4\pi\sqrt{nN} - \pi/4)$ of the divisor problem has no pointwise bound; $\Delta(N)$ is bounded through the $x$-side (the sawtooth sum), never through the $n$-side at a single $N$, which enters only on average (Hardy's $\Omega$-results). Here the $x$-side of each passage is exhausted (it is $G_m$), and the phases $c_0(k, j) = \{2\sqrt{N(nk + j)/k}\}$ across passages are the $n$-side of a Voronoi-type series sampled at Farey points, with sampling weights $G_m$. That is the object of Theorem N.

### 7.4 The $L^1$ wall, located

The tilted part has the Fourier expansion $\sum_h\sum_xe(hN/x)\,\Phi_h(\{N/x^2\})$ with

$$\Phi_h(\beta') = \frac{e(h\,a(\beta')) - 1}{2\pi ih},\qquad |\Phi_h| = \frac{|\sin(\pi h\delta)|}{\pi h} \le \delta(\beta') = 1 - a(\beta') \le \frac{1.43}{K_0}\ \text{pointwise}$$

(measured $\max\delta\cdot K_0 = 1.428$, mean $0.79$), while the $R$-Fourier series of $\Phi_h$ has $\ell^1$ norm $0.277$ at $\gamma = 10^{-6}$ ($0.329$ at $10^{-4}$), flat in $h$ up to $h \approx K_0/4$ and decaying like $(K_0/h)^{0.8}$ beyond ($0.245, 0.186, 0.141, 0.114$ at $h = 64, 114, 200, 300$, $\gamma = 10^{-6}$, $K_0 = 114.5$; FFT on $2^{22}$ points, converged to four digits, two codes). The triangle inequality over $R$ therefore loses the factor $\|\hat\Phi_h\|_{\ell^1}/\|\Phi_h\|_\infty = 0.28/(1.43/K_0) = 0.2K_0$: the amplitude is small but rough, structured at the scale $1/K_0^2$ of the Farey cells. The $h$-direction loses nothing ($\sum_Rw(h, R) = \Phi_h(0)$ has modulus $\gamma$). The box total $\sum_{h \le N}\sum_R|w(h, R)|$ is $0.67K_0$ at $\varepsilon = 0.25$, the same at both $\gamma$, confirming $\|w\|_1 \asymp K_0$ with a constant five times below $2.4K_0\ln(1/\varepsilon)$. A restriction to the small-$R$ window $R^2 \le h/\gamma$ does not help: its share of the per-$h$ mass is $0.29, 0.42, 0.59, 0.72, 0.77, 0.74, 0.67$ at $h = 1, 3, 10, 30, 64, 114, 200$, and the sawtooth-normalised cost $h\sum_{R^2 \le h/\gamma}|w(h, R)|$ climbs to $0.19K_0$ at $h \approx K_0$–$2K_0$. (Computed under a registered prediction, which failed in the direction stated; the figures are those after the correction of a normalisation error at $R = 0$ in the first run.)

*Elementary form.* The trivial bound per harmonic is $X\max|\Phi_h| = 1.25N^{1/3}$, and the requirement is $\varepsilon N^{1/3}$ in total over $h \le K_0$: a saving of $K_0/\varepsilon = 1.14XN^{-1/3}/\varepsilon$ per harmonic, i.e. a saving exponent $\eta/(1/3 + \eta)$ of $X$ ($1/3$ at the top), for amplitudes $G(\{N/x^2\})$ with $G$ bounded and arbitrary at scale $1/K_0^2$. The fibres $\{x : \{N/x^2\} \in \text{cell}\}$ are unions of intervals of length $K_0/3$ on which $hN/x \bmod 1$ is an arithmetic progression of step $hL$, whose centres carry the phases $e(h\sqrt{N(n + c)})$. At the top of the band (one interval per fibre) the tilted part is

$$\sum_J\bigl(\mathrm{hit}_J - \mathbb E\,\mathrm{hit}_J\bigr),\qquad \mathrm{hit}_J = \mathbf 1\bigl[\exists j < K_0/3 : \{u_J + jL_J\} \in [1 - \delta_J, 1)\bigr],$$

over the $2.6N^{1/3}$ consecutive intervals $J$ of length $K_0/3 \approx 0.4N^{1/6}$, with $u_J = \{N/x_J\}$ fast, $L_J = \{N/x_J^2\}$ and $\delta_J \approx 1/K_0$ slow (mean $0.79/K_0$; a window expects $0.26$ hits). Theorem N on the top third is the statement that these $N^{1/3}$ Bernoulli-like hits, driven by the fast coordinate against slowly moving windows, have $o(N^{1/3})$ total discrepancy at every $N$.

### 7.5 Numerical evidence

At $N = 10^{10}$, blocks $X = N^{0.48}$ and $N^{0.5}$, with the predictions registered before the run:

| | $X = 63\,096$ | $X = 10^5$ |
|---|---|---|
| passages, of which narrow | $960$, $955$ | $961$, $956$ |
| $K_0$, $k_1$ at the block centre | $50.1$, $2.9$ | $79.4$, $3.7$ |
| $C_{\rm tilt}$ | $-137.7$ | $-91.1$ |
| resolved: net, $\sum\lvert B\rvert$ | $-84.8$, $173.6$ | $-73.7$, $150.3$ |
| narrow: net, $\sum\lvert B\rvert$, $\sqrt{\sum B^2}$, rms | $-52.9$, $660$, $32.5$, $1.05$ | $-17.4$, $637$, $32.1$, $1.04$ |
| narrow $\sum\lvert B\rvert/\mu_{\rm block}$ | $0.64$ | $0.62$ |
| share of $\sum B^2$ in $m = \pm1$ | $0.35$ | $0.16$ |
| $k$ tested; fraction with $\lvert\sum_jG_1e(c_0)\rvert/\sqrt{\sum_j\lvert G_1\rvert^2} \in [0.3, 3]$ | $26$; $0.81$ | $41$; $0.95$ |

The per-$k$ sums over $j$ have square-root size (random-regime prediction: held); the net narrow sums are $1.6$ and $0.5$ standard deviations of their own square sum; the first harmonic is not dominant (prediction failed: a passage of $|I| \approx k$ points is near one full period, where the $m = \pm1$ geometric sums are small). Over the band the true count gives $(V - \sum\rho)/\mu_{\rm block}$ about $0.03$; the provable bound is $0.64$.

*Structured $N$.* A registered test over $2027$ values of $N$ near $10^9$ in eight families (squares, $2t^2$, $t^2 \pm 1$, smooth numbers, $k\cdot s^2$, primes, random) on two blocks: the true hull count gives $D = (V - \sum\rho)/\mu_{\rm block}$ with means $0.002$–$0.003$ (standard error $0.0025$), standard deviations $0.018$–$0.020$ and $\max|D| = 0.076$, the same for every family. No arithmetic structure of $N$ tested breaks the constant. The block standard deviation of $9$ vertices is far below a coherent reading of the band variance: the top block fluctuates little.

## 8. Open problems

1. **Theorem N.** Single-$N$ cancellation by any power in a sum of $\asymp N^{1/3}$ terms of root-mean-square size about $1$ with phases $2m\sqrt{N(nk + j)/k}$, $k \in (0.44\gamma^{-1/6}, 1.14\gamma^{-1/3}]$ ($N^{1/12}$ to $N^{1/6}$ at the top of the band), weighted by additive characters modulo $k$. We know of no result in print on sums of this type at a single argument, and prior art for short sums $\sum_{M \sim K}w(M)e(\alpha\sqrt M)$ with $\alpha \gg K^{3/2}$ has not been searched beyond recall.
2. **Theorem N for most $k$.** The sums over $j$ at fixed $k$ have square-root size on $81$–$95$ % of the $k$ tested. A proof for most $k$ (an average over $k$ with a power saving) would reduce Theorem N to the exceptional $k$, and the sum over $k \sim K_0$ of $e(lC/k^2)$ *is* in the van der Corput range; whether the Taylor obstruction can be circumvented by expanding around a different point for each $j$ has not been tried.
3. **Lemma E.** A written proof of $|A_\gamma(\beta)| \le (\rho - \gamma)^2/2$ from the Farey structure of the envelope would make Theorem 6.4 unconditional on the top block.
4. **Truncation bookkeeping** of Section 7.2 for all $\eta > 0$ (currently written for $\eta > 1/12$).
5. **The passage count constant.** The Farey count gives $0.30\,N^{1/3}$, measured $0.31$–$0.45$; it enters only the trivial bound.
6. **A pair-independent range.** All ranges of Theorem K depend on an exponent pair; a range independent of any pair would need the discrepancy of $(\{N/x\}, \{N/x^2\})$ at the bottom of the band from a different source. A Huxley-type theorem for the two-parameter family $\sum_{h,R}w(h, R)\sum_xe(hN/x + RN/x^2)$ was examined in the frame of Bourgain–Watt (arXiv 1709.04340) and Li–Yang (arXiv 2308.14859): there the labels are intervals of $N/x$ alone and the frequency-side route costs $0.2K_0$ on the small-$R$ part alone (Section 7.4), so no range beyond $h \ll K_0$ is free; the unconditional range stays $1/27$.
7. **The piece count** $P \ll R^{4/3 + o(1)}$ and the sharp constant $4/3$ in Lemma 3.4 are computed; proofs with the explicit constants are not written.
8. **The constant $c'$.** A closed form of the modular-surface integral that gives $2^{4/3}I/\pi^2$ directly from $\int_0^1\min_k(k^2\gamma + \|k\beta\|)\,d\beta$ is not known to us.

## Appendix A. Constants

| symbol | value | definition | status |
|---|---|---|---|
| $I$ | $2.712521697793$ | Balog–Deshouillers integral | literature |
| $c'$ | $0.692543094$ | $2^{4/3}I/\pi^2$; $\lim\gamma^{-1/3}\rho(\gamma)$ | proved modulo horocycle equidistribution and the companion's assembly; five decimals numerically |
| $K_0$ | $(3/2)^{1/3}\gamma^{-1/3} = 1.1447\,\gamma^{-1/3} = 1.1447\,XN^{-1/3}$ | bound on the deciding offset | proved (Minkowski) |
| $T_0$ | $(3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3}$ | bound on $1 - a$ | proved |
| $K_0T_0$ | $3/2$ | supremum in Lemma 4.3 | proved |
| $\sup\lvert k^{\ast}\rvert^3\gamma$ | $4/3$ | sharp form of Lemma 3.4 | computed |
| $\mathbb E\lvert k^{\ast}\rvert\gamma^{1/3}$ | $0.41$ | mean deciding offset | computed |
| $\rho K_0$ | $0.79$ | mean of $\delta\cdot K_0$ | computed |
| $\max\delta\cdot K_0$ | $1.43$ | | computed |
| singles, pairs, triples, union | $0.637288$, $0.019750$, $0.000293$, $0.617831$ | measures of Section 4.2 in units $\gamma^{1/3}$ | computed (two codes); singles limit exact |
| $\lVert C_2\rVert_2^2$ | $0.02151\,\gamma^{1/3}$ | pairs $+ 6$ triples | computed |
| $\mathrm{rms}\,F$, $\max\lvert F\rvert$ | $0.17449$, $0.416$ | Fresnel bump $F(c) = \int\psi(c + u^2)\,du$ | exact; computed |
| $k_1$ | $0.44\,\gamma^{-1/6}$ | resolution threshold | derived |
| $\lvert I\rvert$ | $0.88\,\gamma^{-2/3}/k$ | passage length | derived |
| passage count | $0.30\,N^{1/3}$ asymptotic; $0.31$–$0.45$ measured | per block | derived; computed |
| $\mu_{\rm block}$ | $c'N^{1/3}\ln 2 = 0.48\,N^{1/3}$ | block mean | |
| $c_A, c_{A'}$ | $0.25$ | Lemma E | computed |
| $J_\gamma$ | $\le 1.22/\gamma$ (asymptotic), $2/\gamma$; measured $0.87$–$0.89/\gamma$ | total slope jump of $h_\gamma$ | proved; computed |
| $\lVert\hat\Phi_h\rVert_{\ell^1}$ | $0.277$ ($\gamma = 10^{-6}$), $0.329$ ($10^{-4}$) | per-harmonic Fourier mass | computed |
| wall ratio | $0.2K_0$ | $\lVert\hat\Phi_h\rVert_{\ell^1}/\lVert\Phi_h\rVert_\infty$ | computed |
| $\delta(\eta)$ | $\tfrac1{21} + \tfrac{4\eta}7$ | discrepancy saving, pair $(1/6, 2/3)$ | proved modulo the pair |
| Theorem K saving | $\tfrac1{45} - \tfrac{3\eta}5$ (Farey), $\tfrac1{42} - \tfrac{17\eta}{14}$ (discrepancy, $\eta < 1/51$) | | |
| Huxley exponent | $131/416$ (2003); $23/73$ (1993) | marginal part | literature |

## Appendix B. Supplementary scripts

All scripts are Python 3 with `numpy`, `sympy` and `gmpy2`; each prints the numbers quoted and nothing else. Names are those of the supplementary material.

- `lemma.py`: locality check of Lemma 2.1 (local versus global vertex status at $N = 10^7, 10^8$; edge-length ratios).
- `ref_lemma1.py`: Lemma 2.2 in exact integer arithmetic, mismatch rates between $L_x$ and $\Phi$ on six blocks.
- `lemmaI_var.py`, `ref_interval.py`: Lemma 3.1 (one interval; mean interval length against $c'\gamma^{1/3}$).
- `verify_formula.py`, `ratio.py`: Theorem 3.2 and Corollary 3.3 on $32\,000$ sections; $\gamma k^{\ast 2}/(1 - a)$.
- `supC.py`: the sharp constant $4/3$ of Lemma 3.4 over all $p/q$, $q \le 600$.
- `kstar_scan.py`, `pieces.py`, `decomp.py`: the deciding offset, the variation $\mathrm{Var}(a)$, the piece count $P = 0.28R^{4/3}$.
- `gamma_shift.py`: the $\gamma$-sensitivity of $a$ against $\gamma^{-2/3}\Delta\gamma$ and $W^2\Delta\gamma$.
- `rho_formula.py`: $\gamma^{-1/3}\rho_W(\gamma)$ for $\gamma = 10^{-2}, \dots, 10^{-8}$.
- `farey_ie.py`, `ref_farey.py`: the measures of Section 4.2 (two codes, own seeds), depth and Farey-neighbour checks.
- `ref_body.py`: $7000$ random symmetric convex polygons of area $< 4$ (Lemma 4.2); the range formula for general exponent pairs; `ranges.py`.
- `l1_triangle.py`: the $L^1$ norm of the Vaaler approximation of one triangle.
- `l2lemma_check.py`: the $L^2$ step of Section 4.3 on a $512 \times 8192$ grid at $\gamma = 10^{-3}$.
- `step4.py`, `ref_blocks.py`, `ref_blocks2.py`: the block tables of Section 4.8 (three codes).
- Three-term identity and passage decomposition: identity to $10^{-17}$; regrouping $C_{\rm tilt} = \sum B$ to $10^{-14}$; the local law and the Fresnel closed form against measured passage sums at $N = 3\cdot10^8, 10^9, 10^{11}, 10^{12}$ (registered predictions and hashes included).
- `check_S.py`: exact $S$ with $\rho(\gamma_x)$ from exact envelope integrals, eight blocks at $N = 10^8, 10^9$; Lemma E measured at $\gamma = 10^{-3}, \dots, 10^{-6}$.
- Narrow-sum tables of Section 7.5 at $N = 10^{10}$ (registered); the split at $K_0^{3/4}$.
- Structured-$N$ test: $2027$ values near $10^9$ in eight families, two blocks, true hull count (registered); divisor-tie analysis with the per-$x$ window.
- `uprof.py`, `hprof.py`, `ref_fft3.py`: direct two-dimensional Fourier coefficients of the tilted indicator at $\gamma = 10^{-4}, 10^{-6}$ on $2^{20}$–$2^{22}$ points (two codes), per-harmonic masses, small-$R$ shares, box totals.
