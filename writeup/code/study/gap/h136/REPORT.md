# Referee of the response law (h131, GAP section 168) — fork h136, loops 887–890, 26 Dec 2026

Scope: `/home/bas/praime/writeup/code/study/gap/h131/NOTE.md` and its scripts, read-only; own code in this directory: `facts.py` (+ `facts.log`, `which.py`, `which.log`), `resp.py` (+ `resp.log`, `resp.json`), `cv.py` (+ `cv.log`). Convention of h131: band $Y^{0.41} < x \le \sqrt Y$, $\Lambda = 40$, profiles by the $\theta$-grid simulation of `common.py` (copied).

## 1. Exact vertex-local facts — holds after fix

Own implementation (`facts.py`, exact rationals for the argmax over all $q \le A - x_i$): at $Y = 10^6 + 3$ ($85$ vertices), $10^7 + 19$ ($222$), $10^6$ ($85$): argmax of $p'/q$ under $(x_i + q)(y_i - p') \ge Y + 1$ equals the actual right edge at every vertex ($0$ mismatches); the identity $a_v^2 = n_v^2W_v^2 - 4n_v\varepsilon_i$ holds to $10^{-6}$ relative for the edge direction and for $(q, p' + 1)$, $(q + 1, p')$ ($0$ failures); the equivalence $a_v \ge n_v - \varepsilon_i \iff$ near point in the region holds ($0$ failures). **Fix:** $a_v \ge 0$ and the chord-position formula $u_v = -\sqrt{W_v^2/4 - \varepsilon_i/n_v}$ fail at exactly one vertex per hull, the first one ($x = \lfloor Y^{0.41}\rfloor + 1$, the band start, `which.log`): there the chord of the first edge extends to the left of the band and the vertex sits on the right half of its chord ($a_v < 0$, $u_v > 0$). h131's own `vertex_check.log` shows this ($2$ violations at $10^6 + 3$, max error $0.58$) while NOTE.md section 1 says "0 failures at both $Y$": the text should read "0 failures at interior vertices; the band-start vertex violates $a_v \ge 0$ (the sign of $u$) by construction". The three facts are proved for interior vertices (the derivation is elementary and the checks agree).

## 2. The response law $r_v = f_v - \kappa_v m_v$ — holds; circularity absent

(a) **Circularity.** Yes, h131 measured $\langle\ell\rangle(x)$ from the same hulls it then predicted (12 log-$x$ bins of the edge lengths of the kernel run). It does not matter: the law value is available in closed form. Edges tile the $x$-range and the vertex law gives density $c'Y^{1/3}/x$ per unit $x$ (from $\mu = c'Y^{1/3}\ln(A/z) = \int c'Y^{1/3}\,dx/x$), so
$$\langle\ell\rangle_{\rm law}(x) = \frac{x}{c'Y^{1/3}},\qquad \kappa_v = \frac{q_v}{\langle\ell\rangle_{\rm law}(x_v)} = c'\,\frac{q\sqrt{p'/q}}{Y^{1/6}} = c'\,\frac{\sqrt{n_v}}{Y^{1/6}} = c'\Bigl(\frac{\lambda_v}{2}\Bigr)^{1/3}.$$
The law bins agree with the measured ones to $3$ % ($6.4, 7.3, \dots, 29.0$ against $6.2, 7.2, \dots, 28.7$, `resp.log`), and the closed form agrees with $q/\langle\ell\rangle_{\rm law}(x_v)$ to $2\cdot10^{-9}$. So $\kappa_v$ is a function of $\lambda_v$ alone (mean $0.729$ over $\lambda < 8$, h131: $0.732$), which settles item 6's smoothness question outright. With the law $\kappa$ on **300 fresh random $Y$** at $10^8$ (seed 136, own hulls): $\mathrm{corr}(V, R) = +0.899$, $\mathrm{corr}(V, P) = +0.004$, free fit $V \approx 0.98\,P - 0.86\,M_\kappa$, $R^2 = 0.821$, slope of $V$ on $R$ $0.84$; the circular (measured) $\kappa$ on the same $Y$ gives $0.897$, a constant $\kappa$ gives $0.642$. h131's numbers ($0.896$, $a = 1.00$, $b = -0.86$, $R^2 = 0.819$, const $0.636$) are reproduced.

(b) $m_v$ is computed from the comb model ($\theta$-grid mean of $(k - 1)_+$ on the first non-empty line, `common.profiles`), not measured. (c) Done above. (d) Centring: $V$ and $R$ are each centred by their own sample mean; $P$, $M_\kappa$ likewise; no shared mean term. Note also that with the law $\kappa$ the control variate below is a constant, so $R$ carries no hidden copy of $V$.

## 3. The displacement mechanism — holds in form, slope $-0.76$ not $-1$

Own test (`resp.py`, 60 hulls at $10^8$, $32\,030$ edges): for every edge of $x$-length $L_e = q(k - 1)$ count the vertices within $\pm3\langle\ell\rangle_{\rm law}(x_e)$ of its midpoint and subtract the expected $6$. Regression of the deficit on $L_e/\langle\ell\rangle$: slope $-0.760$, intercept $+0.99$ (the edge's own vertex). By bins of $L_e/\langle\ell\rangle$: $[0, 0.5)$ $+0.79$; $[0.5, 1)$ $+0.39$; $[1, 2)$ $+0.02$; $[2, 4)$ $-0.90$; $\ge 4$ $-3.77$ (mean $L/\langle\ell\rangle$ $4.42$, so $-0.86$ per unit). The mean-field value is $-1$ per unit of $L_e/\langle\ell\rangle$: the measured $-0.76$ to $-0.86$ matches the fitted coefficient $b = -0.85$ of the response sum. **Fix for the text:** the law as stated (one displaced edge per unit length) overshoots by about $15$ %; a long edge is partly compensated by shorter neighbours (the tight-hull memory of section 164). The derived coefficient should be quoted as $-1$ (mean field) with the measured $-0.8$.

## 4. Quadrature — holds (with one correction to the $\lambda \ge 2$ claim)

Profiles averaged over $16$ values of $s$ at $n$ for $10^8$ (`resp.log`), $\kappa = c'(\lambda/2)^{1/3}$:

| $\lambda$ | $\kappa$ | corr$(m, f)$ | $\max(m - f)$ | lag of $r$ behind $f$ (cycles) | amp $r$ / amp $f$ |
|---|---|---|---|---|---|
| 0.7 | 0.488 | 0.81 | 1.36 | 0.227 | 0.85 |
| 1.5 | 0.629 | 0.97 | 0.30 | 0.068 | 0.36 |
| 3.0 | 0.793 | 1.00 | 0.000 | 0.000 | 0.207 |
| 6.0 | 0.999 | 1.00 | 0.000 | (1.000) | 0.001 |

So: for $\lambda < 1$ the fundamental of $r$ lags $f$ by about a quarter cycle (h131: "about a quarter"), confirmed; at $\lambda = 1.5$ the lag is only $0.07$, so "for $\lambda < 2$ a quarter cycle" is too broad (h131's own kernel table shows $0.18$ for $[1, 2)$); for $\lambda \ge 3$, $m = f$ exactly ($k \le 2$ on every line that can be first; the chord of line $j \ge 1$ has $W < 2$ when $8(j + \varphi)/\lambda < 4$, which fails for $\lambda < 4$ at $j = 1$, but then line $0$ is non-empty first) and $r = (1 - \kappa)f$: in phase with amplitude $1 - \kappa = 0.207$ at $\lambda = 3$ (h131: $0.25$ measured for $[2, 4)$). **Correction:** the statement "$1 - \kappa \approx 0.27$ with $\kappa$ averaging $0.73$" hides that $\kappa$ runs from $0.49$ ($\lambda = 0.7$) to $1.0$ at $\lambda = 6.0 = 2/c'^3$ and exceeds $1$ beyond: the mean-field response changes sign at $\lambda \approx 6$ (an edge there is longer than the local mean and displaces more than itself). Whether the sign change is real is not tested by h131 (its $[4, 8)$ band has SNR $0.9$–$1.3$) and is left open here.

## 5. Long-period claim — holds, stronger on a fresh stretch

Own stretch of $1024$ consecutive $Y$ from $100\,031\,337$ (`resp.py`): $\mathrm{corr}(V, R) = 0.951$, $\mathrm{corr}(V, P) = 0.295$; $V$'s power share above period $1000$ is $0.486$; low-pass (period $> 1000$): $\mathrm{corr}(V_{\rm low}, R_{\rm low}) = 0.996$ and $R_{\rm low}$ explains $0.991$ of the low-frequency variance of $V$ ($P_{\rm low}$: correlation $0.40$). h131's stretch gave $0.876$ and $0.768$; the long-period channel is of the $R$ type on both, and on this stretch almost entirely so.

## 6. The consequence and what is unproved

**Smoothness.** Settled by the closed form: $\kappa_v = c'(\lambda_v/2)^{1/3}$, smooth in $\lambda$ (hence in $(n, {\rm slope})$ through $n$ only), no dependence on the slope $p'/q$ at all. **Structure of $m_v$.** $m_v(\varphi) = \mathbb E_\theta(k_j - 1)_+$ on the first non-empty line is, like $f_v = \mathbb P_\theta(k_j \ge 2)$, a $\theta$-average of a function of $(\varphi, \lambda_v, s_v)$ built from the same arcs (the comb centred at $\theta + js$, chord length $W_j(\varphi, \lambda, n)$); its $s$-average has the same union-of-arcs form as $\bar f_\lambda$ in `hullmodel.fbar_batch` with the arc indicator replaced by the arc count. So $r_v = f_v - c'(\lambda_v/2)^{1/3}m_v$ has exactly the analytic structure Theorem H (h120, refereed h128) uses: a profile in $\varphi$ depending on $(\lambda, s)$, smooth in $\lambda$ on log scale, with the Fourier coefficients in $\varphi$ decaying like $k^{-2}$ (continuous piecewise-$C^1$ in $\varphi$ for $m$ as for $f$; derived, not checked here). Theorem H's conclusion $R_{\rm smooth}(Y) \ll Y^{\theta + \varepsilon}$ for every $Y$ then holds modulo R1, R2 and h128's two derived steps; no new input beyond the closed form is needed. Label: derived + proved modulo the named inputs, as h131 says.

**The exact identity behind the mean field (new, proved + checked).** The tiling gives, for every $Y$,
$$C(Y) := \sum_{e}\frac{\ell_e}{\langle\ell\rangle_{\rm law}(x_e)} = c'Y^{1/3}\sum_e\frac{\ell_e}{x_e} = c'Y^{1/3}\ln\frac{A}{z} + O(1) = \mu(Y) + O(1),$$
a Riemann sum of $\int dx/x$ with steps of the edge lengths (`cv.py`: mean $533.10$, sd $0.18$ over $200$ $Y$ at $10^8$; $\mu = 532.92$; sd $V = 10.8$; corr$(C, V) = 0.12$). Hence exactly
$$V(Y) - \mu(Y) = \sum_v E_v\bigl(1 - \kappa_v(k_v - 1)\bigr) + O(1),$$
with $E_v$ the exact edge indicator and $k_v$ the exact lattice length of the edge. This is an identity, not mean field: it says $V - \mu$ is the sum over edges of $1 - \ell_e/\langle\ell\rangle$, a control variate with zero fluctuation subtracted. **The unproved step** is the replacement of each term by its $\theta$-average at the actual depth phase:
$$\sum_v\Bigl[E_v\bigl(1 - \kappa_v(k_v - 1)\bigr) - r_v(\varphi_v)\Bigr] = o\bigl(T\bigr)\quad\text{or at least} \ll (1 - 0.9^2)^{1/2}\,{\rm sd}\,V,$$
where $r_v(\varphi) = f_v(\varphi) - \kappa_vm_v(\varphi)$ is the $\theta$-average of the bracket. Measured: the residual has sd $\approx 0.44\,{\rm sd}\,V$ ($R^2 = 0.82$). A proof would need a bound on the shift-coupled ($\theta$-dependent) part of the weighted indicator $E_v(1 - \kappa_v(k_v - 1))$ at a single $Y$, i.e. the same floor-twisted sums as section 156/161 but with the weight $1 - \kappa(k - 1)$, which vanishes on edges of typical length (that is why the weighted residual is $0.44$ sd $V$ while the unweighted Mix is $\approx 1.3$ sd $V$). Why the weights help: the exact identity makes the typical edge nearly invisible, so only atypically short or long edges contribute $\theta$-noise.

## 7. Labels

- Section 1 facts: **proved for interior vertices, checked** (fix the "0 failures" sentence: the band-start vertex is the exception).
- Section 2 mechanism: **derived** as mean field; the part before the $\theta$-average is now an **exact identity** ($V - \mu = \sum_e(1 - \ell_e/\langle\ell\rangle_{\rm law}) + O(1)$, proved above, checked sd $0.18$).
- Section 3 registered predictions: **computed with registration**; P1, P3, P4, P5 hold; P2 half refuted as h131 says; the lag claim should be "about a quarter cycle for $\lambda \lesssim 1$, shrinking to $0.07$ at $\lambda = 1.5$ and $0$ for $\lambda \ge 3$".
- Section 4 numbers: **reproduced** independently with the law $\kappa$ (no circularity): $0.899$ / $0.004$ / $(0.98, -0.86)$ / $0.821$; displacement slope $-0.76$ (mean field $-1$).
- Section 5 consequence: **derived + proved modulo R1, R2, h128's derived steps**; the closed form $\kappa = c'(\lambda/2)^{1/3}$ removes the "smoothness of $\langle\ell\rangle(x)$" item from the modulo list.
- Open (unchanged): the $\theta$-average step is the single-$Y$ obstruction; the sign change of the mean-field response at $\lambda \approx 6$ untested.

Clock: 00:14 UTC.
