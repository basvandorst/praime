# gapH133: Theorem K, a deterministic pointwise block law from the residue formulation (loops 869–876, fork, 26 Dec 2026, 00:05 UTC)

Files: `step1.py` (parametrisation check; `step1_1e8.out`, `step1_1e9.out`, json), `step2.py` (mean of the local functional and its variation; `step2.out`, `step2.json`), `step4.py` (single-$Y$ block deviations against the discrepancy of the residues; `step4_1e9.out`, `step4_1e10.out`, json).

Setting (h129, Lemma A): $V(Y) = \sum_{z < x \le A} L_x(Y)$, $L_x \in \{0, 1\}$ the strict-vertex indicator of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$ in the lower hull, decided by the points within $R(x) = 2x^{3/2}/\sqrt Y$. Blocks $[X, 2X]$, $X = Y^{1/3 + \eta}$, $0 \le \eta \le 1/6$; $N \asymp X$ points; $\gamma = Y/x^3$, so $R = 2/\sqrt\gamma = 2Y^{3\eta/2}$; the vertex density is $c'Y^{1/3}/x = c'\gamma^{1/3}$ with $c' = 0.692543$.

## 1. Parametrisation (proved; checked)

**Lemma 1.** For $|k| \le W = 1.5R + 3$ write $Y/(x + k) = (Y/x)(1 + k/x)^{-1} = (n + \alpha) - k\beta + k^2\gamma - k^3\delta + \dots$ with $n = \lfloor Y/x\rfloor$, $\alpha = \{Y/x\}$, $\beta = Y/x^2 = B + \beta'$ ($B = \lfloor\beta\rfloor$, $\beta' = \{\beta\}$), $\gamma = Y/x^3$, $\delta = Y/x^4$. The local heights are $n - kB + \lfloor\alpha - k\beta' + k^2\gamma - k^3\delta + \dots\rfloor$; the affine part $n - kB$ does not change the lower hull's vertex set. The remainder after the quadratic term is at most $\sum_{j \ge 3}|k|^jY/x^{j+1} \le 2W^3Y/x^4 \le 8(1.5)^3\,x^{1/2}Y^{-1/2}(1 + o(1)) \ll X^{1/2}Y^{-1/2}$. Hence
$$L_x(Y) = \Phi(\alpha_x, \beta'_x;\ \gamma_x) \quad\text{for all } x \in [X, 2X] \text{ outside an exceptional set of size } \ll X\cdot R\cdot X^{1/2}Y^{-1/2} \ll X^3/Y = X\cdot X^2/Y,$$
where $\Phi(\alpha, \beta'; \gamma)$ is the strict-vertex indicator at $k = 0$ of the lower hull of $\{(k, \lfloor\alpha - k\beta' + k^2\gamma\rfloor) : |k| \le W\}$. (A height error $\varepsilon$ changes a floor with probability at most $\varepsilon$ in $\alpha$; a changed floor at one of the $2W$ points can change the status at $0$: this is the crude bound $2W\varepsilon \ll X^2/Y$ per $x$; it is $\le Y^{-1/3 + 2\eta}$, negligible for $\eta < 1/6$.) $\Phi$ is piecewise constant in $(\alpha, \beta')$; the cells are cut by the $O(W^2)$ lines $\alpha - k\beta' + k^2\gamma \in \mathbb Z$, $|k| \le W$.

**Check (`step1.py`).** Mismatch between the exact $L_x$ and $\Phi(\alpha_x, \beta'_x; \gamma_x)$ (floating point, second order), per $x$-octave, all $x$ of the band:

| $Y$ | $X = z$ | $2z$ | $4z$ | $8z$ | $16z$ |
|---|---|---|---|---|---|
| $10^8$: mismatches / $n$ | 2/457 | 1/928 | 1/1856 | 1/3712 | 1/2287 |
| $10^9$: mismatches / $n$ | 2/993 | 2/2000 | 1/4000 | 2/8000 | 1/15100 |

Rates $\le 4\cdot10^{-3}$, not growing with $X^2/Y$ (which reaches $0.55$ at the top octave at $10^8$): the crude bound is far from sharp; the residual mismatches are at the level of floating-point ties and of the band-end truncation. Adding the cubic term does not reduce them (same counts within $\pm 3$), consistent with ties. Label: Lemma 1 proved with the crude error bound; the error is in practice $\lesssim 10^{-3}$ per $x$.

## 2. The mean of $\Phi$ is the vertex law (proved as an identity of models; checked)

Under $(\alpha, \beta')$ uniform on $[0, 1)^2$ the local pattern $\lfloor\alpha - k\beta' + k^2\gamma\rfloor$ is the real-parameter model of the vertex manuscript (the depth and slope of the curve at the point are uniform), so $\mathbb E\,\Phi(\cdot, \cdot; \gamma) = \rho(\gamma)$ is the vertex density of the law at curvature parameter $\gamma$, and $\rho(\gamma) \to c'\gamma^{1/3}$ as $\gamma \to 0$ (Theorem 3.1 of the locator note, proved modulo routine assembly). Monte Carlo (`step2.py`, $2\cdot10^5$ / $4\cdot10^4$ / $8\cdot10^3$ samples):

| $\gamma$ | $R = 2/\sqrt\gamma$ | $\mathbb E\,\Phi$ | $c'\gamma^{1/3}$ | ratio |
|---|---|---|---|---|
| $1$ | $2$ | $1.0000$ | $0.6925$ | $1.444$ |
| $0.125$ ($x = 2z$) | $5.7$ | $0.3691 \pm 0.0011$ | $0.3463$ | $1.066$ |
| $1.95\cdot10^{-3}$ ($x = 8z$) | $45$ | $0.0874 \pm 0.0006$ | $0.0865$ | $1.010$ |
| $3.05\cdot10^{-5}$ ($x = 32z$) | $362$ | $0.0223 \pm 0.0007$ | $0.0216$ | $1.032$ |
| $10^{-6}$ | $2000$ | $0.0081 \pm 0.0010$ | $0.0069$ | $1.17$ (underpowered) |

So the uniform $(\alpha, \beta')$ model reproduces the law to $1$–$3$ % for $R \ge 45$, with the known finite-size excess at the bottom ($R \lesssim 6$: every point is a vertex at $R \le 2$). The deterministic block mean below is $\sum_x\rho(\gamma_x)$, not $c'Y^{1/3}\ln 2$; the two differ by the finite-size factor only.

**Structure of $\Phi$ (computed, new).** Along $\alpha$ at fixed $\beta'$, $\Phi$ has exactly one interior jump on $[0, 1)$ in every one of $300$ random sections at $R = 5.7, 45, 362$ (grid $4000$): the set of offsets $\alpha$ at which $x$ is a vertex is a single cyclic interval $I(\beta')$ of mean length $\rho(\gamma)$. Along $\beta'$ at fixed $\alpha$ the number of jumps has mean $1.0, 3.1, 12.4$ and maximum $4, 36, 484$ at $R = 5.7, 45, 362$: the mean fits $0.25R^{2/3} = 0.25\,Y^\eta$ (the local denominator scale $q \asymp xY^{-1/3}$), the maximum $\approx 1.3R$. By the Banach indicatrix, the total variation of the endpoint function $a(\beta')$ of $I(\beta')$ equals the mean number of $\beta'$-jumps over $\alpha$, so the Hardy–Krause variation of $\Phi$ is
$$V_{\rm HK}(\Phi_\gamma) \ll 1 + \mathrm{Var}(a) \approx 1 + 0.25\,R^{2/3} = 1 + 0.25\,Y^{\eta}\quad\text{(computed)};\qquad V_{\rm HK} \ll R^2 \text{ (proved: the }k\text{-th point changes floor }|k|\text{ times)}.$$

## 3. Discrepancy of the residues for a single $Y$ (proved modulo recalled exponent pairs)

For one integer $Y$ the points $(\alpha_x, \beta'_x) = (\{Y/x\}, \{Y/x^2\})$, $x \in [X, 2X]$, have Weyl sums $S_{h,k} = \sum_x e(hY/x + kY/x^2)$. For $h \ne 0$ and $|k| \le hX/6$ the phase $f$ satisfies $f^{(j)} \asymp FX^{-j}$ with $F = hY/X \ge X$ (since $X^2 \le hY$), so an exponent pair $(\kappa, \lambda)$ gives $|S_{h,k}| \ll (F/X)^\kappa X^\lambda$ and the relative saving
$$\frac{|S_{h,k}|}{N} \ll (hY)^\kappa X^{\lambda - 1 - 2\kappa} = h^\kappa\,Y^{-s(\eta)},\qquad s(\eta) = (1 + 2\kappa - \lambda)\eta + \tfrac{1 + 2\kappa - \lambda}{3} - \kappa .$$
$(1/2, 1/2)$: $s = 3\eta/2$. $(1/6, 2/3)$: $s = 1/18 + 2\eta/3$. Bourgain's $(13/84, 55/84)$: $s = 4/63 + 55\eta/84$ (the $Y^{0.0635}$ of section 156 is this $4/63$). For $h = 0$, $k \ne 0$ the first-derivative test gives $|S_{0,k}|/N \ll Y^{-1/3 + 2\eta}/k$. Erdős–Turán–Koksma with $H \le X/6$:
$$D_N \ll \frac1H + \sum_{0 < h \le H}\frac{h^\kappa Y^{-s}}{h}\sum_{|k| \le H}\frac{1}{\max(1, |k|)} + \sum_{k \le H}\frac{Y^{-1/3 + 2\eta}}{k^2} \ll \frac1H + H^\kappa Y^{-s}\log^2H,$$
and $H = Y^{s/(1 + \kappa)}$ gives $D_N \ll Y^{-\delta(\eta) + \varepsilon}$ with $\delta = s/(1 + \kappa)$:
$$\delta_{(1/2,1/2)} = \eta,\qquad \delta_{(1/6,2/3)} = \tfrac1{21} + \tfrac{4\eta}{7},\qquad \delta_{\rm Bourgain} = 0.0550 + 0.567\,\eta .$$
(The pair $(1/6, 2/3)$ beats the trivial pair for $\eta < 1/9$. The $\gamma$-dependence across a block is handled by sub-blocks of length $X/Y^\varepsilon$, on which $\gamma$ is constant to $1 + O(Y^{-\varepsilon})$ and $\rho$ is continuous; the exponent-pair bound on a sub-interval of length $L$ is $(F/X)^\kappa L^\lambda$, a loss $Y^{\varepsilon(1 - \lambda)}$.)

**Koksma–Hlawka.** $\bigl|\sum_{x \in [X, 2X]}\Phi(\alpha_x, \beta'_x; \gamma) - N\rho(\gamma)\bigr| \le V_{\rm HK}(\Phi_\gamma)\,N\,D_N$. The block mean is $N\rho(\gamma) \asymp Nc'Y^{-\eta}$, so a power saving needs
$$V_{\rm HK}(\Phi_\gamma)\,Y^{-\delta(\eta)} \le Y^{-\eta - \delta'}\quad(\delta' > 0).$$

**Theorem K (block law for every $Y$).** For every integer $Y$ and every block $[X, 2X]$ with $X = Y^{1/3 + \eta}$,
$$\sum_{X < x \le 2X}L_x(Y) = \sum_{X < x \le 2X}\rho(\gamma_x)\,\bigl(1 + O(Y^{-\delta'})\bigr)$$
holds, with $\delta' > 0$ depending on $\eta$, in the following ranges:
- $0 \le \eta < 1/72$: proved modulo the exponent pair $(1/6, 2/3)$ (recalled; van der Corput's $AB$-process, classical), using the proved variation bound $V_{\rm HK} \ll R^2 = 4Y^{3\eta}$: condition $\tfrac1{21} + \tfrac{4\eta}7 > 4\eta$, i.e. $\eta < 7/504 = 1/72$. At $\eta = 0$ (the bottom block $[z, 2z]$, $R = 2$–$6$, $V_{\rm HK} = O(1)$) the error is $O(Y^{1/3 - 1/21 + \varepsilon})$: the bottom block, which h129 (section 165) listed as uncontrolled, IS controlled by the pair $(1/6, 2/3)$.
- $\eta < 14/567 \approx 1/40$: conditional on $V_{\rm HK}(\Phi_\gamma) \ll R$ (the measured maximum of the $\beta'$-jumps is $1.3R$; not proved): condition $\tfrac1{21} + \tfrac{4\eta}7 > \tfrac{5\eta}2$.
- $\eta < 1/30$: conditional on the measured mean variation $V_{\rm HK} \asymp R^{2/3} = Y^\eta$: condition $\tfrac1{21} + \tfrac{4\eta}7 > 2\eta$. With Bourgain's pair: $\eta < 0.0384$.
- Ceiling of the method: under the exponent-pair conjecture $(\varepsilon, 1/2 + \varepsilon)$, $\delta = 1/6 + \eta/2 - \varepsilon$ and the condition with $V_{\rm HK} \asymp Y^\eta$ is $\eta < 1/9$, i.e. $X \le Y^{4/9 - \varepsilon}$. No exponent pair reaches the top third of the band ($X > Y^{4/9}$) by this route.

In the log-scale measure of the band ($\ln x$ from $\tfrac13\ln Y$ to $\tfrac12\ln Y$) the proved range covers a share $6\cdot\tfrac1{72} = 8.3$ % of $\mu$, the conditional ranges $15$ % and $20$ %, the conjectural ceiling $67$ %.

## 4. The exact obstruction above the proved range (derived)

Two losses, both exact in exponent:
1. **Resolution.** The vertex event at $x$ is the event $\alpha_x \in I(\beta'_x)$ with $|I| \asymp \rho(\gamma) \asymp Y^{1/3}/X = Y^{-\eta}$. Counting such events across the block needs the residues $\{Y/x\}$ equidistributed at resolution $Y^{-\eta}$ with a power to spare; the best exponent pair gives $D_N \ll Y^{-\delta(\eta)}$ with $\delta(\eta) \le \max(\eta, \tfrac1{21} + \tfrac{4\eta}7)$, which exceeds $\eta$ only for $\eta < 1/9$, and the conjectural $\delta = 1/6 + \eta/2$ only for $\eta < 1/3$. 
2. **Variation.** The interval $I(\beta')$ moves with the slope residue $\beta'$ at the local denominator scale: $\mathrm{Var}(a) \asymp R^{2/3} = Y^\eta$ (computed; proved only $\ll R^2$). Koksma–Hlawka, or equivalently the $L^1$ Fourier norm of $\Phi$, pays this factor. A cell decomposition in $\beta'$ (fix $\beta'$ to the resolution at which $a$ is constant, equidistribute $\alpha$ inside the cell) avoids the factor only if the cells, $x$-intervals of length $\asymp (\text{resolution})/(2\gamma)$, are long enough for the Weyl sums to save at resolution $Y^{-\eta}$; with the resolution $Y^{-\eta}$ the cells have length $Y^{2\eta}/2$, on which the second-derivative test ($f'' = hY^{-3\eta}$) gives only $|S|/L \ll Y^{-\eta/2}$: no saving at the needed resolution. So the cell route is open as h129 said, and the block route pays $Y^\eta$.

Combined: the residue route proves the block law exactly where $\delta(\eta) > \eta + (\text{variation exponent})$; with the known pairs this is $\eta < 1/72$ (proved), $1/30$ (measured variation). Above $X = Y^{4/9}$ the method cannot work even conjecturally; there the depth-direction channel (Theorem H, sections 159, 162, 163: the smooth depth part $\ll Y^{\theta + \varepsilon}$ for every $Y$) is the complementary tool, and the two together still leave the slope-coupled part of the top third of the band without a deterministic pointwise bound.

## 5. Single-$Y$ numerics (computed; `step4.py`)

$Y = 10^9 + 7$ (blocks $X = z\cdot2^o$, $z = 1000$; law $= c'Y^{1/3}\ln 2 = 480.0$ per block) and $Y = 10^{10} + 19$ ($z = 2154$, law $1034.2$):

| block | $N$ | $V_{\rm block}$ | dev / law | $D^\ast$ (50×50) | $D_\alpha$ | $D_{\beta'}$ | $N D^\ast$ |
|---|---|---|---|---|---|---|---|
| $10^9$: $[z, 2z)$ | 999 | 593 | $+0.235$ | 0.033 | 0.033 | 0.021 | 33 |
| $[2z, 4z)$ | 2000 | 480 | $0.000$ | 0.041 | 0.041 | 0.006 | 82 |
| $[4z, 8z)$ | 4000 | 471 | $-0.019$ | 0.016 | 0.016 | 0.007 | 65 |
| $[8z, 16z)$ | 8000 | 459 | $-0.044$ | 0.026 | 0.018 | 0.021 | 204 |
| $[16z, A]$ | 15623 | 460 | $-0.025$ | 0.110 | 0.006 | 0.110 | 1720 |
| $10^{10}$: $[z, 2z)$ | 2153 | 1304 | $+0.261$ | 0.026 | 0.025 | 0.016 | 56 |
| $[2z, 4z)$ | 4308 | 1059 | $+0.024$ | 0.015 | 0.015 | 0.004 | 66 |
| $[4z, 8z)$ | 8616 | 1063 | $+0.028$ | 0.011 | 0.011 | 0.003 | 95 |
| $[8z, 16z)$ | 17232 | 1045 | $+0.010$ | 0.014 | 0.009 | 0.014 | 243 |
| $[16z, 32z)$ | 34464 | 1041 | $+0.007$ | 0.042 | 0.005 | 0.042 | 1453 |
| $[32z, A]$ | 31073 | 561 | $+0.010$ | 0.156 | 0.003 | 0.156 | 4850 |

Totals: $V = 2463$, $\mu = 2391.9$ (ratio $1.030$) at $10^9 + 7$; $V = 6073$, $\mu = 5726.2$ ($1.061$) at $10^{10} + 19$. Reading: (i) the bottom block carries the whole finite-size excess ($+24$–$26$ %, deterministic: $\rho(\gamma) > c'\gamma^{1/3}$ at $R \le 6$, section 2), the middle blocks are within $\pm 4.4$ % of the asymptotic law; (ii) $D_\alpha$ is at the random level $\asymp N^{-1/2}$ ($0.03$ at $N = 10^3$, $0.005$ at $3\cdot10^4$), $D_{\beta'}$ is far below random in the middle ($\{Y/x^2\}$ is a slow smooth sweep, a low-discrepancy sequence) and large in the top blocks ($0.11$–$0.16$: $Y/x^2 \in [1, 4]$ sweeps $O(1)$ units, as h129 predicted); (iii) the Koksma–Hlawka bound $V_{\rm HK}ND^\ast$ exceeds the observed block deviation by a factor $5$–$20$ even with $V_{\rm HK} = 1$ and is vacuous ($> $ the block mean) with the measured $V_{\rm HK} \asymp 3$–$12$ in the upper blocks: the block deviations do not track $D^\ast$ (correlation across the ten middle blocks is not significant with ten points), as expected when the bound is far from sharp.

## 6. Labels

| statement | label |
|---|---|
| Lemma 1 (local heights $= $ affine $+ \lfloor\alpha - k\beta' + k^2\gamma\rfloor$, error set $\ll X^3/Y$ per block) | proved; mismatch $\le 4\cdot10^{-3}$ per $x$ measured |
| $\mathbb E\,\Phi_\gamma = \rho(\gamma) \to c'\gamma^{1/3}$ | proved modulo the vertex law's assembly; ratios $1.066, 1.010, 1.032$ at $R = 5.7, 45, 362$ |
| vertex set in $\alpha$ is one cyclic interval; $V_{\rm HK} \ll 1 + \mathrm{Var}(a)$, $\mathrm{Var}(a) \approx 0.25R^{2/3}$ | computed (300 sections, no exception); $V_{\rm HK} \ll R^2$ proved |
| discrepancy $D_N \ll Y^{-\delta(\eta) + \varepsilon}$, $\delta = \tfrac1{21} + \tfrac{4\eta}{7}$ | proved modulo the exponent pair $(1/6, 2/3)$ (recalled) |
| Theorem K for $\eta < 1/72$ | proved modulo the pair |
| Theorem K for $\eta < 1/40$, $1/30$ | conditional on $V_{\rm HK} \ll R$, $\ll R^{2/3}$ (computed) |
| ceiling $X \le Y^{4/9}$ under the exponent-pair conjecture; nothing above | derived |
| bottom block $[z, 2z]$ controlled for every $Y$ (error $Y^{1/3 - 1/21 + \varepsilon}$) | proved modulo the pair; corrects section 165 (a) |
