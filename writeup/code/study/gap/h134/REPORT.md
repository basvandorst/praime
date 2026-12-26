# gapH134: referee of Theorem K (h133/PROOF.md, GAP section 166) (loops 877–880, fork, 26 Dec 2026, 00:14 UTC)

Files: `ref_lemma1.py` (exact-integer mismatch; `lemma1_1e8.out`, `lemma1_1e9.out`, json), `ref_interval.py` (one-interval structure, exact threshold $a(\beta')$, pieces; `interval.out`, `interval.json`), `ref_blocks.py` (block table at $10^9 + 7$; `blocks.out`, json). Own code throughout; h133's scripts read only.

## Verdicts

| item | verdict |
|---|---|
| 1. Lemma 1 (parametrisation; exceptional set) | holds after fix: the exceptional-set bound is proved only via the 1-d discrepancy of $\{Y/x'\}$ (same pair), not by the "probability $\varepsilon$" sentence; mismatches reproduced with exact arithmetic |
| 2. $L_x = \Phi(\alpha, \beta'; \gamma)$, $\mathbb E\Phi = \rho(\gamma)$ | holds; label "proved modulo the vertex law in its affine-invariant local form", ratios $1.04, 1.02, 1.005$ at $R = 5.7, 45, 128$ |
| 3. one cyclic interval in $\alpha$ | holds, and is a theorem: $\Phi(\cdot, \beta') = 1[\alpha \ge a(\beta')]$ by monotonicity (proof below); $100/100$ sections at $R = 5.7, 45, 128$, $40/40$ at $362$, no counterexample, $0$ monotonicity failures |
| 4. discrepancy $D_N \ll Y^{-\delta(\eta) + \varepsilon}$ | holds after fix: the $h = 0$ line needs the second-derivative test for $k \ge Y^{3\eta}/2$ (harmless); the three $\delta$ values and the $H$ choice are right |
| 5. assembly (Koksma–Hlawka) | **fails as written, holds after fix**: $\Phi$ has a tilted boundary, so its Hardy–Krause variation is infinite and Koksma–Hlawka does not apply; the Fourier/Vaaler route gives the same bound with $V_{\rm HK}$ replaced by $P'$ = number of linear pieces of $a(\beta')$; proved range shrinks to $\eta < 1/103$ ($P' \ll W^3$, crude), $\eta < 1/72$ if $P' \ll R^2$, $\eta < 1/47$ on the measured $P' \asymp R^{1.2}$ |
| 6. block table $10^9 + 7$ | reproduced exactly (three blocks) |
| 7. label and novelty | Theorem K holds after fix for $0 \le \eta < 1/103$, proved modulo the exponent pair $(1/6, 2/3)$ and the vertex law; it is new relative to Theorems P and D: the first every-$Y$ statement with the exact constant for a part of the band (prior-art search needed in the main session) |

## 1. Lemma 1

Derivation right: $Y/(x + k) = (n + \alpha) - k\beta + k^2\gamma - k^3\delta + \dots$; the affine part $n - kB$ leaves the vertex set invariant; the remainder after the quadratic term is $\le 2W^3\delta(1 + o(1)) = 54\,x^{1/2}Y^{-1/2}$ (h133 wrote the constant $27$; immaterial). **Fix.** "A height error $\varepsilon$ changes a floor with probability at most $\varepsilon$ in $\alpha$" is a statement about a random $\alpha$; for one integer $Y$ the number of exceptional $x$ in a block is $\le (2W + 1)\cdot\#\{x' \in [X - W, 2X + W] : \{Y/x'\} \in [0, \varepsilon) \cup (1 - \varepsilon, 1)\} \le (2W + 1)N(2\varepsilon + D^{(1)}_N)$ with $D^{(1)}_N$ the one-dimensional discrepancy of $\{Y/x'\}$, which the $h \ne 0$, $k = 0$ modes bound by $Y^{-\delta(\eta) + \varepsilon}$ with the same pair. So the exceptional set is $\ll X^3/Y + WNY^{-\delta}$; relative to the block mean $Y^{1/3}$ the second term is $Y^{5\eta/2 - \delta}$, below $Y^{-\delta'}$ for $\eta < 14/567$: inside every range claimed. Label: proved modulo the pair (not unconditionally).

**Mismatch, exact integer arithmetic** (second-order floors $\lfloor(r_1x^2 - kr_2x + k^2Y)/x^3\rfloor$, $r_1 = Y \bmod x$, $r_2 = Y \bmod x^2$; third order likewise):

| $Y$, block | $n$ | mismatch 2nd | mismatch 3rd | $X^2/Y$ |
|---|---|---|---|---|
| $10^8$, $[465, 930]$ | 460 | 2 | 5 | 0.002 |
| $10^8$, $[3712, 7424]$ | 3713 | 1 | 2 | 0.14 |
| $10^8$, $[7424, 10^4]$ | 2287 | 1 | 2 | 0.55 |
| $10^9$, $[1001, 2000]$ | 994 | 2 | 2 | 0.001 |
| $10^9$, $[10^4, 2\cdot10^4]$ | 10001 | 2 | 2 | 0.10 |
| $10^9$, $[3\cdot10^4, 31623]$ | 1100 | 0 | 0 | 0.90 |

Same counts as h133 (so its mismatches were not floating-point ties but genuine Taylor truncation: at $x = 626$, $W = 7$, the fourth-order term $k^4Y/x^5 \approx 2.5\cdot10^{-3}$ at $k = 7$ changes a floor with the observed frequency). Rates $\le 4\cdot10^{-3}$, not growing with $X^2/Y$: the crude bound is far from sharp, as h133 says.

## 2. $\Phi$ and its mean

$\Phi$ is well defined on the torus: $\alpha \to \alpha + 1$ shifts all heights by $1$, $\beta' \to \beta' + 1$ by $-k$; both affine, hull invariant. Locality: Lemma A of h129 bounds the edge to the right of $x$ by $R(x)(1 + O(R/x))$, inside $W = 1.5R + 3$. The mean: under uniform $(\alpha, \beta')$ the configuration is the lattice in uniformly random position relative to a parabola of curvature $2\gamma$ (a horizontal lattice shift $u$ changes $\beta$ by $2\gamma u$, so $\beta'$ uniform is $u$ uniform over a parabola segment of length $1/(2\gamma) \gg R$); $\mathbb E\Phi$ is the hull-vertex density per unit $x$ of that model, which equals the vertex law's density $c'Y^{1/3}/x = c'\gamma^{1/3}$ as $\gamma \to 0$ by the law's affine invariance (section 38, registered; the manuscript's general-curve form). Own Monte Carlo (sections × 2000 $\alpha$): $\mathbb E\Phi = 0.3598, 0.0887, 0.0435, 0.0184$ at $R = 5.7, 45, 128, 362$ against $c'\gamma^{1/3} = 0.3445, 0.0869, 0.0433, 0.0216$: ratios $1.044, 1.021, 1.005$ and $0.85$ (40 sections only, underpowered). Label: proved modulo the vertex law in its affine-invariant form; h133's "identity of models" is right but leans on section 38.

## 3. One interval: a theorem

At fixed $\beta'$ the heights are $y_k = \lfloor\alpha + c_k\rfloor$, $c_k = -k\beta' + k^2\gamma$, $y_0 = 0$ on $[0, 1)$. As $\alpha$ increases each $y_k$ ($k \ne 0$) rises by $1$ exactly once, at $\alpha_k = 1 - \{c_k\}$. The strict-vertex condition is $\max_{k < 0}(y_0 - y_k)/|k| < \min_{k > 0}(y_k - y_0)/k$; raising $y_k$ for $k < 0$ lowers the left maximum or leaves it, raising $y_k$ for $k > 0$ raises the right minimum or leaves it. So the condition is monotone in $\alpha$ on $[0, 1)$ and $\{\alpha : \Phi = 1\} = [a(\beta'), 1)$ with $a(\beta') \in \{0\} \cup \{\alpha_k\}$ (or empty). Equivalently $\Phi = \bigwedge_{i < 0 < j}C_{ij}$ with $C_{ij}$: $|i|y_j + jy_i > 0$, each monotone, so $a = \max_{ij}a_{ij}$, $a_{ij} \in \{0, \alpha_i, \alpha_j, \infty\}$ with switches only at the wraps of $\{c_i\}, \{c_j\}$. Numerics: components histogram $\{1 : 100\}$ at $R = 5.7, 45, 128$ and $\{1 : 40\}$ at $362$; monotonicity failures $0$. (Consistent with h127's $\varphi_v = \{\delta_v\}$: a vertex iff the point is close enough to the curve.)

## 4. Discrepancy

$f = hY/x + kY/x^2$, $f'' = 2hY/x^3 + 6kY/x^4 \asymp hY/X^3$ for $|k| \le hX/6$ (automatic for $H \le X/6$); $f' \asymp hY/X^2 \ge Y^{1/3 - 2\eta} \ge 1$. With $\sum e(f) \ll (f')^\kappa N^\lambda$: relative saving $h^\kappa Y^{-s}$, $s = (1 + 2\kappa - \lambda)(1/3 + \eta) - \kappa$: $(1/2, 1/2)$: $3\eta/2$; $(1/6, 2/3)$: $1/18 + 2\eta/3$; $(13/84, 55/84)$: $4/63 + 55\eta/84$: all as stated. ETK: $D_N \ll 1/H + H^\kappa Y^{-s}\log^2H$, $H = Y^{s/(1 + \kappa)}$, $\delta = s/(1 + \kappa)$: $\eta$, $1/21 + 4\eta/7$, $0.05499 + 0.567\eta$: right. **Fix (harmless).** The $h = 0$ bound $|S_{0,k}|/N \ll Y^{-1/3 + 2\eta}/k$ (Kusmin–Landau) needs $|f'| = 2kY/x^3 < 1/2$, i.e. $k < Y^{3\eta}/2$; since $H = Y^\delta > Y^{3\eta}$ for $\eta > 1/51$, the larger $k$ need the second-derivative test, $|S_{0,k}|/N \ll k^{1/2}Y^{-1/6 - 2\eta} + k^{-1/2}Y^{-1/6 + \eta}$, which is $\le Y^{-\delta}$ for $\eta < 5/66$: no change to any range. The modes needed after the fix of item 5 have $|k| \le HW$ (slopes up to $W$), still $\le hX/6$ since $W \ll X$.

## 5. Assembly: Koksma–Hlawka does not apply; the Fourier route does, at the price $P'$

$\Phi(\alpha, \beta') = 1[\alpha \ge a(\beta')]$ where $a$ is piecewise linear in $\beta'$ with integer slopes $k \in [-W, W]$ (on a piece where the critical index is $k$, $a = 1 - \{-k\beta' + k^2\gamma\}$). The indicator of a region whose boundary is a tilted segment has infinite Vitali (hence Hardy–Krause) variation: a fine grid of mesh $h$ meets a segment of slope $k \ne 0$ in $\asymp (1 + |k|)\ell/h$ cells, each with $|\Delta^2\Phi| = 1$. So $V_{\rm HK}(\Phi_\gamma) = \infty$ and the Koksma–Hlawka step of h133 Section 3 is void; the quantity h133 measured ("$\beta'$-jumps at fixed $\alpha$", mean $0.25R^{2/3}$) is $\mathrm{Var}(a)$ by the Banach indicatrix, which controls the variation of $\Phi$ along lines, not the two-dimensional variation.

**Fix.** On a piece $J$ (constant critical index $k$) the exact identity $1[\{u\} + \{v\} \ge 1] = \{u\} + \{v\} - \{u + v\}$ gives
$$\Phi(\alpha_x, \beta'_x) = \{Y/x\} + \{c_k(x)\} - \{Y/x + c_k(x)\},\qquad c_k(x) = -kY/x^2 + k^2Y/x^3,$$
three one-dimensional sawtooth sums along smooth phases, with Weyl sums $S_{h,0}$, $S_{0,-hk}$-type and $S_{h,-hk}$ (the $x^{-3}$ term perturbs the derivatives by a relative $k^2/x \le W^2/X \ll 1$). Each is bounded by the 1-d Erdős–Turán/Vaaler inequality with the same exponent-pair input and the same $\delta(\eta)$, no variation factor. The restriction $1_J(\beta'_x)$ is handled by Vaaler majorants in $\beta'$ (modes $S_{0,j}$, which save $Y^{-1/6 + \eta}$, far more than needed). Summing over the $P'$ pieces (including the pieces where $\Phi \equiv 0$ or $\equiv 1$):
$$\Bigl|\sum_{x \in [X, 2X]}L_x(Y) - N\rho(\gamma)\Bigr| \ll P'\,N\,Y^{-\delta(\eta) + \varepsilon} + (\text{exceptional set of item 1}).$$
The power saving over the block mean $N\rho \asymp NY^{-\eta}$ needs $P'Y^{-\delta} \le Y^{-\eta - \delta'}$.

**Bounds on $P'$.** $a = \max_{ij}a_{ij}$; the index set $S(\beta')$ of candidates changes only at the $\sum_{|k| \le W}|k| \asymp W^2$ wrap events; between two events $a$ is the upper envelope of $\le 2W + 1$ lines, so $P' \ll W^3 \asymp 3.4R^3$ (proved, crude); $P' \ll R^2$ would need a bound on the kinks of the envelope that I could not prove (the jumps alone are $\le W^2$). Measured (`ref_interval.py`, exact $a(\beta')$ on grids of $8000$ or $3000$ $\beta'$):

| $R$ | $W$ | pieces $P'$ | jumps | slope changes | max slope | $P'/R$ | $\mathrm{Var}(a)$ | $0.25R^{2/3}$ |
|---|---|---|---|---|---|---|---|---|
| 5.7 | 11 | 5 | 2 | 3 | 2 | 0.88 | 1.09 | 0.80 |
| 45 | 70 | 81 | 28 | 53 | 8 | 1.8 | 3.29 | 3.16 |
| 128 | 195 | 293 | 92 | 201 | 16 | 2.3 | 6.26 | 6.35 |
| 362 | 546 | 1015 | 350 | 665 | 30 | 2.8 | 11.19 | 12.7 |

$P' \asymp R^{1.2}$ ($\log(1015/81)/\log(362/45) = 1.21$), i.e. $P' \asymp Y^{1.8\eta}$; $\mathrm{Var}(a) \asymp R^{0.6}$ confirms h133's $0.25R^{2/3}$; the slopes that occur are $\le 30 \ll W$ (only directions of small denominator are ever critical).

**Ranges after the fix** (condition $(\text{exponent of }P') + \eta < \delta(\eta) = 1/21 + 4\eta/7$):
- $P' \ll R^3 = Y^{9\eta/2}$ (proved): $\eta < 14/1449 = 1/103.5$;
- $P' \ll R^2$ (not proved): $\eta < 1/72$ (h133's range);
- $P' \asymp R^{1.2} = Y^{1.8\eta}$ (measured): $\eta < 0.0214 = 1/46.8$; with Bourgain's pair $\eta < 0.0246$;
- ceiling under the exponent-pair conjecture with the measured $P'$: $2.8\eta < 1/6 + \eta/2$, $\eta < 0.0725$, i.e. $X \le Y^{0.406}$ (h133's $Y^{4/9}$ used the smaller $V_{\rm HK}$ exponent $\eta$; with $P'$ the ceiling moves down).
At $\eta = 0$ (bottom block, $R = 2$–$6$, $P' = O(1)$) the error is $O(Y^{1/3 - 1/21 + \varepsilon})$: h133's bottom-block claim holds, and corrects section 165 (a) as stated. The exceptional-set term (item 1) is $Y^{5\eta/2 - \delta}$ relative, inside all ranges.

Three remarks. (i) The resolution obstruction of h133 Section 4 is unchanged. (ii) The variation obstruction is now the piece count $P'$ (exponent $1.2$ in $R$, proved $3$), not $\mathrm{Var}(a)$ (exponent $2/3$); the cell route's verdict is unchanged. (iii) The identity $\{u\} + \{v\} - \{u + v\}$ makes the dependence on $\beta'$ explicit: the vertex event on a piece is the carry in $\lfloor Y/x\rfloor + \lfloor c_k\rfloor$ versus $\lfloor Y/x + c_k\rfloor$, i.e. whether the point $x + k$ has "jumped"; this is the local form of h127's $\varphi_v = \{\delta_v\}$.

## 6. Block table at $Y = 10^9 + 7$ (own code, grid $40$)

| block | $N$ | $V$ | law | rel | $D_\alpha$ | $D_{\beta'}$ | $D^\ast$ |
|---|---|---|---|---|---|---|---|
| $[2000, 4000)$ | 2000 | 480 | 480.0 | $0.000$ | 0.039 | 0.006 | 0.039 |
| $[8000, 16000)$ | 8000 | 459 | 480.0 | $-0.044$ | 0.018 | 0.022 | 0.026 |
| $[16000, 31623)$ | 15623 | 460 | 471.8 | $-0.025$ | 0.006 | 0.110 | 0.110 |

Total $V = 2463$, $\mu = 2391.9$: identical to h133 (its $D_\alpha = 0.041$ at the first block is the grid-$50$ value; $0.039$ at grid $40$).

## 7. Label and novelty

Theorem K, corrected: for every integer $Y$ and every block $[X, 2X]$, $X = Y^{1/3 + \eta}$, $0 \le \eta < 1/103$, $\sum_{X < x \le 2X}L_x(Y) = \sum_x\rho(\gamma_x)(1 + O(Y^{-\delta'}))$, proved modulo (a) the exponent pair $(1/6, 2/3)$ (classical, recalled) and (b) $\mathbb E\Phi_\gamma = \rho(\gamma) \to c'\gamma^{1/3}$ (the vertex law in affine-invariant form). Conditional extensions: $\eta < 1/72$ ($P' \ll R^2$), $\eta < 1/47$ (measured $P'$). Since $\rho(\gamma_x)/c'\gamma_x^{1/3} \to 1$ for $\eta > 0$ ($R \to \infty$), this is the exact constant $c'$ on the band segment $Y^{1/3 + \varepsilon} < x \le Y^{1/3 + 1/103}$, about $6/103 = 5.8$ % of $\mu$ in log measure, at every $Y$ with no exceptional set; the bottom block itself carries its deterministic finite-size value $\sum\rho$ ($+24$ %). That reading is right: Theorem P gives the constant almost everywhere, Theorem D the exponent everywhere, and Theorem K the constant everywhere on a part of the band. Novelty relative to the literature cannot be checked from here (no web): the main session should search for pointwise results on the hull of lattice points near a hyperbola segment at a single $n$ (Alcántara et al. give bounds, not asymptotics).
