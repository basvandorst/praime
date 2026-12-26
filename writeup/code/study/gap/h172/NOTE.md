# h172: Cauchy–Schwarz over the minimiser cells and the large-sieve mean square (loops 1065–1070)

Fork hand-off, 26 Dec 2026, about 05:10 UTC. The sandbox refused every shell command in this fork (safeguard on conversation content), so this note holds derivations only: no computation was run. Labels: derived = pencil derivation with explicit constants; heuristic = relies on a generic-spacing assumption stated where used; registered = a prediction for the main session to test.

## 0. Setting (recalled from sections 197, 200, 206)

Block $X < x \le 2X$, $\gamma = Y/x^3 \approx Y/X^3$, $\rho = 0.6925\,\gamma^{1/3}$, block mean $\mu_B = \sum_x \rho(\gamma_x) \approx 0.69\,Y^{1/3}$ (since $X\gamma^{1/3} = Y^{1/3}$), $K_0 = 1.1447\,\gamma^{-1/3} = 1.1447\,XY^{-1/3}$, $T_0 = 1.31\,\gamma^{1/3}$. Three-term form (h171): $L_x = (1 - a) + \psi(\alpha) - \psi(\alpha - a)$ with $\alpha = \{Y/x\}$, $a = a(\{Y/x^2\})$; the identity is elementary ($\psi(\alpha) - \psi(\alpha - a) = a$ if $\alpha \ge a$, $a - 1$ otherwise). On the cell $S_k$ where $k$ is the minimiser with sign $s$, $\alpha - a = Y/x + skY/x^2 + k^2\gamma_x - \text{const}$, so the tilted part is $\sum_k A_k$, $A_k = \sum_{x \in S_k}\psi(f_{k,s}(x))$.

The Farey route bounds $|\sum_k A_k| \le \sum_k |A_k| \le (L^1 \text{ of the cell functions} \approx K_0\log(1/\varepsilon)) \cdot \max_{B}|S|$ with the box $|B| = 80K_0/(\varepsilon\rho)^2$ and $\max|S| \le 1.4\,\varepsilon^{-1/6}Y^{1/9}X^{1/2}$ for the pair $(1/6, 2/3)$, giving $\eta < 1/27$.

## 1. Bookkeeping: $K_0 \to \sqrt{K_0}$ (derived)

Suppose $\sum_k|A_k| \le \sqrt{K_0}\,(\sum_k|A_k|^2)^{1/2}$ and the mean square has the Farey quality $\sum_k |A_k|^2 \le (\sum_k \|w_k\|_1^2)\max|S|^2$ with $\sum_k\|w_k\|_1^2 \approx \log^2(1/\varepsilon)$ (the sum of the squared cell $L^1$ norms is $O(1)$ up to logs because $\sum_k m_k = 1$ and each cell function has $L^1 \ll \log(1/\varepsilon)$ in its own frequencies). Requirement: $\sqrt{K_0}\log(1/\varepsilon)\max|S| \le \varepsilon\,0.69\,Y^{1/3}$.

- Pair $(1/6, 2/3)$: $1.07\,X^{1/2}Y^{-1/6}\cdot 1.4\,\varepsilon^{-1/6}Y^{1/9}X^{1/2} = 1.5\,XY^{-1/18}\varepsilon^{-1/6} \le 0.69\,\varepsilon Y^{1/3}$, i.e. $X \le 0.46\,\varepsilon^{7/6}Y^{7/18}$: $\eta < 1/18 = 0.0556$ (33 % of the band), against $1/27$.
- General pair $(k, l)$ with $\max|S| \approx (Y/X^2)^k X^l$ on the $r$-dominant lines: $Y^{\eta/2}\cdot Y^{k}X^{l - 2k} \le Y^{1/3 - 1/6}$ gives $\eta/2 + k + (l - 2k)(1/3 + \eta) < 1/6$, i.e. $\eta < \frac{1/6 - k - (l - 2k)/3}{1/2 + l - 2k} = \frac{1 - 2l - 2k}{3(1 + 2l - 4k)}$: $(1/6, 2/3) \to 1/18$ (check: $(1 - 4/3 - 1/3)$ is negative, so the $r$-dominant form is not the binding one; the binding bound in 197 is the mixed range with $Y^{1/9}X^{1/2}$, used above), Bourgain $(13/84, 55/84)$: via the same mixed-range form $\max|S| \approx Y^{k/(1+k)\cdot\ldots}$ I do not redo here; conjectural $(0, 1/2)$: $\max|S| = X^{1/2 + o(1)}$, requirement $1.07\,XY^{-1/6} \le Y^{1/3}$, i.e. $X \le Y^{1/2}$: the whole band, with no room at the top (equality at $X = \sqrt Y$).

So $\sqrt{K_0}$ instead of $K_0$ would be worth $1/18$ unconditionally and the whole band conditionally. The question is whether the mean square can be bounded without paying $K_0$ twice.

## 2. The exact quadratic form and its large-sieve bound (derived)

Write $\theta_x = (\{Y/x\}, \{Y/x^2\})$ and treat $k^2\gamma_x$ and the sub-block variation of $\gamma$ as smooth weights (bounded variation $O(1)$ per cell, partial summation). Expanding $\psi$ (Vaaler, degree $N = 1/(\varepsilon\rho)$) and the cell indicator $1_{S_k}(x) = \sum_\sigma \hat c_k(\sigma)e(\sigma Y/x^2)$ (support $|\sigma| \le 0.53K_0N$ to relative accuracy $\varepsilon$; the shift $skY/x^2$ adds $|r|k \le NK_0$), every $A_k$ is a linear form in the block sums
$$S(\nu) = \sum_{X < x \le 2X} e(\nu\cdot\theta_x), \qquad \nu = (r, \sigma) \in B = [-N, N] \times [-N', N'],\ N' \approx 1.5\,K_0N,$$
namely $A_k = \sum_{\nu} w_k(\nu)S(\nu)$ with $w_k(r, \sigma) = c_r\,\hat c_k(\sigma - rsk)$, $w_k(0, \cdot) = 0$. The $w_k(\nu)$ are the torus Fourier coefficients of $\Psi_k(\alpha, \beta') = \psi(\alpha - a_k(\beta'))1_{\text{cell }k}(\beta')$, so by Parseval
$$\|w_k\|_2^2 = \int_{\text{cell }k}\int_0^1\psi^2 = m_k/12, \qquad \sum_k\|w_k\|_2^2 = 1/12, \qquad \max_k\|w_k\|_2^2 \le T_0/12 = 0.11\,\gamma^{1/3}.$$
(Cells overlap only at Farey neighbours, measure $0.02\gamma^{1/3}$, so $\sum_k m_k = 1 + O(\gamma^{1/3})$.)

Then, with $W$ the $K_0 \times |B|$ matrix $(w_k(\nu))$,
$$\sum_k|A_k|^2 \le \lambda_{\max}(WW^{\ast})\sum_{\nu \in B}|S(\nu)|^2 \le \lambda_{\max}\,\Delta\,X,$$
where $\Delta$ is the large-sieve constant of the point set $\{\theta_x\}$ for the box $B$ (the largest eigenvalue of the Gram matrix $G_{x,x'} = D_N(\theta_{x,1} - \theta_{x',1})D_{N'}(\theta_{x,2} - \theta_{x',2})$, Dirichlet kernels), and $0.11\gamma^{1/3} \le \lambda_{\max}(WW^{\ast}) \le 1/12$ (Frobenius bound above, largest row below). This chain is exact; the only inputs are Parseval and the definition of $\Delta$. The parent's figure "$|B|X\cdot O(1) = 190\,Y^{1/3}/\varepsilon^2$" inverted $\rho^2$: with $\rho^2 = 0.476\,Y^{2/3}/X^2$,
$$|B| = \frac{80K_0}{(\varepsilon\rho)^2} = \frac{192\,X^3}{\varepsilon^2 Y} = \frac{192}{\varepsilon^2\gamma}, \qquad |B|X = \frac{192\,X^4}{\varepsilon^2Y}.$$
Note $X\gamma = Y/X^2 \ge 1$ on the band, so $|B| \le 192X/\varepsilon^2$: the box is at most a constant times the number of points, and $\Delta \ge \max(|B|, X)$ always (traces of the two Gram matrices).

## 3. The large-sieve constant of the curve points (derived + heuristic)

Consecutive points move by $(\gamma x, 2\gamma) \bmod 1$: the second coordinate is monotone with step $2\gamma$ and makes $\gamma X = Y/X^2$ sweeps over the block ($1$ to $4$ sweeps on the top third, $Y^{1/3}$ sweeps at the bottom); the first coordinate has step $\gamma x \gg 1$, so it is "random" mod 1. For $x' = x + d$: $\theta_2$ differs by $2\gamma d(1 + O(d/x))$ and $\theta_1$ by $d\phi - d^2\gamma + \dots \bmod 1$ with $\phi = \{Y/x^2\}$.

Two points interact at box scale when $|d| \le D = 1/(2\gamma N')$ and $\|d\phi - d^2\gamma\| \le 1/N$. Since $D^2\gamma = 1/(4\gamma N'^2) \ll 1/N$, the quadratic drift never wraps within a sweep: at box scale the sequence is the arithmetic progression $d\phi$.

(a) Generic $x$ (heuristic: $\phi$ not within $1/(ND)$ of a rational with denominator $< N$): among the $D$ partners in $\theta_2$-range, about $2D/N = 1/(\gamma|B|) = \varepsilon^2/192 < 1$ are within $1/N$ in $\theta_1$; the Schur row sum is $\approx |B| + N'(D\log N + N) = |B|(1 + o(1)) + \log N/(2\gamma)$, and $1/(2\gamma) = X^3/(2Y) \le X/2$. Other sweeps add one chance partner per sweep: $N\cdot(Y/X^2)$ in the worst case, which is $\le |B|$ only for $X \ge Y^{5/12}(\varepsilon/2.5)^{1/4}$.

(b) Cluster $x$ (derived): if $\phi = \{Y/x^2\} \le 2\gamma N'/N \approx 2.3\,\gamma^{2/3}$ then the $m = D = 1/(2\gamma N')$ consecutive points $x, \dots, x + D$ are pairwise within $(1/N, 1/N')$: a cluster of $m$ coincident points at box scale, whose block of the Gram matrix has eigenvalue $\approx m|B|$. With $N' = 1.5K_0N = 2.48\,\gamma^{-2/3}/\varepsilon$:
$$m = \frac{1}{2\gamma N'} = 0.20\,\varepsilon\,\gamma^{-1/3} = 0.18\,\varepsilon K_0.$$
Such clusters exist: the proportion of $x$ with $\{Y/x^2\} \le 2.3\gamma^{2/3}$ is $2.3\gamma^{2/3}$, i.e. $2.3\,Y^{2/3}/X \ge 2.3\,Y^{1/6}$ points per block. Hence, as a lower bound that no spacing argument can beat,
$$\Delta \ge |B|\max(1, 0.18\,\varepsilon K_0)\,(1 + o(1)).$$
This is the $K_0$ loss returning in the mean square: the minimiser cells of $\{Y/x^2\}$ near $\beta' = 0$ are exactly where the curve points pile up in the torus at the resolution the box needs. For fixed $\varepsilon$ and $Y \to \infty$ the cluster regime $m > 1$ is the asymptotic one ($K_0 = 1.14Y^\eta \to \infty$); at $Y = 10^8$, $\eta = 1/18$, $\varepsilon = 0.25$ one has $m = 0.13$, so computable instances sit in the regime $\Delta \approx |B|$.

Upper bounds. Schur gives $\Delta \le \max_x\sum_{x'}|D_N||D_{N'}|$; with the standard lemma $\sum_{d \le L}\min(N, 1/\|d\phi + c\|) \ll (L/q + 1)(N + q\log q)$ per sweep this is $\ll |B|(1 + m) + \log N/\gamma + N\cdot Y/X^2$: provable, elementary, no exponent pairs. The last term is the "one chance coincidence per sweep" and it is harmless on the top third ($Y/X^2 \le Y^{1/6} \ll N'$ there? $N' = 2.48X^2Y^{-2/3}/\varepsilon$, and $Y/X^2 \le N'$ iff $X \ge 0.8\,\varepsilon^{1/4}Y^{5/12}$). So the provable Schur bound is $\Delta \ll |B|(1 + m)$ only for $X \ge Y^{5/12}$, and $\Delta \ll NY/X^2$ below that.

## 4. Resulting ranges (derived from 2 and 3)

Write the requirement as $\sqrt{K_0\lambda_{\max}\Delta X} \le \varepsilon\,0.69\,Y^{1/3}$, $\lambda_{\max} \le 1/12$.

- Regime $\Delta \approx |B|$: $K_0\lambda\Delta X \le 1.14XY^{-1/3}\cdot\frac{1}{12}\cdot\frac{192X^4}{\varepsilon^2Y} = \frac{18\,X^5}{\varepsilon^2Y^{4/3}}$, root $4.3\,X^{5/2}Y^{-2/3}/\varepsilon$, so $X \le 0.56\,\varepsilon^{4/5}Y^{2/5}$: $\eta < 1/15 = 0.0667$. With the optimistic $\lambda_{\max} = 0.11\gamma^{1/3}$ the exponent is the same ($\gamma^{1/3}$ only trades a constant for $\varepsilon$-powers: root $2.6X^{5/2}Y^{-2/3}\varepsilon^{-1/2}$), still $1/15$.
- Regime $\Delta \approx |B|\cdot 0.18\varepsilon K_0$ (the asymptotic one): $K_0\lambda\Delta X \le 3.8\,X\gamma^{-5/3}/\varepsilon = 3.8\,X^6Y^{-5/3}/\varepsilon$, root $1.95\,X^3Y^{-5/6}\varepsilon^{-1/2}$, so $X \le 0.7\,\varepsilon^{1/2}Y^{7/18}$: $\eta < 1/18 = 0.0556$, the same number as the bookkeeping of Section 1 for the pair $(1/6, 2/3)$, now with no exponent pair at all.
- But the provable Schur bound holds only for $X \ge Y^{5/12}$ ($\eta \ge 1/12$), where both lines above already fail ($1/18 < 1/15 < 1/12$). Below $Y^{5/12}$ Schur gives $\Delta \ll NY/X^2$ and then $K_0\lambda\Delta X \approx 0.14\,XY^{1/3}/\varepsilon$, root $0.37X^{1/2}Y^{1/6}\varepsilon^{-1/2}$, which is $\le \varepsilon Y^{1/3}$ only for $X \le 7\varepsilon^3Y^{1/3}$: nothing.

So: the large-sieve mean square route gives $\eta < 1/18$ (asymptotically $1/18$, $1/15$ in the pre-asymptotic regime) IF $\Delta \ll |B|(1 + 0.18\varepsilon K_0)$ on the whole block, which is what the true eigenvalue should be by the generic-spacing analysis (a); but the elementary Schur proof of that bound only works where the route no longer helps. The gap is precisely the "one chance coincidence per sweep" term, i.e. a bound for $\sum_{j \le Y/X^2}\min(N, 1/\|\phi_j d_j + c_j\|)$ over the sweeps with $\phi_j = \{Y/(x + j/(2\gamma))^2\}$: that these $Y/X^2$ phases are not all near rationals of small denominator at once is again an equidistribution statement for $\{Y/x^2\}$ along an arithmetic progression of $x$ with step $1/(2\gamma) = X^3/(2Y)$, of the same family as the sums the route was meant to avoid. On the top third ($X \ge Y^{5/12}$ covers $\eta \ge 1/12$, i.e. $X \ge Y^{0.4167}$, half the band) no such input is needed, but there the mean square is too large anyway: the honest final range of the large-sieve route with only elementary inputs is empty, and with the generic-spacing hypothesis it is $1/18$.

## 5. Verdict (labels)

- Cauchy–Schwarz over cells with a mean square of Farey quality would give $\eta < 1/18$ unconditionally and the whole band under the conjectural pair (derived; a bookkeeping statement, not a theorem).
- The mean square $\sum_k|A_k|^2$ is exactly $\le \lambda_{\max}(WW^{\ast})\,\Delta\,X$ with $\lambda_{\max} \le 1/12$ (derived, exact) and $\Delta$ the two-dimensional large-sieve constant of the curve points $(\{Y/x\}, \{Y/x^2\})$ for the box $N \times 1.5K_0N$ (derived).
- $\Delta \ge |B|\max(1, 0.18\varepsilon K_0)$ because of clusters at $\{Y/x^2\} \approx 0$ (derived): the $K_0$ loss reappears, damped to $\sqrt{\varepsilon K_0}$ in the final bound, which is why the route still beats the triangle inequality on paper.
- Ranges: $1/15$ pre-asymptotic, $1/18$ asymptotic, if $\Delta \ll |B|(1 + m)$ (heuristic: generic spacing across sweeps); provable by Schur only for $X \ge Y^{5/12}$, where the bound is useless; with elementary inputs alone the range is empty (derived).
- Failure point: not the cells' spacing within a sweep (clusters cost only $\sqrt{\varepsilon K_0}$) but the $Y/X^2$ sweeps of the second coordinate below $X = Y^{5/12}$: the Schur bound cannot exclude one coincidence per sweep. A large-sieve inequality for points on the curve $(Y/x, Y/x^2)$ with constant $|B| + O(X)$ would give Theorem K on $\eta < 1/18$ with no exponent pair; it is itself an equidistribution statement for $\{Y/x^2\}$ along progressions of step $X^3/(2Y)$.

Registered predictions for the main session (no data seen; computable in minutes): (P1) at $Y = 10^7$, $X = \lfloor Y^{1/2}\rfloor$, $\varepsilon = 0.25$ (so $N = 85$, $N' \approx 2100$, $|B| \approx 7.2\cdot10^5$, $m = 0.74$), the largest eigenvalue of the real Gram matrix $G_{x,x'} = D_N(\Delta\theta_1)D_{N'}(\Delta\theta_2)$ over the $3162$ block points lies in $[1.0, 2.5]\,|B|$; (P2) at fixed $N = 85$ and $N' \in \{100, 200, 400\}$ (so $m = 15.6, 7.8, 3.9$) the ratio $\Delta/|B|$ is within a factor $2$ of $0.5\,m$ to $m$ and decreases with $N'$ (cluster law); (P3) for the exact cell sums at $Y = 10^8$, $X = Y^{0.45}$: $\sum_k|A_k|$ is within a factor $1.5$ of $\sqrt{K_0\sum_k|A_k|^2}$ (the $|A_k|$ are of comparable size, so Cauchy–Schwarz over cells loses little), and $\sum_k|A_k|^2$ is between $0.5$ and $3$ times $X/12$ (square-root cancellation inside the cells). If P3 holds, the whole band is within reach of a mean-square theorem at square-root quality, with equality at $X = \sqrt Y$.

No scripts: the fork's sandbox refused every command.
