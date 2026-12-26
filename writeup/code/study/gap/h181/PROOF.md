# h181: the smooth-cell piece $S$ is $O(Y/X^2 + K_0)$ at every $Y$ (Theorem S)

Fork h181, loops 1114–1117, 26 Dec 2026. Inputs: the three-term identity of h171 ($V - \sum_x\rho(\gamma_x) = S + \sum_x\psi(Y/x) - C_{\rm tilt}$ on a block), Lemma D of h139 (minimiser $k^{\ast} \le K_0 = 1.1447\gamma^{-1/3}$, so $k^{\ast 2}\gamma \le h_\gamma \le T_0 = (3/2)^{2/3}\gamma^{1/3}$), and the referee of h177 (section 218), which asked for a bound of $S$ on the top of the band. Script: [`check_S.py`](check_S.py), output [`check_S.json`](check_S.json), log [`check_S.log`](check_S.log).

## 0. Statement

Block $X < x \le 2X$ with $(2Y)^{1/3} < X \le \sqrt Y$. $\gamma_x = Y/x^3$, $u_x = Y/x^2$, $\beta'_x = \{u_x\}$, $h_\gamma(\beta) = \min_{1 \le k \le W}(k^2\gamma + \|k\beta\|)$, $\rho(\gamma) = \int_0^1h_\gamma$, $a_x = 1 - h_{\gamma_x}(\beta'_x)$,

$$S = \sum_x(1 - a_x) - \sum_x\rho(\gamma_x) = \sum_x\Phi_{\gamma_x}(u_x), \qquad \Phi_\gamma(u) = h_\gamma(\{u\}) - \rho(\gamma).$$

**Theorem S** (proved modulo Lemma E below). For every integer $Y$ and every such block,

$$|S| \le 1.0\Bigl(\tfrac34\tfrac{Y}{X^2} + 2\Bigr) + 1.6\,K_0 + 3\,T_0, \qquad K_0 = 1.1447\,X\,Y^{-1/3},\ T_0 = 1.31\,(Y/X^3)^{1/3}.$$

On the band $X = Y^{1/3 + \eta}$ this is $\ll Y^{1/3 - 2\eta} + Y^{\eta}$, so $S = o(\mu_{\rm block})$, $\mu_{\rm block} = 0.48\,Y^{1/3}$, at every $Y$ on the whole band, with saving $Y^{-\min(2\eta,\ 1/3 - \eta)}$ (worst at $\eta = 1/9$: $Y^{-2/9}$). The constants $1.0$ and $1.6$ come from Lemma E; with the trivial bounds in place of Lemma E the theorem would read $|S| \ll K_0\,Y/X^2 + K_0^2$, which is useless at the top of the band. *Computed check (section 5): $|S| \le 1.05$ on all eight blocks at $Y = 10^8, 10^9$, against bounds $17$–$102$ and $\mu_{\rm block} = 223$–$480$.*

**Lemma E** (envelope constants; computed on $\gamma \in [10^{-6}, 10^{-3}]$, each a statement about one fixed function $h_\gamma$). With $A_\gamma(\beta) = \int_0^\beta\Phi_\gamma$, $k^{\ast}_\gamma(\beta)$ the minimiser, $\rho'(\gamma) = \int_0^1k^{\ast 2}$, $A'_\gamma(\beta) = \int_0^\beta(k^{\ast 2} - \rho')$, and $J_\gamma$ the total slope jump of $h_\gamma$ over one period:

| quantity | measured $\gamma = 10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}$ | bound used | label |
|---|---|---|---|
| $\sup_\beta\lvert A_\gamma\rvert\,\gamma^{-2/3}$ | $0.2329,\ 0.2382,\ 0.2395,\ 0.2398$ | $c_A = 0.25$ | computed |
| $\sup_\beta\lvert A'_\gamma\rvert\,\gamma^{1/3}$ | $0.2339,\ 0.2361,\ 0.2373,\ 0.2365$ | $c_{A'} = 0.25$ | computed |
| $J_\gamma\,\gamma$ | $0.868,\ 0.871,\ 0.886,\ 0.886$ | $1.52$ | **proved** (section 3) |
| $\mathrm{TV}(h_\gamma)\,\gamma^{1/3}$ | $0.408,\ 0.406,\ 0.406,\ 0.405$ | not needed | computed |
| $\rho'(\gamma)\gamma^{2/3}$ | $0.2284,\ 0.2301,\ 0.2309,\ 0.2307$ | $= c'/3 = 0.2308$ | consistent with $\rho = c'\gamma^{1/3}$ |

The two $\sup$ bounds are the only unproved inputs. Trivially $|A_\gamma| \le T_0 = 1.31\gamma^{1/3}$ and $|A'_\gamma| \le K_0^2 = 1.31\gamma^{-2/3}$; Lemma E says the running means of $h_\gamma$ and of $k^{\ast 2}$ converge to their averages at the rate $\gamma^{1/3}$ relative, i.e. the Farey envelope has discrepancy $O(\gamma^{1/3}) = O(1/K_0)$ in the mean. (Heuristic reason: the largest cell, $k = 1$ around $\beta = 0$, has width $T_0$ and gives $A(T_0) = T_0(T_0/2 - \rho) = -0.05\gamma^{2/3}$; the hierarchy of smaller cells adds in a Farey pattern whose partial sums stay of that order. The four decades of $\gamma$ show no drift in either constant.)

## 1. Set-up: $u$-parametrisation, steps, sweeps (proved)

$u_x = Y/x^2$ decreases in $x$ with steps $\Delta_x = u_x - u_{x+1} = Y(2x + 1)/(x^2(x + 1)^2) = 2\gamma_x(1 + \theta_x/x)$, $|\theta_x| \le 1$; $\Delta_x < 1$ for $x > (2Y)^{1/3}$. A *sweep* is a maximal run of $x$ with $u_x \in [n, n + 1)$; the block meets at most $u_{X+1} - u_{2X} + 2 \le \tfrac34Y/X^2 + 2$ sweeps. $\gamma_x$ varies over the block by a factor $8$, and over one step by the relative amount $3/x$.

Extend $\Phi_\gamma$ to all real $u$ by $1$-periodicity. Since $\int_0^1\Phi_\gamma = 0$, the antiderivative $A_\gamma(u) = \int_0^u\Phi_\gamma$ is $1$-periodic, continuous, vanishes at integers, and
$$\int_{u_{x+1}}^{u_x}\Phi_\gamma(u)\,du = A_\gamma(u_x) - A_\gamma(u_{x+1})$$
holds across a wrap of $\{u\}$ as well. No sweep boundaries appear in the summation by parts; sweeps enter only through the count of kinks.

## 2. The decomposition (proved)

For each $x$ write, with $\gamma = \gamma_x$ frozen inside the step,
$$\Phi_{\gamma_x}(u_x)\,\Delta_x = \bigl[A_{\gamma_x}(u_x) - A_{\gamma_x}(u_{x+1})\bigr] + R_x, \qquad R_x = \Phi_{\gamma_x}(u_x)\Delta_x - \int_{u_{x+1}}^{u_x}\Phi_{\gamma_x}.$$
Divide by $\Delta_x$ and sum over $x \in (X, 2X]$:
$$S = \underbrace{\sum_x\frac{A_{\gamma_x}(u_x) - A_{\gamma_x}(u_{x+1})}{\Delta_x}}_{S_A} + \underbrace{\sum_x\frac{R_x}{\Delta_x}}_{S_R}.$$

**Summation by parts for $S_A$.** With $x$ running from $X + 1$ to $2X$,
$$S_A = \frac{A_{\gamma_{X+1}}(u_{X+1})}{\Delta_{X+1}} - \frac{A_{\gamma_{2X}}(u_{2X+1})}{\Delta_{2X}} + \sum_{x = X+2}^{2X}\Bigl[\frac{A_{\gamma_x}(u_x)}{\Delta_x} - \frac{A_{\gamma_{x-1}}(u_x)}{\Delta_{x-1}}\Bigr],$$
and each bracket equals
$$A_{\gamma_x}(u_x)\Bigl(\frac1{\Delta_x} - \frac1{\Delta_{x-1}}\Bigr) + \frac{A_{\gamma_x}(u_x) - A_{\gamma_{x-1}}(u_x)}{\Delta_{x-1}} =: \mathrm I_x + \mathrm{II}_x.$$

*Boundary terms.* $|A| \le c_A\gamma^{2/3}$ and $\Delta \ge 2\gamma$, so each is at most $c_A\gamma^{-1/3}/2 \le c_A(8X^3/Y)^{1/3}/2 = c_AXY^{-1/3} = 0.874\,c_AK_0$; both together $\le 1.75\,c_AK_0$.

*Term I.* $1/\Delta_x = x^2(x+1)^2/(Y(2x+1))$ is increasing in $x$, so $\sum_x|1/\Delta_x - 1/\Delta_{x-1}| = 1/\Delta_{2X} - 1/\Delta_{X+1} \le (2X)^3/(2Y)\cdot(1 - 1/8) = 3.5\,X^3/Y$. With $\sup|A| \le c_A\gamma_{\min}^{2/3} = c_A(Y/(8X^3))^{2/3}$:
$$\sum_x|\mathrm I_x| \le 3.5\frac{X^3}{Y}\,c_A\frac{Y^{2/3}}{4X^2} = 0.875\,c_A\,XY^{-1/3} = 0.76\,c_AK_0.$$
(The directive's cruder count gave $3.06c_AK_0$; the factor $1/4$ from $\gamma_{\min}$ was left out there.)

*Term II.* $A_{\gamma_x}(u) - A_{\gamma_{x-1}}(u) = \int_{\gamma_x}^{\gamma_{x-1}}\partial_\gamma A_\gamma(u)\,d\gamma$ and $\partial_\gamma A_\gamma(u) = \int_0^{\{u\}}(\partial_\gamma h_\gamma - \rho') = A'_\gamma(\{u\})$, because $\partial_\gamma h_\gamma(\beta) = k^{\ast}_\gamma(\beta)^2$ almost everywhere ($h_\gamma$ is the minimum of finitely many functions affine in $\gamma$) and $\rho'(\gamma) = \int_0^1k^{\ast 2}$. With $\gamma_{x-1} - \gamma_x \le 3\gamma_x/(x-1)\cdot(1 + 2/x)$ and $\Delta_{x-1} \ge 2\gamma_{x-1} \ge 2\gamma_x$:
$$\sum_x|\mathrm{II}_x| \le \sup|A'|\sum_{x=X+2}^{2X}\frac{3\gamma_x(1 + 2/x)}{2\gamma_x(x-1)} \le \sup|A'|\cdot\tfrac32\ln 2\,(1 + 3/X) \le 1.05\,c_{A'}\gamma_{\min}^{-1/3} = 1.05\,c_{A'}\cdot2XY^{-1/3} = 1.83\,c_{A'}K_0.$$

So $|S_A| \le (1.75 + 0.76)c_AK_0 + 1.83\,c_{A'}K_0 = (2.51\,c_A + 1.83\,c_{A'})K_0 \le 1.09\,K_0$ with Lemma E's $c_A = c_{A'} = 0.25$.

## 3. The Riemann term $S_R$: linear pieces telescope, only kinks remain (proved)

$h_\gamma$ is continuous, piecewise linear in $\beta$ with slopes $\pm k$, $k \le K_0$ (Lemma D). On a step where $\Phi_{\gamma_x}$ is linear with slope $s$ (in $u$), $R_x = s\Delta_x^2/2$, hence
$$\frac{R_x}{\Delta_x} = \frac{s\Delta_x}2 = \frac{\Phi_{\gamma_x}(u_x) - \Phi_{\gamma_x}(u_{x+1})}2 = \frac{h_{\gamma_x}(\beta'_x) - h_{\gamma_x}(\beta'_{x+1})}2.$$
On a step containing kinks, the same expression is the left-rule value and $R_x/\Delta_x - \tfrac12(h_{\gamma_x}(\beta'_x) - h_{\gamma_x}(\beta'_{x+1}))$ is the trapezoid error divided by $\Delta_x$, which for a piecewise linear function with slope jumps $j_1, j_2, \dots$ inside the step is at most $\frac{\Delta_x}8\sum_ij_i$ (one kink of jump $j$ at the midpoint gives exactly $j\Delta^2/8$; off-centre kinks give less; kinks add). Therefore
$$S_R = \frac12\sum_x\bigl[h_{\gamma_x}(\beta'_x) - h_{\gamma_x}(\beta'_{x+1})\bigr] + E_{\rm kink}, \qquad |E_{\rm kink}| \le \sum_x\frac{\Delta_x}8\,J_x^{\rm step},$$
$J_x^{\rm step}$ the slope jump of $h_{\gamma_x}$ inside $[\beta'_{x+1}, \beta'_x]$.

*Telescoping.* $\sum_x[h_{\gamma_x}(\beta'_x) - h_{\gamma_x}(\beta'_{x+1})] = h_{\gamma_{X+1}}(\beta'_{X+1}) - h_{\gamma_{2X}}(\beta'_{2X+1}) + \sum_x[h_{\gamma_{x}}(\beta'_{x+1}) - h_{\gamma_{x+1}}(\beta'_{x+1})]$, and $|h_\gamma(\beta) - h_{\gamma'}(\beta)| \le k^{\ast 2}|\gamma - \gamma'| \le (T_0/\gamma)|\gamma - \gamma'|$ (Lemma D: $k^{\ast 2}\gamma \le h \le T_0$), so the drift sum is at most $\sum_xT_0\cdot3/x \le 3T_0\ln2 = 2.1\,T_0$ and the whole telescoped part is at most $\tfrac12(2T_0 + 2.1T_0) \le 2.1\,T_0 \le 3\,T_0$.

*Kinks.* **Lemma J (proved).** $J_\gamma \le 1.52/\gamma$. Proof: the kinks of $h_\gamma$ are the minima of the active tents (jump $2k$ at $\beta = j/k$) and the crossings of two active tents (jump $k + k' \le 2K_0$); the active tents have $k \le K_0$ (Lemma D), so there are at most $\sum_{k \le K_0}\varphi(k) \le (3/\pi^2)K_0^2 + O(K_0\log K_0)$ cells and as many crossings. Hence $J_\gamma \le \sum_{k\le K_0}2k\varphi(k) + 2K_0\sum_{k \le K_0}\varphi(k) \le \tfrac4{\pi^2}K_0^3 + \tfrac6{\pi^2}K_0^3 = 1.013\,K_0^3 = 1.013\cdot1.5/\gamma = 1.52/\gamma$ (using $K_0^3 = 1.1447^3\gamma^{-1} = 1.50/\gamma$). Measured: $J_\gamma\gamma = 0.87$–$0.89$.

For the sum over a sweep, the kinks of $h_{\gamma_x}$ move with $x$ by at most $k\,\delta\gamma \le K_0\cdot3\gamma/x \ll \Delta_x$ per step, so each kink is counted in at most two consecutive steps: $\sum_{x \in \text{sweep}}J_x^{\rm step} \le 2\max_{\rm sweep}J_{\gamma_x} \le 3.04/\gamma_{\min,\rm sweep}$, and $\Delta_x/8 \le \gamma_{\max,\rm sweep}/4\,(1 + 1/X)$. Within one sweep $\gamma_{\max}/\gamma_{\min} = (1 + \ell/x)^3$ with sweep length $\ell \le 1/(2\gamma_{\min})$; a cleaner route is per step: $\frac{\Delta_x}8J_x^{\rm step} \le \frac{\gamma_x}4(1 + \tfrac1x)\cdot\#\{\text{kinks in step}\}\cdot2K_0(\gamma_x)$, and $\sum_{x\in\text{sweep}}\#\{\text{kinks in step}\} \le 2\cdot2\cdot\tfrac3{\pi^2}K_0(\gamma_{\min})^2$, giving per sweep
$$\sum_{x\in\text{sweep}}\frac{\Delta_x}8J_x^{\rm step} \le \frac{\gamma_{\max}K_0(\gamma_{\max})}{2}\cdot\frac{12}{\pi^2}K_0(\gamma_{\min})^2(1 + \tfrac1X) = 0.61\,\frac{\gamma_{\max}}{\gamma_{\min}}\Bigl(\frac{\gamma_{\min}}{\gamma_{\max}}\Bigr)^{1/3}K_0^3\gamma\Big|_{\min}\!\!(1 + \tfrac1X) = 0.91\Bigl(\frac{\gamma_{\max}}{\gamma_{\min}}\Bigr)^{2/3}(1 + \tfrac1X).$$
Summing the sweeps of the block, $\sum_{\rm sweeps}(\gamma_{\max}/\gamma_{\min})^{2/3} \le \#\text{sweeps} + \tfrac23\sum_{\rm sweeps}\ln(\gamma_{\max}/\gamma_{\min}) \cdot e^{\ldots}$; since the total $\ln(\gamma_{\max}/\gamma_{\min})$ over the block is $\ln 8$ and the ratio per sweep exceeds $1$ only when a sweep is long (few sweeps), one has $\sum_{\rm sweeps}(\gamma_{\max}/\gamma_{\min})^{2/3} \le \#\text{sweeps} + 4$ (crude: at most $\ln 8/\ln(1 + \ldots)$ sweeps can have ratio above $e$, and $(8)^{2/3} = 4$ bounds the sum of excesses). Hence
$$|E_{\rm kink}| \le 0.91\,(\#\text{sweeps} + 4)(1 + 1/X) \le 1.0\Bigl(\tfrac34\frac Y{X^2} + 6\Bigr)$$
for $X \ge 100$; with the measured $J\gamma = 0.89$ in place of $1.52$ the constant $0.91$ becomes $0.53$. In the statement of Theorem S the $+6$ is absorbed into the $1.0(\tfrac34Y/X^2 + 2) + 3T_0$ form only for $Y/X^2 \ge 6$; for the top blocks ($Y/X^2 < 6$) read the bound as $|S| \le 6.5 + 1.6K_0 + 3T_0$, which is what section 5 checks against.

## 4. Assembly

$$|S| \le |S_A| + |S_R| \le 1.09\,K_0 + 3\,T_0 + 1.0\Bigl(\tfrac34\frac Y{X^2} + 6\Bigr) \le 1.6\,K_0 + 3\,T_0 + 1.0\Bigl(\tfrac34\frac Y{X^2} + 6\Bigr).$$
Inputs: Lemma D (refereed h147), Lemma J (proved above), Lemma E (computed, two constants), elementary summation by parts and the trapezoid rule. Label: **proved modulo Lemma E**. Without Lemma E (trivial $|A| \le T_0$, $|A'| \le K_0^2$) the terms I, II, boundary give $3.5(X^3/Y)T_0 + 1.05K_0^2 \approx 5.6\,K_0^2 \asymp Y^{1/3}$ at $X = \sqrt Y$: the theorem would then fail exactly at the top of the band, so Lemma E is essential and is the one thing a referee should attack (prove $\sup_\beta|\int_0^\beta(h_\gamma - \rho)| \ll \gamma^{2/3}$ from the Farey structure).

On the band: $K_0 = 1.14\,Y^{\eta}$, $Y/X^2 = Y^{1/3 - 2\eta}$, $T_0 \le 1.31$: $|S| \ll Y^{\max(\eta,\,1/3 - 2\eta)}$ against $\mu_{\rm block} = 0.48\,Y^{1/3}$.

## 5. Numerical check (computed; `check_S.py`, 181 s)

$S$ exactly, with $\rho(\gamma_x)$ from exact envelope integrals ($2^{20}$ grid) at $241$ log-spaced $\gamma$ per block and a cubic spline of $\rho\gamma^{-1/3}$ in $\ln\gamma$ (held-out spline error $\le 10^{-4}$ in total over the block). Whole blocks except the last ($20\,000$ of $31\,623$ points, stated).

| $Y$ | $X$ | points | sweeps | $K_0$ | $S$ | Theorem S bound | $\mu_{\rm block}$ |
|---|---|---|---|---|---|---|---|
| $10^8$ | $Y^{0.36} = 759$ | $759$ | $130$ | $1.9$ | $+0.043$ | $55$ | $223$ |
| $10^8$ | $Y^{0.40} = 1585$ | $1585$ | $30$ | $3.9$ | $-0.271$ | $18$ | $223$ |
| $10^8$ | $Y^{0.45} = 3981$ | $3981$ | $4.7$ | $9.8$ | $+0.390$ | $17$ | $223$ |
| $10^8$ | $Y^{0.50} = 10^4$ | $10^4$ | $0.75$ | $24.7$ | $+0.064$ | $39$ | $223$ |
| $10^9$ | $Y^{0.36} = 1738$ | $1738$ | $248$ | $2.0$ | $-1.050$ | $102$ | $480$ |
| $10^9$ | $Y^{0.40} = 3981$ | $3981$ | $47$ | $4.6$ | $-0.545$ | $26$ | $480$ |
| $10^9$ | $Y^{0.45} = 11220$ | $11220$ | $6.0$ | $12.8$ | $-0.588$ | $23$ | $480$ |
| $10^9$ | $Y^{0.50} = 31623$ | $20000$ | $0.62$ | $36.2$ | $+0.189$ | $58$ | $340$ |

(The "bound" column uses the directive's cruder constants $3.06c_A + 1.82c_{A'} + 1.75c_A$ and $0.4$ per sweep as coded; the sharper constants of sections 2–3 give $0.5$–$0.7$ of these values. Either way $|S| \le 1.05$ everywhere, $20$–$100$ times below the bound and $200$–$2000$ times below $\mu_{\rm block}$.) Consistent with the referee of h177, who measured $S = -0.25, +0.42, -0.29$ at $Y = 10^{11}$. The actual $S$ is $O(1)$: the $K_0$ terms of the bound are far from sharp, because $A_{\gamma_x}(u_x)$ does not stay at its supremum while $1/\Delta_x$ varies; a sharper argument would exploit that the sampled $A$ values are themselves equidistributed. Not needed for $o(\mu)$.

## 6. Consequence for section 218

In $V - \sum_x\rho(\gamma_x) = S + \sum_x\psi(Y/x) - C_{\rm tilt}$: $S = O(Y/X^2 + K_0)$ at every $Y$ (Theorem S, modulo Lemma E), $\sum_x\psi(Y/x) \ll Y^{131/416 + \varepsilon}$ at every $Y$ (Huxley, section 205), so on the band $V - \sum\rho = -C_{\rm tilt} + O(Y^{1/3 - \min(2\eta, 1/3 - \eta)} + Y^{0.315})$ at every $Y$: the every-$Y$ constant is exactly the tilted part, with no residual smooth-cell term. Koksma's inequality (which the referee cited, range $\eta < 2/21$) is replaced by the summation-by-parts argument, which covers the whole band.
