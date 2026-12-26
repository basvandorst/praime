# Referee of the marginal-part argument of h168 (loops 1057–1060, 26 Dec 2026, 04:58 UTC)

Target: h168/NOTE.md, "The marginal part at a single $Y$": $M(Y) = \sum_{x}\bar F_{\gamma_x}(1 - \alpha_x)$ and $M - \sum_x\rho(\gamma_x) \ll Y^{131/416 + \varepsilon}$ at every $Y$. Own code: `ref_marginal.py` (exact $\bar F$ by a union of intervals, exact $M$ on a block, the Abel-step total variation, the scale-free check; `ref_marginal.json`, `.log`), `ref_subsums.py` (sawtooth partial sums on the block; `ref_subsums.json`, `.log`). Setting: $Y = 10^8$, block $X < x \le 2X$, $X = 3981 = Y^{0.45}$, $\gamma_x \in [1.98\cdot10^{-4}, 1.58\cdot10^{-3}]$. No web access; the Huxley citation is recalled.

## 1. Identities (verified)

- $\bar F_\gamma(t) = 1 - \mathrm{meas}\bigcup_{k^2\gamma < t}\bigcup_j\bigl(j/k - r_k, j/k + r_k\bigr)$, $r_k = (t - k^2\gamma)/k$: exact form of $\mathrm{meas}\{\beta' : \min_k(k^2\gamma + \|k\beta'\|) \ge t\}$ (h139 Theorem 1). Check: $\rho(\gamma) = \int_0^\infty\bar F_\gamma(t)\,dt$ gives $\rho/\gamma^{1/3} \in [0.69212, 0.69307]$ on the block against $c' = 0.69254$: **holds**.
- Sawtooth identity, sign convention $\psi(u) = u - \lfloor u\rfloor - 1/2$: $\lfloor u + t\rfloor - \lfloor u\rfloor = t + \psi(u) - \psi(u + t)$, so $\#\{x : 1 - \alpha_x \le t\} = tX + \sum_x(\psi(Y/x) - \psi(Y/x + t))$ **up to the divisors $x \mid Y$**: with $1 - \alpha_x := (-Y \bmod x)/x$, a divisor has $1 - \alpha_x = 0 \le t$ but $\lfloor Y/x + t\rfloor - \lfloor Y/x\rfloor = 0$. Measured at $t = 0.01, 0.05, 0.1, 0.2$: count $-$ floor-difference $= 4 = \#\{x \in \text{block} : x \mid Y\}$ exactly; floor-difference and sawtooth form agree to $10^{-8}$. The discrepancy is $\le d(Y) = Y^{o(1)}$, harmless; the NOTE does not mention it (**minor fix**: add "$+ O(d(Y))$").
- Main term: $\sum_x\int t\,(-d\bar F_{\gamma_x}(t)) = \sum_x\int_0^\infty\bar F_{\gamma_x}\,dt = \sum_x\rho(\gamma_x)$: exact, so the main term of the slice decomposition is exactly the NOTE's $\sum_x\rho(\gamma_x)$ (**holds**).
- Numbers on the block: $M = 189.76$, $\sum_x\rho(\gamma_x) = 222.79$, difference $-33.0$; sawtooth partial sums $\max_{x'}|\sum_{X < x \le x'}(\psi(Y/x) - \psi(Y/x + t))| = 6.8, 20.5, 62.5, 41.6$ at $t = 0.01, 0.03, 0.1, 0.2$ (and $59.5$ for $\psi(Y/x)$ alone), against $\sqrt X = 63$, $Y^{131/416} = 331$, $Y^{1/3} = 464$. One $Y$ says nothing about the exponent; it is consistent with $-33 = O(\text{TV}) \times O(\max\text{partial sum})$ below.

## 2. The shifted sawtooth sum and Huxley's theorem (recalled; the key input)

**What is recalled.** Huxley, *Exponential sums and lattice points III*, Proc. London Math. Soc. (3) 87 (2003), 591–609: for the circle problem $P(x) \ll x^{131/416}(\log x)^{18637/8320}$ and for the divisor problem $\Delta(x) \ll x^{131/416}(\log x)^{26947/8320}$. The method (the book *Area, Lattice Points and Exponential Sums*, 1996, and the papers I–III) is a general theorem on $\sum_{M < m \le M_2 \le 2M}\psi(T F(m/M))$ for $F$ in a class defined by bounds and non-vanishing of derivatives up to order 3 or 4 on the interval (the "first and second spacing problems" depend only on that class); the 2003 improvement is in the second spacing problem and is **stated for the general class**, the circle and divisor results being its two applications. Confidence: high (0.9) that the 131/416 bound holds for the general sum $\sum\psi(TF(m/M))$ under Huxley's conditions, with the same exponent in $T$ in the range relevant here ($M \asymp T \asymp \sqrt Y$ at the top block, and smaller $M$ below); certain (1.0) that $23/73$ (papers I–II, 1993) holds for the general class. Either exponent is below $1/3$: saving exponents $1/3 - 131/416 = 0.01843$, $1/3 - 23/73 = 0.01826$. **The conclusion of the NOTE does not depend on which of the two applies.**

**The shift.** $\sum_{x \sim X}\psi(Y/x + t) = \sum_x\psi(TF(x/X))$ with $F(u) = 1/u + tX/Y$, $T = Y/X$. A constant shift of $F$ changes no derivative of order $\ge 1$; Huxley's class conditions are on $F', F'', F''', F''''$ (and the constants depend on the class), so the bound is uniform in $t \in [0, 1]$. The circularity $\psi(u + t) = \psi(u) + t - \mathbf 1[\{u\} \ge 1 - t]$ in the brief is not used by the NOTE and is not needed. **Holds.**

**Sub-intervals.** Huxley's sums run over $M < m \le M_2 \le 2M$ (the lattice-point count of a convex curve is assembled from such pieces); the bound for a sub-interval of a dyadic block has the same form. The Abel step below needs exactly this. **Holds** (recalled form of the statement).

**Scale.** The bound $\sum_{x \sim X}\psi(Y/x) \ll Y^{131/416 + \varepsilon}$ for every $X \le \sqrt Y$ is what the divisor-problem proof uses blockwise (the hardest block is $X \asymp \sqrt Y$; smaller blocks are trivially $\le X$ or better). Summing $O(\log Y)$ blocks over the band costs a log, absorbed in $\varepsilon$. The band restriction $x > z$ is irrelevant. The NOTE says this correctly. **Holds.**

## 3. The Abel step (the step the NOTE waves; now verified)

Writing $\bar F_{\gamma_x}(s_x) = \int_0^{1.31\rho_x}\mathbf 1[s_x \le t]\,w_x(t)\,dt$ with the $t$-density $w_x = -\partial_t\bar F_{\gamma_x} \ge 0$, $\int w_x\,dt = 1$:
$$M = \int_0^{T_0}\sum_xw_x(t)\,\mathbf 1[s_x \le t]\,dt,\qquad\sum_xw_x(t)\mathbf 1[s_x \le t] = \sum_x(w_x(t) - w_{x+1}(t))S_x(t) + w_{2X}(t)S_{2X}(t),$$
$S_x(t) = \sum_{X < x' \le x}\mathbf 1[s_{x'} \le t] = t(x - X) + \sum_{x'}(\psi(Y/x') - \psi(Y/x' + t)) + O(d(Y))$. The $t(x - X)$ part reassembles to $\sum_x\rho(\gamma_x)$ exactly (Section 1). The remainder is bounded by
$$\Bigl(\int_0^{T_0}\sum_x|w_x(t) - w_{x+1}(t)|\,dt + \int_0^{T_0}w_{2X}(t)\,dt\Bigr)\cdot\max_{t, x}|E_x(t)| = (\mathrm{TV} + 1)\cdot\max|E|,$$
$E_x(t)$ the shifted sawtooth partial sum. The NOTE claims $\mathrm{TV} = O(1)$. Measured on the block (gamma grid of $160$ points over the factor $8$, $600$ $t$-cells, exact $\bar F$): $\mathrm{TV} = 1.80$ (lower bound from the two end densities alone: $1.24$). Why it is $O(1)$ uniformly: $\bar F_\gamma(t) = G(t\gamma^{-1/3}) + \text{small}$ (scale-free form: $\max_u|G_{\gamma_{\min}} - G_{\gamma_{\max}}| = 0.0084$, $L^1$ difference $0.0024$ over a factor $8$ in $\gamma$), and for an exactly scale-free density $\int dt\int d\gamma\,|\partial_\gamma w_\gamma(t)| = \frac13\ln\frac{\gamma_{\max}}{\gamma_{\min}}\int_0^{T_0}|G' + uG''|\,du$, a constant times $\ln 8$ per dyadic block. Lipschitz check: $\sup_t|\partial\bar F/\partial\ln\gamma| = 0.49$, $\int dt\sup_\gamma|\partial_{\ln\gamma}\bar F| = 0.044$. So the Abel step is **correct and costs a factor $\le 2.8$ per dyadic block** (computed on this block; the scale-free structure makes the constant uniform in $Y$ up to the $o(1)$ correction of h139's Theorem C $= c'$). The NOTE's "one partial summation in $x$ (total variation $O(1)$)" is right but should say what is varied (the $t$-density, integrated in $t$) and give the constant. **Holds, with the derivation now written.**

Total: $|M - \sum_x\rho(\gamma_x)| \le \sum_{\text{blocks}}(\mathrm{TV} + 1)\max|E| + O(d(Y)) \ll Y^{131/416 + \varepsilon}$ (or $Y^{23/73 + \varepsilon}$), uniformly in $Y$.

## 4. The pieces question of the brief

No splitting of $x$ into short pieces is needed: Abel summation in $x$ with the smooth weight $w_x(t)$ does the whole block at once, and the sub-interval sawtooth bound is what enters. The brief's worry ($P \le Y^{0.018}$ pieces) does not arise. **Moot.**

## 5. Consistency with h152

h152: share of $\mathrm{Var}\,\Phi$ on the line $r' = 0$: $0.675, 0.718, 0.734$ at $R = 10, 30, 100$ ($0.714 \to 0.740$ for $R = 26 \to 200$ from the exact law of $m$); $\mathrm{Var}\,M = 443.9$ over $300$ consecutive $Y$ at $10^8$ against the Poisson count $\ell\cdot300 = 497$. "73 %" (asymptotic $\approx 0.74$) and "all of the Poisson sawtooth" (the unit drops of $M$ at band divisors) are **consistent**. Note that $\mathrm{corr}(M, C) = -0.955$: $M$ and $C$ cancel each other almost entirely in $V$, so bounding $M$ alone at a single $Y$ bounds a quantity whose fluctuation ($\mathrm{sd}\,M \approx 21$ in that window) is larger than that of $V$ ($7.6$). The $M$ bound is a true statement about $M$, and it reduces the problem for $V$ to $C$, but it does not reduce the *size* of what remains: $\mathrm{Var}\,C \approx 4\,\mathrm{Var}\,V$ in that window.

## 6. Verdicts

| Item | Verdict | Label |
|---|---|---|
| $M = \sum_x\bar F_{\gamma_x}(1 - \alpha_x)$, exact $\bar F$ | holds | proved (h139 Theorem 1) |
| Slice identity with $\psi$, sign | holds, $+ O(d(Y))$ missing | proved |
| Main term $= \sum_x\rho(\gamma_x)$ exactly | holds | proved |
| Shift invariance of Huxley's bound | holds | proved (derivative conditions) |
| Sub-interval bound, blockwise scale | holds | recalled form of the theorem |
| Abel step, TV $= O(1)$ | holds, TV $= 1.80$ on the block | computed + scale-free argument |
| $131/416$ for the general $\psi(TF)$ sum | recalled, confidence 0.9; $23/73$ certain | recalled |
| $M - \mathbb EM \ll Y^{0.3149 + \varepsilon}$ (or $Y^{0.3151 + \varepsilon}$) at every $Y$ | **holds** | proved modulo Huxley's theorem (general-class form, 2003 or 1993); not an exponent pair |

Fixes for the NOTE / section 204: (a) add "$+ O(d(Y))$" for the divisors of $Y$; (b) write the Abel step as in Section 3 with its constant; (c) state the fallback $23/73$ so the result does not hinge on the recalled 2003 general-class form; (d) the saving is $Y^{-0.0184}$ (not "$0.018$"; immaterial).

## 7. What remains for 48, in the sawtooth language

$V - \mu = (M - \mathbb EM) + (C - \mathbb EC)$; the first is now $o(\mu)$ at every $Y$. $C = \sum_xc_x$, $c_x = \Phi(\alpha_x, \beta'_x) - \bar F_{\gamma_x}(1 - \alpha_x)$, a **two-variable** sawtooth $\Psi(Y/x, Y/x^2)$ with zero $\beta'$-mean at every $\alpha$; its Fourier support is $r' \ne 0$. Huxley's method bounds a single $\psi(f(x))$ through the lattice-point geometry of one curve; there is no Huxley-type theorem for $\sum_x\Psi(f(x), g(x))$ with a genuinely two-dimensional $\Psi$. The available tools are the Fourier expansion in $(r, r')$ with exponent-pair bounds for $\sum_xe(rY/x + r'Y/x^2)$, which is exactly the Farey route (sections 197, 200) and pays the $L^1$ factor: range $\eta < 1/27$, ceiling $Y^{4/9}$ under the conjectural pair (h168's own measurement: $S_1(N) \asymp N^{1/2}$ for the $r' \ne 0$ part, costing $Y^{1/12}$). Honest statement: **48 = $C - \mathbb EC = o(\mu)$ at every $Y$ on the top third of the band**, a two-dimensional sawtooth sum for which no lattice-point method exists; the Huxley route closes the $r' = 0$ line (73 % of the variance of each $L_x$) but, by the $-0.955$ correlation of $M$ and $C$, not the larger part of the difficulty for $V$.

One remark outside the brief: since $\mathrm{Var}\,V \ll \mathrm{Var}\,M$, an argument for $V$ that goes through $M$ and $C$ separately must beat each by a margin that $V$ itself does not need; the natural object stays $V$ (or $Q$).
