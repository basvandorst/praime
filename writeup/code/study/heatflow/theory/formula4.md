# Formula (4) of heatflow.md: the line formula as a theorem, and the one lemma it still needs (21 December 2026)

Scope: the first open item of [heatflow.md](../heatflow.md), section 9. Notation of that note: $H_t(z) = \int_0^\infty e^{tu^2}\Phi(u)\cos(zu)\,du$, zeros $z_k(t) = 2\gamma_k(t)$, $L = \ln(\gamma/2\pi)$, $b_n = e^{(t/4)\ln^2 n}$, cluster weights $\kappa_t(n)$ (section 3.2), $N = \lfloor\sqrt{\gamma/2\pi}\rfloor$.

## 1. Input in print

**(P) Effective approximation** (Polymath 15, arXiv 1904.12438, Theorem 1.3; the text is not in the repo, so only its structure is used, as the blog threads state it: $|H_t - A^{\rm eff} - B^{\rm eff}| \le E_1 + E_2 + E_3$ with explicit $E_j$). For $t \in (0, 1/2]$, $0 \le y \le 1$, $x$ large, with $z = x + iy$ and $s = \tfrac12 + \tfrac{iz}{2}$ (so $H_0(z) = \xi(s)/8$; the paper's $s$ is $1 - \bar s$ of this one, which only swaps the two sums):

$$H_t(z) = \tfrac18\big[M_t(1-s)\,D_t(1 - s^{\ast}) + M_t(s)\,D_t(s^{\ast})\big] + R_t(z),\qquad D_t(w) = \sum_{n \le N} b_n n^{-w},\quad s^{\ast} = s + \tfrac{t}{2}\alpha(s),$$

$\alpha(s) = \frac{1}{2s} + \frac{1}{s-1} + \frac12\ln\frac{s}{2\pi}$, $M_t$ the Gamma-factor part, and $|R_t| \le E(x, t, y)$ explicit. In the paper the two sums are $A^{\rm eff}$ and $B^{\rm eff}$.

## 2. Two elementary facts (proved)

**Lemma 1 (the phase).** $\operatorname{Im}\alpha(\tfrac12 + i\gamma) = \tfrac{\pi}{4} - \tfrac{7}{4\gamma} + O(\gamma^{-2})$ and $\operatorname{Re}\alpha(\tfrac12 + i\gamma) = \tfrac12\ln\tfrac{\gamma}{2\pi} + O(\gamma^{-2})$.
Proof: $\arg(\tfrac12 + i\gamma) = \tfrac{\pi}{2} - \tfrac{1}{2\gamma} + O(\gamma^{-3})$, $\operatorname{Im}\frac{1}{2s} = -\frac{1}{2\gamma} + O(\gamma^{-3})$, $\operatorname{Im}\frac{1}{s-1} = -\frac{1}{\gamma} + O(\gamma^{-3})$; sum $\tfrac{\pi}{4} - \tfrac{1}{4\gamma} - \tfrac{1}{2\gamma} - \tfrac{1}{\gamma}$. Checked numerically to $10^{-6}$ at $\gamma = 1000, 5000$. So the exponent shift $\tfrac{t}{2}\alpha$ moves every term by $n^{-(t/4)L}$ in modulus and by the phase $t(\tfrac{\pi}{8} - \tfrac{7}{8\gamma})\ln n$: **the rigid shift $-\pi t/8$ and the correction $7/(8\gamma)$ that the compute agent reported are exactly $\operatorname{Im}\frac{t}{2}\alpha(s)$.** (The amplitude $(\gamma/2\pi)^{-(t/4)\ln n}$ of (4) is $n^{-(t/2)\operatorname{Re}\alpha}$.)

**Lemma 2 (the cluster weights of the truncated series).** For every $N$, $\ln D_t(w) = \sum_{m} \kappa^{(N)}_t(m)\, m^{-w}$ as a formal Dirichlet series, with $\kappa^{(N)}_t(m) = \kappa_t(m)$ for all $m \le N$. Proof: the coefficient of $m^{-w}$ in $\ln D$ is determined by the recursion of section 3.2, which involves $b_d$ for $d \mid m$ only, and $b_d^{(N)} = b_d$ for $d \le m \le N$. The series converges absolutely wherever $\sigma_t(w) := \sum_{2 \le n \le N} b_n n^{-\operatorname{Re} w} < 1$.

**Lemma 3 (where it converges).** On $\operatorname{Im} z = Y$, $\operatorname{Re} s^{\ast} = \tfrac{1+Y}{2} + \tfrac{t}{4}L + O(\gamma^{-2})$, so $\sigma_t = \sum_{2 \le n \le N} \exp\big(\tfrac{t}{4}\ln n(\ln n - L) - \tfrac{1+Y}{2}\ln n\big)$, dominated by $n = 2$: $\sigma_t \approx 2^{-(1+Y)/2 - (t/4)(L - \ln 2)}$. Define $Y_0(\gamma, t)$ by $\sigma_t = \tfrac12$ (computed):

| $\gamma$ | $t = 0.1$ | $0.3$ | $0.6$ |
|---|---|---|---|
| $5\cdot 10^3$ | 3.07 | 2.56 | 1.81 |
| $10^6$ | 2.87 | 1.87 | 0.44 |
| $10^{12}$ | 2.18 | 0 | 0 |

So at the heights of loop 4 the expansion converges only at $Y \approx 2$ to $3$ above the real axis; at $\gamma \ge 10^{12}$, $t \ge 0.3$ it converges on the real axis (the "solid phase" $L \gg 1/t$).

## 3. The theorem

**Theorem (conditional on (P) in the strip $0 \le y \le Y_0$).** Fix $t > 0$ and $n \ge 2$. Let $\gamma_1 < \gamma_2$ with $\gamma_2 \le 2\gamma_1$, $x_j = 2\gamma_j$ chosen with $|x_j - z_k| \ge c/L$ for all zeros, and $Y \ge Y_0(\gamma_1, t)$ (if $Y > 1$ see the remark after the proof). Then

$$\sum_{\gamma_1 < \gamma_k \le \gamma_2} n^{i\gamma_k} = -\frac{\ln n\,\kappa_t(n)}{2\pi\sqrt n}\int_{\gamma_1}^{\gamma_2}\Big(\frac{\gamma}{2\pi}\Big)^{-\frac{t}{4}\ln n} e^{-i t(\frac{\pi}{8} - \frac{7}{8\gamma})\ln n}\,d\gamma \;+\; E_{\rm edge} + E_{\rm rem},$$

$$E_{\rm edge} = O\big(n^{Y/2}\,Y L\ln L\big) + O\Big(\sum_{m \ne n,\, m \le N}\frac{|\kappa_t(m)|\, m^{-1/2 - (t/4)L}}{|\ln(n/m)|}\Big),\qquad E_{\rm rem} = O\Big(n^{Y/2}\ln n\,(\gamma_2 - \gamma_1)\sup_{\rm strip}\frac{E}{|B^{\rm eff}|}\Big).$$

The zeros counted are all zeros of $H_t$ in the rectangle; they are real when the zeros at $t = 0$ in that range are real (the flow keeps real zeros real), so no hypothesis is needed for the zeros of the data sets used.

*Proof (proved, given (P)).* Apply $\frac{1}{2\pi i}\oint n^{-iz/2}\,\frac{H_t'}{H_t}(z)\,dz$ on the rectangle $[x_1, x_2] \times [-Y, Y]$. On the top side $B^{\rm eff}$ dominates ($|A/B| = O(N^{-2Y})$, as in Polymath section 5), and $H_t'/H_t = (\ln M_t)' + (\ln D_t(s^{\ast}))' + (\ln(1 + A/B + R/B))'$. By Lemmas 2 and 3 the middle term is $\sum_m \kappa_t(m)(-\ln m)\, m^{-s^{\ast}}\, \frac{ds^{\ast}}{dz}$ with $\frac{ds^{\ast}}{dz} = -\frac{i}{2}(1 + O(1/\gamma))$; the term $m = n$ is free of oscillation and gives the main term (Lemma 1 for amplitude and phase; the top side runs from $x_2$ to $x_1$, which gives the sign). The terms $m \ne n$ are oscillatory integrals with frequency $\tfrac12|\ln(n/m)|$ and give the second part of $E_{\rm edge}$; $(\ln M_t)'$ is smooth and gives $O(L/\ln n)$. The bottom side is the conjugate configuration with the factor $n^{-Y/2}$ and only oscillatory terms: $O(n^{-Y/2}L)$. The vertical sides: $H_t'/H_t = \sum_{|z_k - x_j| \le 1}\frac{1}{z - z_k} + O(L)$, each zero contributes $O(\ln L)$ after integration in $y$, there are $O(L)$ of them: $O(n^{Y/2}YL\ln L)$ (Landau's argument). The remainder: $g = \ln(1 + A/B + R/B)$ is analytic and $O(\varepsilon)$ in the strip, $\varepsilon = \sup(E/|B^{\rm eff}| + N^{-2Y})$, so $\oint n^{-iz/2}g'\,dz = [n^{-iz/2}g] + \tfrac{i\ln n}{2}\int n^{-iz/2}g\,dz = O(n^{Y/2}\ln n\,(x_2 - x_1)\,\varepsilon)$. $\square$

**Remark (the condition on $Y$).** (P) is stated for $0 \le y \le 1$. Where $Y_0 \le 1$ (the solid phase: $\gamma \ge 10^{12}$ at $t \ge 0.3$, Lemma 3) the theorem rests on (P) alone. At the heights of loop 4 ($\gamma \le 10^4$) one needs $Y \approx 3$, outside the stated strip; the Riemann–Siegel-type approximation extends to such $y$ (Polymath derive it for general $y$ in section 3 before specialising), but the explicit bound for $y$ up to 3 is **not in print**: label *heuristic* there.

## 4. The gap, exactly

Everything is proved except the size of $E_{\rm rem}$: the theorem needs

$$\sup_{\rm strip}\frac{E(x,t,y)}{|B^{\rm eff}_0|} \;\le\; x^{-\frac{t}{4}\ln n - \eta}\quad\text{for some } \eta > 0, \tag{L}$$

so that $E_{\rm rem} = o(\text{main})$, the main term being $\asymp (\gamma_2 - \gamma_1)\,x^{-(t/4)\ln n}$. Polymath's $E$ is of Riemann–Siegel type (a power of $1/x$; the blog threads report $E_2/|B^{\rm eff}_0| \le 2.9\cdot 10^{-7}$ for $N \ge 2000$, and the $C^{\rm eff}$-refined version gains two more digits), so (L) is plausible for every $n$ with $(t/4)\ln n$ below that power, but **I have not read Theorem 1.3 and cannot state the exponent**: (L) is the missing lemma. With (L) and $Y \le 1$ the theorem is unconditional in the solid phase. Status: **computed** (Lemmas 1 and 3), **proved** (Lemma 2, the contour argument given (P)), **open** ((L) and the strip extension).

Two more remarks. (i) The crude bound $E_{\rm edge} = O(n^{Y/2}YL\ln L)$ exceeds the main term at $\gamma \approx 5000$ for a sharp window (for $n = 6$, $Y = 3$: about $100$ against $48$), although loop 4 measured the main term to 2 %; the actual edge terms cancel far below the bound. With a smooth window $w$ (the Kaiser taper of the compute agent) the oscillatory parts are suppressed by the Fourier decay of $w$, which is why that measurement reaches $10^{-5}$; the same smoothing turns $E_{\rm rem}$ into the Fourier coefficient of $R_t/B^{\rm eff}$ at frequency $\tfrac12\ln n$, which an absolute bound like (P) does not see. A proof of the $10^{-5}$ agreement therefore needs the oscillatory structure of $R_t$, not only its size. (ii) Formula (4) of the note writes the phase as $s = t(-\pi/8 + 7/(8\gamma))$; Lemma 1 confirms both constants from $\alpha(s)$.

## 5. The $k > N$ remark of proof.md

Corrected in [proof.md](proof.md) (one paragraph): for $k > N$ the difference $H_k - e^{2tNk}\,\mathbb E|p_k(t)|^2 = \sum_{\nu \vdash k,\ l(\nu) > N}\big(\sum_\lambda c_\lambda\chi^\nu(\lambda)\big)^2 \ge 0$ for every real $t$; it is **strictly positive for $t \ge 0$** because the column $\nu = (1^k)$ (length $k > N$) gives $\sum_\lambda c_\lambda\operatorname{sgn}(\lambda) = (-1)^{k-1}\sum_\lambda \frac{k}{z_\lambda}\prod_s e^{t i_s^2}\Phi_\lambda(t)$, a sum of positive terms when $t > 0$ ($\Phi_\lambda > 0$) and $\pm k$ at $t = 0$; for $t < 0$ it can vanish (referee: $N = 1, k = 2, t = -0.346574$; $N = 2, k = 3, t = -0.464522$ and $-0.149050$). The truncated formula itself is the extension of Diaconis–Evans Theorem 2.1 (their eq. (2.1), $\mathbb E|\operatorname{Tr}M^k|^2 = \min(k, N)$, is the case $t = 0$).
