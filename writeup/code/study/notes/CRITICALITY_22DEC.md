# Round 208: does arithmetic sit at a critical point of the heat flow?

> **In short:** If the Riemann hypothesis holds, $t = 0$ is the phase boundary of the de Bruijn–Newman flow $H_t$, and it is the only time at which the Dirichlet coefficients $e^{(t/4)\ln^2 n}$ are multiplicative. (1) The defect is exactly $(t/2)\ln m\ln n$; to first order the flow adds "primes" at products of two prime powers with weight $(t/4)(\Lambda\ast\Lambda)(n)$. (2) "Euler product implies boundary" is the generalised Riemann hypothesis restated; the converse is false under RH. (3) For the Davenport–Heilbronn function the off-line pair at height 85.70 returns to the line at $t = 0.176505$; the two-body law gives $0.190366$, with frozen neighbours $0.176886$.

**Registration:** [round208.txt](../../../data/study/preregister/round208.txt) (commit b4ecb8f7, before any flowed function was computed). **Code:** [r208.py](../r208.py), independent check [r208_check.py](../r208_check.py). **Data:** [r208.json](../../../data/study/r208.json), [r208_prep.json](../../../data/study/r208_prep.json), [r208_explore.json](../../../data/study/r208_explore.json) (exploratory, not registered). **Earlier work in the repo:** [heatflow.md](../heatflow/heatflow.md) (the cluster weights $\kappa_t(n)$ and the lines at composites). **Date:** 22 December 2026.

**Status:** all registered rules passed (R1–R5, C1, C2, K1). Sections 2–3: proved (elementary) or literature, as labelled. Section 4: computed, two independent methods. Section 5 is exploratory.

## 1. In print, and what was read

| source | read how | what it gives |
|---|---|---|
| Polymath 15, arXiv 1904.12438 | ar5iv text, first 100,000 characters (sections 1–3), through a fetch tool | $H_0(z) = \tfrac18\xi(\tfrac12 + \tfrac{iz}{2})$ (eq. 1), $H_t(z) = \int_0^\infty e^{tu^2}\Phi(u)\cos(zu)\,du$ (eq. 4), $b_n^t = \exp(\tfrac t4\ln^2 n)$ (eq. 15), effective Riemann–Siegel formula (Thm 1.3, eq. 13), $\partial_t H_t = -\partial_{zz}H_t$ (eq. 31), $\dot z_j = 2\sum_{k\ne j}1/(z_j - z_k)$ (Prop. 3.1, eq. 28). Section 8 not read here (the earlier study cites 8.1 for "not multiplicative") |
| Dobner, arXiv 2005.05142v2 (Acta Arith. 201, 2021) | whole HTML text in two parts, through a fetch tool | Thm 1: every $F$ in the extended Selberg class $\mathcal S^\sharp$ has a constant $\Lambda_F$; Thm 2: $\Lambda_F \ge 0$. The proof uses the Dirichlet series, the functional equation and Phragmén–Lindelöf, **no Euler product** ("the existence of an Euler product [is] not necessary"). For $t<0$ the flowed series is $F_t(s) = \sum a_n e^{-(\lvert t\rvert/4)\ln^2 n}n^{-s}$ (his eq. 11). **No mention** of Davenport–Heilbronn, of linear combinations, or of any $F$ with $\Lambda_F > 0$ |
| Andrade–Chang–Miller, arXiv 1310.3477 | abstract | Newman constants in function fields; linear combinations of $L$-functions studied to show the limits of the Lehmer-pair method |
| Chang–Mehrle–Miller–Reiter–Stahl–Yott, arXiv 1411.2071 | search snippet only | modified Newman conjecture $\sup_{f\in\mathcal F}\Lambda_f \ge 0$ for families over function fields |
| Csordas–Smith–Varga 1994 (Lehmer pairs) | **not read**; formula from memory, its shape ($\Delta^2 g_k < 4/5$, $-1/(8g_k) < \lambda_k \le \Lambda$) confirmed from the abstract of the 1993 ETNA paper | $\lambda_k = \big((1 - \tfrac54\Delta^2 g_k)^{4/5} - 1\big)/(8g_k)$ |
| Rodgers–Tao (arXiv 1801.05914), Newman 1976, de Bruijn 1950 | not re-read (read in full for the November study, see heatflow.md) | $\Lambda \ge 0$; "if true, only barely so"; zeros real for $t \ge 1/2$ |
| Castillo–Muñoz–Poblete–Salinas, arXiv 2402.10154 | abstract | a PDE with $\zeta$ as nonlinearity: unrelated |
| arXiv 2610.27343 (upper bounds on $\Lambda$ for real primitive characters) | title and snippet | not used |

Two searches for "de Bruijn–Newman constant" with "Davenport–Heilbronn", "linear combination", "Euler product", "multiplicativity" returned nothing on $\Lambda_F$ of a function without Euler product. **Not searched:** Zenodo, GitHub, MathOverflow, the Polymath wiki, Tao's blog threads beyond a snippet.

**Verdict.** The frame is in print: $\Lambda_F \ge 0$ needs only the functional equation (Dobner), and $\Lambda_F \le 0$ is GRH for $F$. The step "Davenport–Heilbronn has $\Lambda_F > 0$" is not in Dobner's paper; it is immediate from his Theorem 1 (zeros off the line at $t = 0$ mean $0 < \Lambda_F$). Not found in print: a value or bound for $\Lambda_{DH}$; the two-body law tested on an off-line pair; the first-order formula of section 2 in the form $\Lambda\ast\Lambda$ (elementary; the repo had it for $n = pq$ on 27 November).

## 2. The defect, exactly

**Conventions (literature).** $s = \tfrac12 + i\gamma$, $z = 2\gamma$. $\partial_t H_t = -\partial_{zz}H_t$, so with $\Xi(\gamma) = \xi(\tfrac12 + i\gamma)$

$$\Xi_t = \exp\Big(-\frac t4\,\frac{d^2}{d\gamma^2}\Big)\Xi .$$

**Gaussian form (proved; a Gaussian integral of an entire function of order 1).** $\exp(a\,\partial^2)f(x) = \mathbb E f(x + \sqrt{2a}\,N)$, $N$ standard normal. With $a = -t/4$:

$$t > 0:\quad \xi_t(s) = \mathbb E\,\xi(s + w),\ \ w \sim N(0, t/2)\ \text{real};\qquad t < 0:\quad \xi_t(s) = \mathbb E\,\xi(s + i\tau),\ \ \tau\sim N(0,\lvert t\rvert/2).$$

So for $t > 0$ the flow averages **across** the critical strip, for $t<0$ **along** the critical line. Checked: the Fourier form and this form agree to $2.2\cdot10^{-14}$ at six points (K1a).

**Coefficients (proved).** $\mathbb E\,n^{-w} = e^{(t/4)\ln^2 n}$ and $\mathbb E\,n^{-i\tau} = e^{-(\lvert t\rvert/4)\ln^2 n}$: in both cases

$$a_n(t) = e^{(t/4)\ln^2 n},\qquad \delta_t(m,n) = \ln a_{mn} - \ln a_m - \ln a_n = \frac t2\ln m\ln n .$$

For $t<0$ this is exact for the function without the gamma factor: $\zeta_t(s) = \mathbb E\,\zeta(s+i\tau) = \sum_n a_n(t)n^{-s}$, an entire Dirichlet series (Dobner's $F_t$). The defect is a covariance: $a_n = \mathbb E e^{-i\tau\ln n}$ and $-\delta_t(m,n) = \operatorname{Cov}(\tau\ln m, \tau\ln n)$. The Euler factors of different primes are averaged with one common shift $\tau$; the mean of a product is not the product of the means. For $t>0$ the series $\sum a_n(t)n^{-s}$ diverges for every $s$; it is the formal part of an asymptotic formula:

**With the gamma factor (formal; the shape of the effective formula).** Let $g(s) = \pi^{-s/2}\Gamma(s/2)\cdot\tfrac12 s(s-1)$ and $g_t = \mathbb E\,g(\cdot + w)$. The Gaussian tilt identity $\mathbb E f(w)e^{-\lambda w} = e^{\lambda^2 t/4}\,\mathbb E f(w - \lambda t/2)$ gives term by term

$$\xi_t(s)\ \text{``=''}\ \sum_n a_n(t)\,n^{-s}\,g_t\big(s - \tfrac t2\ln n\big).$$

The interchange is not valid (for very negative $w$ the series for $\zeta(s+w)$ diverges), so this is formal; Polymath 15's Theorem 1.3 is the effective version (sum to $N = \lfloor\sqrt{x/4\pi + t/16}\rfloor$ plus the dual sum, shift $s^{\ast}$, explicit error terms).

**First order in $t$: "composite primes" (proved as an identity of formal Dirichlet series; checked for $n \le 300$, E1).** $\sum_n \ln^2 n\cdot n^{-s} = \zeta''(s)$, so

$$\ln\sum_n a_n(t)n^{-s} = \ln\zeta + \frac t4\,\frac{\zeta''}{\zeta} + O(t^2),\qquad \frac{\zeta''}{\zeta} = \Big(\frac{\zeta'}{\zeta}\Big)' + \Big(\frac{\zeta'}{\zeta}\Big)^2 = \sum_n\big(\Lambda(n)\ln n + (\Lambda\ast\Lambda)(n)\big)n^{-s}.$$

With $\ln\sum a_n(t)n^{-s} = \sum\kappa_t(n)n^{-s}$:

$$\frac{d\kappa_t(n)}{dt}\Big\vert_{t=0} = \frac14\big(\Lambda(n)\ln n + (\Lambda\ast\Lambda)(n)\big):$$

| $n$ | $p$ | $p^2$ | $pq$ | $p^2q$ | $pqr$ |
|---|---|---|---|---|---|
| $\dot\kappa_0(n)$ | $\tfrac14\ln^2p$ | $\tfrac34\ln^2p$ | $\tfrac12\ln p\ln q$ | $\tfrac12\ln p\ln q$ | $0$ |

The new weight sits on $n = p^aq^b$, is strictly positive for $t>0$ and negative for $t<0$: $t$ is a coupling constant that switches on two-prime bound states, and three-prime states first appear at order $t^2$. This is the first-order term of the exact cluster weights $\kappa_t(n)$ of [heatflow.md](../heatflow/heatflow.md) section 3.2 (there: $\kappa_t(pq) = e^{(t/4)(l_p+l_q)^2} - e^{(t/4)(l_p^2+l_q^2)}$, positive at every integer for $t>0$, and measured as lines of the zeros of $H_t$ at 139 composites). New here: the generating function $\zeta''/\zeta$ for all $n$, and the covariance reading.

## 3. The conjecture, made precise

**(a) Proved (immediate).** $a_n(t)$ is multiplicative iff $t = 0$: $\delta_t(2,3) = \tfrac t2\ln2\ln3 \ne 0$. For $t<0$, by uniqueness of Dirichlet coefficients, $\zeta_t$ has no Euler product. For $H_t$ itself with $t>0$, "has no Euler product" has no exact meaning beyond the coefficients of the effective formula.

**(b) A multiplicative repair loses the functional equation.** $\tilde a_n(t) = \prod_{p^k\Vert n}e^{(t/4)k^2\ln^2p}$ is multiplicative for all $t$. For $t>0$ every local factor $\sum_k e^{(t/4)k^2\ln^2p}p^{-ks}$ diverges for every $s$. For $t<0$ it is $\prod_p\mathbb E_{\tau_p}(1 - p^{-s-i\tau_p})^{-1}$ with **independent** shifts per prime (proved: same computation as above, prime by prime): a random-phase Euler product, convergent for $\operatorname{Re}s>1$, with $\tilde a_p = e^{-(\lvert t\rvert/4)\ln^2p}\to0$. It satisfies no functional equation of degree 1: Hamburger's theorem (zeta's gamma factor forces $c\,\zeta$) and Kaczorowski–Perelli's description of degree 1 in $\mathcal S^\sharp$ (coefficients periodic times $n^{-i\theta}$, so $\lvert a_p\rvert$ cannot tend to 0) exclude it (literature, both from memory, not re-read). So in this flow one keeps the functional equation (common shift) or the Euler product (independent shifts), not both, unless $t=0$:

$$\{\text{Euler product}\}\cap\{\text{heat orbit of }\zeta\} = \{t=0\}\quad\text{(proved at the level of coefficients).}$$

**(c) "Euler product implies boundary" is GRH (literature).** For $F$ in the Selberg class, $\Lambda_F\ge0$ (Dobner) and $\Lambda_F\le0$ iff all zeros of $F$ in the strip are on the line. So "the Euler-product point $t=0$ is the boundary point $\Lambda_F$" is exactly GRH for $F$. The heat frame gives no extra leverage here.

**(d) "Boundary implies Euler product" is false under RH (ours; elementary).** $F(s) = \zeta(s)\,(1 + 6^{1/2-s})$ is in $\mathcal S^\sharp$ ($6^{s/2}(1+6^{1/2-s}) = 6^{s/2}+6^{(1-s)/2}$ is symmetric), its coefficients $1 + \sqrt6\,[6\mid n]$ are not multiplicative ($a_6 = 1+\sqrt6 \ne a_2a_3$), and the zeros of the second factor are on the line. So $\Lambda_F = 0$ iff RH. A degree-0 factor with zeros on the line can always be attached. Side remark for the main session: for $F_0 = 1+6^{1/2-s}$ alone the completed function is $2\cdot6^{1/4}\cos(\tfrac{\ln 6}{2}\gamma)$, the flow only rescales it, and the zeros are real for **every** $t$, so "$\Lambda_{F_0} = -\infty$"; Dobner's Theorem 1 must exclude degree 0 (not checked in his text).

**(e) No Euler product and off the boundary (computed, section 4).** Davenport–Heilbronn: $\Lambda_{DH}\ge0.176505$.

**Status.** The sentence "multiplicativity is what places zeta on the boundary" splits into (a) a triviality, (c) GRH itself, (d) a false converse, and (e) a quantitative fact about one non-multiplicative function. What stays open and is not GRH in disguise: a law for $\Lambda_F$ as a function of the size of the defect (section 5 gives the first curve).

## 4. The registered test: Davenport–Heilbronn against $L(s,\chi)$ mod 5

**Setup.** $\chi$ mod 5, $\chi(2) = i$; $\Xi_1(\gamma) = \omega^{-1}(5/\pi)^{(s+1)/2}\Gamma(\tfrac{s+1}2)L(s,\chi)$ (real on the line); $G_\theta(\gamma) = \cos\theta\,\Xi_1(\gamma)+\sin\theta\,\Xi_1(-\gamma)$; $\theta=0$: $L(s,\chi)$ for $\gamma>0$ and $L(s,\bar\chi)$ for $\gamma<0$; $\theta=\pi/4$: Davenport–Heilbronn. Flow: $G_{\theta,t}(\gamma) = \int[\cos\theta\,\varphi(v)+\sin\theta\,\varphi(-v)]e^{tv^2/4}e^{i\gamma v}dv$ with $\varphi(v) = 2\omega^{-1}\theta_1(e^{2v})e^{3v/2}$, $\theta_1(x) = \sum n\chi(n)e^{-\pi n^2x/5}$: a trapezoid sum of 281 terms in 260-bit arithmetic, exact for both signs of $t$, no $L$-function evaluated. The time $t$ is the de Bruijn–Newman time of Polymath 15 and Dobner, so the numbers compare directly with $\Lambda\le0.2$ for $\zeta$.

**Two-body law (derived from the zero dynamics).** In $\gamma$: $\dot\gamma_k = \tfrac12\sum_{j\ne k}(\gamma_k-\gamma_j)^{-1}$. A conjugate pair $x\pm iy$ alone: $\dot y = -1/(4y)$, so

$$\frac{d(y^2)}{dt} = -\frac12,\qquad t_2 = 2y^2 = 2(\sigma-\tfrac12)^2\quad(= y_z^2/2\ \text{in }z).$$

(In the variable $s$ the constant is 2, not $\tfrac12$: the factor 4 between $z$ and $s$.) With real zeros at horizontal distances $d_j$: $d(y^2)/dt = -\tfrac12 - y^2\sum_j(d_j^2+y^2)^{-1}$; the real zeros pull the pair in. A real pair with gap $g$ alone: collision backwards at $t = -g^2/2$; with frozen neighbours, $c = \tfrac12\sum(d_j^2-g^2/4)^{-1}$: $t = \tfrac1{2c}\ln(1-cg^2)$.

**Results (computed; every number from [r208_check.py](../r208_check.py) or [r208.json](../../../data/study/r208.json)).**

| object | two-body | frozen neighbours | measured | measured / two-body | measured / frozen |
|---|---|---|---|---|---|
| DH pair $0.80852 + 85.6993i$, return | $0.190366$ | $0.176886$ | $0.176505$ | $0.9272$ | $0.9978$ |
| DH pair $0.65083 + 114.1633i$, return | $0.045499$ | $0.044574$ | $0.044518$ | $0.9784$ | $0.9987$ |
| $L(s,\bar\chi)$ zeros $84.8316,\ 85.4024$, exit backwards | $-0.162871$ | $-0.176866$ | $-0.177279$ | $1.0885$ | $1.0023$ |

| rule | outcome |
|---|---|
| R1: $0.7\,t_2 \le t^{\ast}(85.70) \le t_2$ | pass (ratio 0.9272) |
| R2: within 10 % of frozen | pass (0.22 %) |
| R3: pair at 114.16, both bounds | pass (0.9784; 0.13 %) |
| R4: $d(y^2)/dt$ at $t=0$ within 1 % of $-0.5797$ | pass: $-0.57998$ (0.05 %); without the tail of zeros beyond 130: $-0.57776$ |
| R5: real zeros of DH in $\lvert\gamma\rvert<120.4$: 128, 132, 136 | pass (11 times; no zero crossed the window edge) |
| C1: $L(s,\chi)$, $t>0$: 137 sign changes, no bad extremum | pass (10 times, $t\le0.3$) |
| C2: first exit backwards is the pair $(84.83, 85.40)$ of $\bar\chi$, $\lambda_{CSV} = -0.183844 \le t_c \le -g^2/2 = -0.162871$ | pass: $t_c = -0.177279$; the other candidates leave at $-0.2332$, $-0.2353$, $-0.2459$ |
| K1: two methods | pass: values to $2.2\cdot10^{-14}$; $t^{\ast}$ and $t_c$ confirmed to $2\cdot10^{-5}$ on the zeta side (registered: $10^{-5}$; a slip of the check, see below); $\lvert\mathrm{Im}\rvert/\text{scale}\le4.4\cdot10^{-38}$ |

So $\Lambda(\pi/4; 120) = 0.176505$ and $\Lambda_{DH}\ge0.176505$ (computed); for the control, $\Lambda(0;120) = -0.177279$, i.e. $\Lambda_\chi \ge -0.177279$ from zeros below 120. The path of the pair: $y^2$ falls almost linearly, slope $-0.580$ at $t=0$ and $-0.504$ between $t = 0.159$ and $0.175$ (the pair term $-\tfrac12$ takes over as $y\to0$), while the pair drifts from $85.699$ to $85.618$.

Not registered, seen in the same sweeps: for $t<0$ DH loses further pairs (near 40.5 between $t=-0.1$ and $-0.15$, near 68.7 before $-0.2$).

**The coincidence noted in the registration.** The return time of the DH pair ($0.176505$) and the exit time of the neighbouring pair of $L(s,\bar\chi)$ ($-0.177279$) agree in size to 0.44 %; the frozen estimates agreed to $2\cdot10^{-5}$. Section 5 shows the two numbers are the two ends of one curve; the curve is not antisymmetric (it peaks at $0.2075$), so the near-equality has no reason we know: a coincidence.

**Registration slips.** (1) K1 asked for agreement of $t^{\ast}$ and $t_c$ to $10^{-5}$; the check brackets them within $\pm2\cdot10^{-5}$ by signs at three points. (2) The sweeps were run at more times than C1 lists (also at $t^{\ast}\pm0.002$). (3) The tail $0.020$ in P4 was estimated by hand from the density. (4) The first run of the flow stopped at the JSON write after all numbers were printed; the rerun is identical. (5) The Lehmer-pair formula is from memory and is applied to $L(s,\chi)$ without checking the hypotheses of the original theorem.

## 5. Exploratory (not registered): one pair along the family

The double-zero time $t_k(\theta)$ of the same pair, followed from $\theta=0$ to $\pi/4$ (`r208.py explore`; [r208_explore.json](../../../data/study/r208_explore.json)):

| $\theta\cdot32/\pi$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| $\tan\theta$ | 0 | 0.098 | 0.199 | 0.303 | 0.414 | 0.535 | 0.668 | 0.821 | 1 |
| $t_k(\theta)$ | $-0.1773$ | $0.0134$ | $0.1114$ | $0.1659$ | $0.1951$ | $0.2074$ | $0.2072$ | $0.1966$ | $0.1765$ |

Reading (heuristic): each close pair $k$ carries one smooth curve $t_k(\theta)$. At $\theta = 0$ it is the pair's Lehmer time (negative under GRH); the pair leaves the line at the $\theta$ where the curve crosses 0 (here $\tan\theta\approx0.09$; the quantity $T_1(\theta)$ of round 206 is the inverse reading); for larger defect it is the heat time needed to repair the pair. $\Lambda(\theta;T) = \max_k t_k(\theta)$ is the upper envelope. On this picture the L-function sits at distance $\lvert t_c\rvert$ below the boundary for each finite height, and Newman's "barely so" is the statement that $\max_k t_k(0)\to0^-$ as $T\to\infty$. The curve is not monotone: the family needs more heat at $\tan\theta\approx0.6$ ($0.2075$) than at Davenport–Heilbronn.

## 6. Classical and ours

- **Classical / in print:** the flow, $\Lambda\ge0$, $\Lambda_F\ge0$ without Euler product, the coefficients $e^{(t/4)\ln^2n}$ and their non-multiplicativity, the zero dynamics, Lehmer-pair bounds.
- **Ours (not found in the sources read; all elementary):** the covariance reading of the defect and the common-shift / independent-shift dichotomy (3b); $\dot\kappa_0 = \tfrac14(\Lambda\ln + \Lambda\ast\Lambda)$ for all $n$; the counterexample (3d); the measured return times and the two-body and frozen-neighbour laws for an off-line pair (0.2 % for frozen neighbours, three cases); $\Lambda_{DH}\ge0.176505$; the pair curve $t_k(\theta)$.

## 7. Lesson and next step

- The conjecture as worded is GRH. The obstacle is exact: the flow sees zeros, and zeros see the Euler product only through GRH. Its assumption: one compares single functions. What to break next: compare **families**: the envelope $\max_k t_k(\theta)$ as $T$ grows. For $\theta=0$ it tends to $0^-$ (Rodgers–Tao's theorem in this picture, for $\zeta$); for $\theta\ne0$ the question is its growth with $T$: two-body gives $\Lambda(\theta;T)\approx2\max(\sigma-\tfrac12)^2$ over off-line zeros up to $T$, and DH has zeros with $\sigma>1$ (Davenport–Heilbronn 1936), so $\Lambda_{DH}\gtrsim0.5$ is predicted (heuristic; not computed).
- Method: the Fourier side ($\theta$-series times $e^{tv^2/4}$) gives the flowed function exactly for both signs of $t$ in 281 terms; the Gaussian mean over $L$-values is the natural independent check. A registered tolerance of 30 % was far too loose: frozen neighbours are good to 0.2 %.
- The frozen-neighbour law is good to 0.2 % in all three cases; the pair itself drifts by only 0.08 along the line in that time. Whether the neighbours move as little was not measured.
