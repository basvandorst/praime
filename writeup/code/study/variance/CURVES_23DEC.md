# The interval-variance law with corners for a degree-2 L-function: the curves 11a and 37a

> **In short:** Fact 2050 gives the $\ln$-mean variance of the primes in $(x,(1+\delta)x]$ as a closed form in the prime powers up to $1+\delta$, with corners at $\delta = p^k - 1$. The same holds for the $L$-function of an elliptic curve: (1) the explicit formula for $\psi_f$, with a bias $-2r$ from a central zero of order $r$; (2) Perron with the kernel $1/(s(1-s))$ gives $\sum_\rho|w_\rho|^2 = \delta D_f(\delta)$ in closed form, where $L'/L(1)$ cancels; (3) the corners have sizes $-2\Lambda_f(n)/n$, of both signs, and none at $\delta = 3$ when $a_2 = -2$. Checked on the zeros to $10^{-5}$ and on the primes to $10^8$ for 11a and 37a.

Round 220, registered in [round220.txt](../../../data/study/preregister/round220.txt) before any statistic of $\psi_f$ on the primes was computed. Code: [r220.py](../r220.py), check: [r220_check.py](../r220_check.py). Every step carries a label: **proved** (under the stated hypothesis), **computed**, or **heuristic**. What is classical: the explicit formula and the Hadamard product. What is ours: the closed form $D_f$ at fixed $\delta$ with its corners (ours, prior art not checked).

## 1. Conventions

- $E$ an elliptic curve over $\mathbb Q$ of conductor $N$, $f$ its weight-2 newform. **Analytic normalisation:** $L(s,f) = \sum a_n n^{-s}$ with $a_p = a_p^{\rm arith}/\sqrt p$, critical line $\mathrm{Re}\,s = \tfrac12$. The completed function $\Lambda(s) = (\sqrt N/2\pi)^s\,\Gamma(s+\tfrac12)\,L(s,f)$ is entire of order 1 and $\Lambda(s) = \varepsilon\Lambda(1-s)$.
- $-L'/L(s) = \sum\Lambda_f(n)n^{-s}$ with $\Lambda_f(p^k) = (\alpha_p^k + \beta_p^k)\ln p$, $\alpha_p + \beta_p = a_p$, $\alpha_p\beta_p = 1$ at a good prime, and $\Lambda_f(p^k) = a_p^k\ln p$ at a bad prime. In arithmetic terms $\Lambda_f(p) = a_p^{\rm arith}\ln p/\sqrt p$ and $\Lambda_f(p^2) = ((a_p^{\rm arith})^2 - 2p)\ln p/p$.
- $\psi_f(x) = \sum_{n\le x}\Lambda_f(n)$, $E_f(x) = \psi_f(x)/\sqrt x$, $y = 1+\delta$, $M(x) = \psi_f(yx) - \psi_f(x)$.
- Zero sums run over all nontrivial zeros $\rho$ (both signs of $\gamma$, with multiplicity, a central zero included). The trivial zeros of $L$ are the poles of $\Gamma(s+\tfrac12)$: $s = -\tfrac12 - k$, $k \ge 0$, all simple.
- $\gamma$ without index is Euler's constant; $\psi_\Gamma$ is the digamma function, $\psi_\Gamma(\tfrac12) = -\gamma - 2\ln2$, $\psi_\Gamma(\tfrac32) = 2 - \gamma - 2\ln2$.

The curves: 11a, $y^2 + y = x^3 - x^2 - 10x - 20$, $N = 11$, rank 0, $\varepsilon = +1$; 37a, $y^2 + y = x^3 - x$, $N = 37$, rank 1, $\varepsilon = -1$.

## 2. Derivation

**Step 1 (explicit formula; proved, classical).** Perron with $x^s/s$ applied to $-L'/L$ and a shift to the left. The residues: at $s = 0$: $-L'/L(0)$ ($L(0) \ne 0$ because $\Lambda(0) = \varepsilon\Lambda(1) \ne 0$); at a zero $\rho$: $-x^\rho/\rho$; at $s = -\tfrac12 - k$ ($-L'/L$ has residue $-1$): $x^{-k-1/2}/(k+\tfrac12)$. There is no pole at $s = 1$. So, for $x > 1$ not a prime power,

$$\psi_f(x) = -\sum_\rho\frac{x^\rho}{\rho} - \frac{L'}{L}(0) + \sum_{k\ge0}\frac{x^{-k-1/2}}{k+\frac12}.$$

**Step 2 (bias; proved under GRH).** A central zero of order $r$ contributes $-r\,x^{1/2}/\tfrac12 = -2r\sqrt x$. Under GRH the other zeros give an almost periodic function of $\ln x$ with mean 0, so the $\ln$-mean of $E_f$ is $-2r$: $0$ for 11a, $-2$ for 37a. The constant term decays: it adds $-L'/L(0)/\sqrt x$.

**Step 3 (the mean square; proved under GRH, by the proof of fact 2050, Theorem A).** $M(x) = -\sum_\rho w_\rho x^\rho + O(x^{-1/2})$, $w_\rho = (y^\rho - 1)/\rho$ (the constants cancel in the difference). The proof of Theorem A in [D_delta_proof.md](D_delta_proof.md) uses only the bound $|w_\rho| \ll 1/(1+|\gamma|)$, the count of zeros in unit intervals $\ll \ln(N(|t|+2))$ and real ordinates; all hold here under GRH. So the $\ln$-mean of $M(x)^2/x$ exists and equals $\sum_\lambda m(\lambda)^2|w_\lambda|^2$ over the distinct ordinates. For 11a and 37a all zeros below height 1000 are simple (computed), so the mean is $\sum_\rho|w_\rho|^2$; the central zero of 37a contributes the constant mean $-2(\sqrt y - 1)$ of $M/\sqrt x$ and the term $4(\sqrt y-1)^2$ to the mean square.

**Step 4 (the Hadamard sum $c_1(f)$; proved).** $\Lambda'/\Lambda(s) = \sum_\rho 1/(s-\rho)$ (symmetric summation; the constant of the Hadamard product is fixed by the functional equation). Hence $\sum_\rho 1/(1-\rho) = \Lambda'/\Lambda(1)$ and $\sum_\rho1/\rho = -\Lambda'/\Lambda(0) = \Lambda'/\Lambda(1)$, and

$$c_1(f) := \sum_\rho\frac1{\rho(1-\rho)} = 2\frac{\Lambda'}{\Lambda}(1) = 2\frac{L'}{L}(1) + \ln\frac N{4\pi^2} + 2\psi_\Gamma(\tfrac32) = 2\frac{L'}{L}(1) + A_N,\qquad A_N = \ln\frac N{4\pi^2} + 4 - 2\gamma - 4\ln2.$$

Under GRH $c_1(f) = \sum_\rho1/|\rho|^2$, the $\ln$-mean of $E_f^2$; a central zero of order $r$ carries $4r$ of it.

**Step 5 (the generating sum $g_f$; proved, no hypothesis).** Put $H(s) = (y^s-1)(y^{1-s}-1)/(s(1-s)) = (y + 1 - y^s - y^{1-s})/(s(1-s))$, so that by the symmetry $\rho \leftrightarrow 1-\rho$

$$\sum_\rho H(\rho) = (y+1)\,c_1(f) - 2\,g_f(y),\qquad g_f(y) := \sum_\rho\frac{y^\rho}{\rho(1-\rho)}.$$

Perron with $y^s/(s(1-s)) = y^s/s - y^s/(s-1)$ on $\mathrm{Re}\,s = c > 1$: $\frac1{2\pi i}\int(-L'/L)(s)\,y^s/(s(1-s))\,ds = -\sum_{n\le y}\Lambda_f(n)(y/n - 1) =: -S(y)$. Shifting to the left collects the residues $+y\,L'/L(1)$ at $s = 1$ (from $1/(1-s)$; $L(1) \ne 0$), $-L'/L(0)$ at $s = 0$, $-y^\rho/(\rho(1-\rho))$ at the zeros, and $+y^{-k-1/2}/((k+\tfrac12)(k+\tfrac32))$ at the trivial zeros. The kernel decays like $|s|^{-2}$, so the sum over zeros converges absolutely. Hence

$$g_f(y) = S(y) + y\frac{L'}{L}(1) - \frac{L'}{L}(0) + T_f(y),\qquad T_f(y) = \sum_{k\ge0}\frac{y^{-k-1/2}}{(k+\frac12)(k+\frac32)} = 2\sqrt y - (y-1)\ln\frac{\sqrt y+1}{\sqrt y-1}.$$

The functional equation at $s = 0$: $-L'/L(0) = \ln(N/4\pi^2) + \psi_\Gamma(\tfrac12) + \psi_\Gamma(\tfrac32) + L'/L(1) = c_1 - 2 - L'/L(1)$. So $g_f(y) = S(y) + (y-1)L'/L(1) + c_1 - 2 + T_f(y)$; at $y = 1$, $T_f = 2$ and $g_f(1) = c_1$, as it must. There is no $y\ln y$ term (no pole); the conductor and the gamma factor enter through $A_N$ only.

**Step 6 (the closed form; proved, no hypothesis).** Insert Step 5: $L'/L(1)$ cancels, and with $K_f(\delta) := \sum_\rho H(\rho)$

$$K_f(\delta) = \delta D_f(\delta),\qquad D_f(\delta) = A_N + \frac{4(1-\sqrt{1+\delta})}{\delta} + 2\ln\frac{\sqrt{1+\delta}+1}{\sqrt{1+\delta}-1} - \frac2\delta\sum_{n\le1+\delta}\Lambda_f(n)\Bigl(\frac{1+\delta}n - 1\Bigr).$$

Under GRH, $H(\rho) = |w_\rho|^2$ and $D_f(\delta)$ is the $\ln$-mean of $M(x)^2/(\delta x)$ (simple zeros assumed).

**Step 7 (small $\delta$; proved by expansion of Step 6).** $D_f(\delta) = 2\ln(1/\delta) + \ln(N/4\pi^2) + 2 - 2\gamma + \tfrac32\delta + O(\delta^2)$. The constant is twice the zeta constant $1 - \gamma - \ln2\pi$ of fact 2090 plus $\ln N$: degree 2, and the conductor in the density of zeros $(1/2\pi)\ln(N\gamma^2/4\pi^2)$.

**Step 8 (corners; proved).** $S(y)$ is piecewise linear in $y$ with slope $\sum_{n\le y}\Lambda_f(n)/n$, so the slope of $K_f$ jumps at $\delta = n - 1$ by $-2\Lambda_f(n)/n$ and that of $D_f$ by $-2\Lambda_f(n)/(n(n-1))$. The sizes are signed and carry the coefficients. At $n = 4$: $\Lambda_f(4) = ((a_2^{\rm arith})^2 - 4)\ln2/2$, which is $0$ for both curves ($a_2^{\rm arith} = -2$): no corner at $\delta = 3$.

| $n$ | $\Lambda_f(n)$, 11a | jump of $K_f$ | $\Lambda_f(n)$, 37a | jump of $K_f$ | zeta: $-2\Lambda(n)/n$ |
|---|---|---|---|---|---|
| 2 | $-0.98026$ | $+0.98026$ | $-0.98026$ | $+0.98026$ | $-0.69315$ |
| 3 | $-0.63428$ | $+0.42286$ | $-1.90285$ | $+1.26857$ | $-0.73241$ |
| 4 | $0$ | $0$ | $0$ | $0$ | $-0.34657$ |
| 5 | $+0.71976$ | $-0.28791$ | $-1.43953$ | $+0.57581$ | $-0.64378$ |

**Step 9 (cross terms; heuristic).** For two different $L$-functions (11a, 37a, zeta with its main term removed) the $\ln$-mean of $M_aM_b/x$ is the sum over common ordinates of $w^{(a)}\overline{w^{(b)}}$ (GRH), hence $0$ if there is none. That distinct primitive $L$-functions share no ordinate is a conjecture; below height 1000 the smallest distance between ordinates of two of the three is $8.7\cdot10^{-5}$ (computed).

**Step 10 (the tail of the truncated zero sum; heuristic, used only for the numerical check).** The density of zeros at height $g$ is $\frac1\pi\ln\frac{\sqrt N g}{2\pi} - \frac1\pi\sum_n\frac{\Lambda_f(n)}{\sqrt n}\cos(g\ln n)$. The second part resonates with $-2\sqrt y\cos(g\ln y)$ in $H$ when $y = n$: the sum over $|\gamma| > T$ then holds the extra term $2\Lambda_f(n)/(\pi T)$. So the truncated zero sum converges like $1/T^2$ away from a corner and like $1/T$ at a corner; at $\delta = 1$ and $T = 1000$ the term is $-6.2\cdot10^{-4}$ and is needed for agreement.

## 3. Constants (computed)

| | 11a | 37a |
|---|---|---|
| $A_N$ | $-1.2048789121$ | $+0.0081437278$ |
| $L'/L(1)$ (PARI `lfun`; own incomplete-gamma series to $10^{-9}$) | $0.7297650145$ | $2.1848777090$ |
| $c_1(f) = 2L'/L(1) + A_N$ | $0.25465112$ | $4.37789915$ |
| $c_1$ from the zeros below 1000 plus density tail | $0.25465238$ | $4.37789929$ |
| $L'/L(0)$ | $2.475114$ | $-0.193021$ |
| constant of $D_f$ at small $\delta$: $\ln(N/4\pi^2) + 2 - 2\gamma$ | $-0.43229$ | $+0.78073$ |
| zeros used ($0 < \gamma < 1000$) | 1678 | 1870, and the central zero |
| first zero | $6.36261389$ | $5.00317001$ |

## 4. Zero side (computed, before registration)

Zeros by PARI `lfunzeros` to height 1000; tail of the zero sum from the density of Step 10. $K_f = \delta D_f$ from Step 6 against the zero sum:

| $\delta$ | 11a: zeros + tail | closed form | difference | 37a: zeros + tail | closed form | difference |
|---|---|---|---|---|---|---|
| 0.1 | 0.4316986 | 0.4316972 | $+1.5\cdot10^{-6}$ | 0.5529993 | 0.5529994 | $-1.5\cdot10^{-7}$ |
| 0.5 | 0.7910197 | 0.7910127 | $+7.0\cdot10^{-6}$ | 1.3975239 | 1.3975240 | $-1.9\cdot10^{-7}$ |
| 1 | 0.6637674 | 0.6637612 | $+6.2\cdot10^{-6}$ | 1.8767834 | 1.8767838 | $-4.0\cdot10^{-7}$ |
| 1.5 | 0.8312467 | 0.8312443 | $+2.3\cdot10^{-6}$ | 2.6507785 | 2.6507783 | $+2.0\cdot10^{-7}$ |
| 2 | 0.9101309 | 0.9101287 | $+2.2\cdot10^{-6}$ | 3.3361742 | 3.3361740 | $+2.6\cdot10^{-7}$ |
| 2.5 | 1.1508678 | 1.1508568 | $+1.1\cdot10^{-5}$ | 4.6062689 | 4.6062695 | $-6.6\cdot10^{-7}$ |
| 4.1 | 1.7265130 | 1.7265009 | $+1.2\cdot10^{-5}$ | 8.5622595 | 8.5622608 | $-1.3\cdot10^{-6}$ |

The tail is $0.010$ to $0.031$, so the agreement is to $10^{-3}$ of the tail. Without the resonant term of Step 10 the difference at $\delta = 1$ is $+6.3\cdot10^{-4}$ for both curves. Source: [r220_theory_output.txt](../../../data/study/r220_theory_output.txt), [r220_theory.json](../../../data/study/r220_theory.json).

## 5. The primes (computed; registered rules)

**Data.** $a_p$ by PARI `ellap` for the 5,761,455 primes to $10^8$ and the 1404 prime powers; $\psi_f$ exact at the grid points $x_j = 10^4e^{jh}$, $h = \ln2/13860$, $j \le 184{,}167$. For each $\delta$ the base points are $x_j \in [10^4, 10^8/(1+\delta)]$, flat in $\ln x$. $\hat D = $ mean of $M(x_j)^2/(\delta x_j)$. SE: the standard deviation in the random-phase model with the true zeros (closed form, checked against 300 draws). The zero-corrected value is $K_{\rm corr} = \hat K - {\rm OD}$, where OD is the off-diagonal term of the zeros below 1000 with their true phases on the same points; its tolerance is $0.002(2+\delta)$.

**Levels** (all 21 in [r220_primes_output.txt](../../../data/study/r220_primes_output.txt)):

| $\delta$ | 11a: $\hat D$ | $D_f$ | SE | $z$ | $K_{\rm corr} - K_f$ | 37a: $\hat D$ | $D_f$ | SE | $z$ | $K_{\rm corr} - K_f$ | zeta $D$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 5.5745 | 5.6318 | 0.1772 | $-0.32$ | $-0.00098$ | 6.0714 | 6.8449 | 0.2663 | $-2.90$ | $-0.00131$ | 1.6902 |
| 0.1 | 4.2860 | 4.3168 | 0.1757 | $-0.18$ | $-0.00100$ | 5.1052 | 5.5298 | 0.2459 | $-1.73$ | $-0.00147$ | 1.1026 |
| 0.5 | 1.5558 | 1.5819 | 0.0346 | $-0.76$ | $-0.00122$ | 2.9007 | 2.7950 | 0.1471 | $+0.72$ | $-0.00173$ | 0.2047 |
| 1 | 0.6703 | 0.6638 | 0.0145 | $+0.45$ | $-0.00087$ | 1.9320 | 1.8768 | 0.0674 | $+0.82$ | $-0.00156$ | 0.1876 |
| 2 | 0.4617 | 0.4551 | 0.0142 | $+0.47$ | $-0.00130$ | 1.6673 | 1.6681 | 0.0478 | $-0.02$ | $-0.00171$ | 0.1287 |
| 3 | 0.4519 | 0.4535 | 0.0168 | $-0.10$ | $-0.00169$ | 1.9053 | 1.9484 | 0.0541 | $-0.80$ | $-0.00287$ | 0.0798 |
| 4 | 0.4054 | 0.4305 | 0.0180 | $-1.40$ | $-0.00254$ | 2.0160 | 2.0664 | 0.0340 | $-1.48$ | $-0.00249$ | 0.0927 |

Largest $\vert z\vert$ over the 42 cells: $2.90$ (37a at $\delta = 0.05$; the zeros' own off-diagonal term there is $-0.037$ in $K$, that is $-2.8$ SE: the primes follow the zeros). Largest $\vert K_{\rm corr} - K_f\vert$: $0.0025$ (11a), $0.0033$ (37a), against tolerances $0.0041$ to $0.0122$. The zeta law is $16$ to $59$ SE away from the measured values at every level.

**Corners.** Second differences of $K$ with step $0.1$, zero-corrected, all three points on one window:

| $\delta_0$ | $n$ | 11a: measured | predicted | without the corner | slope jump: measured, predicted | 37a: measured | predicted | without the corner | slope jump: measured, predicted |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2 | $+0.09009$ | $+0.09096$ | $-0.00711$ | $+0.972$, $+0.980$ | $+0.08988$ | $+0.09097$ | $-0.00710$ | $+0.970$, $+0.980$ |
| 2 | 3 | $+0.03973$ | $+0.04028$ | $-0.00194$ | $+0.417$, $+0.423$ | $+0.12328$ | $+0.12457$ | $-0.00208$ | $+1.254$, $+1.269$ |
| 3 | 4 | $-0.00082$ | $-0.00079$ | same | $-0.000$, $0$ | $-0.00049$ | $-0.00059$ | same | $+0.001$, $0$ |
| 4 | 5 | $-0.02801$ | $-0.02924$ | $-0.00045$ | $-0.276$, $-0.288$ | $+0.05588$ | $+0.05713$ | $-0.00045$ | $+0.563$, $+0.576$ |

All eight corners have the predicted sign and size to $0.0013$ in the second difference ($0.013$ in the slope jump); the corners at $\delta = 1, 2$ point upwards (against zeta's), 11a and 37a differ in sign at $\delta = 4$, and there is no corner at $\delta = 3$. Raw second differences (step $0.5$, random-phase SE): all eight within $2$ SE of the prediction; only 11a at $\delta = 1$ has the power to reject "no corner" on the raw window, and does so by $12.1$ SE ($+0.322$ against $+0.295$ predicted and $-0.195$ without the corner, SE $0.043$).

**Bias.** Mean of $E_f$ on the grid: 11a $-0.00705$ against $-0.00532 \pm 0.00827$; 37a $-2.00280$ against $-1.99959 \pm 0.01201$. The rank is visible as the mean $-2r$.

**Cross terms.** Twelve cells ($\delta = 0.1, 0.5, 1, 2$; pairs 11a·37a, 11a·zeta, 37a·zeta): all $\vert z\vert \le 1.18$; normalised correlations between $-0.085$ and $+0.019$.

**Rules.** R0 (zeta pipeline, largest $\vert z\vert$ $1.45$), R1, R1b, R2, R2b, R3, R4, R5: all PASS. The independent check ([r220_check.py](../r220_check.py), [output](../../../data/study/r220_check_post_output.txt)): 169 of 169 checks pass in mode `post`.

## 6. Not clean, and a heuristic for it (post hoc, not registered)

$K_{\rm corr} - K_f$ is negative in all 42 cells: $-0.001$ to $-0.003$, about a tenth of the tail of the zero sum. The primes carry slightly less variance than the diagonal sum over the zeros above height 1000.

Heuristic: for degree 2 the density of zeros at height $g$ is $\frac1\pi\ln\frac{\sqrt Ng}{2\pi}$, so the Heisenberg time there is $2\ln\frac{\sqrt Ng}{2\pi}$, twice that of zeta. At the point $x$ the zeros above $g^{\ast}(x) = 2\pi\sqrt{x/N}$ are inside it and carry the form factor $\tau = \ln x/(2\ln\frac{\sqrt Ng}{2\pi}) < 1$ instead of 1. With $T = 1000$ this bites for $x < x^{\ast} = N(T/2\pi)^2$: $2.8\cdot10^5$ for 11a, $9.4\cdot10^5$ for 37a, inside the window. With the crude weight $2(y+1)/g^2$ per zero the deficit is $\frac{2(y+1)}{\pi T}(\ln\frac{\sqrt NT}{2\pi} + 1 - \tfrac12\ln x)$ for $x < x^{\ast}$ and $\frac{2(y+1)}{\pi g^{\ast}(x)}$ above. Averaged over the window ([r220_posthoc.json](../../../data/study/r220_posthoc.json)):

| $\delta$ | 11a measured | heuristic | 37a measured | heuristic |
|---|---|---|---|---|
| 0.1 | $-0.00100$ | $-0.00117$ | $-0.00147$ | $-0.00169$ |
| 0.5 | $-0.00122$ | $-0.00144$ | $-0.00173$ | $-0.00207$ |
| 1.1 | $-0.00138$ | $-0.00185$ | $-0.00204$ | $-0.00266$ |
| 2.5 | $-0.00161$ | $-0.00284$ | $-0.00258$ | $-0.00408$ |
| 4.1 | $-0.00181$ | $-0.00402$ | $-0.00330$ | $-0.00577$ |

Sign, order of magnitude and the ratio between the curves are right; the size is 15 % too large at small $\delta$ and a factor 2 at large $\delta$, where the weight $(y+1)$ ignores the oscillating part of $H$. The obstacle is this weight; the next step is the exact weight $y + 1 - 2\sqrt y\cos(g\ln y)$ under the form factor, then a registered test at a second truncation height (the offset must scale like $1/T$ and vanish when $x_{\min} > N(T/2\pi)^2$). Consequence for the law itself: at finite $x$ the fixed-$\delta$ mean of a degree-2 statistic is reached only by the zeros below $2\pi\sqrt{x/N}$; this does not change the $\ln$-mean limit of Step 3.

## 7. Registration slips

1. The registration gives $J = 184{,}146$; the code's value, used throughout, is $184{,}167$ (a typing error in the text).
2. The first sieve run stopped on an assertion in its last block (primes between $x_J = 99{,}996{,}531$ and $10^8$ lie beyond the last grid point) before it wrote or printed anything. The fix drops those primes from the bins; the code check became $\psi(10^8) = 99{,}998{,}242.797$. A dry run to $3\cdot10^6$ (prime count and $\psi$ of zeta only) tested the fix.
3. The check script's own tail integral was repaired before registration (first by a quadrature that still failed for $\delta > 1$, then, after registration, by four terms of integration by parts); the parts B and D of mode `pre` passed in the first run and were not rerun after the repair of part C. The recomputation of R1b and R2b was added to the check after registration.
4. R1 and R2 were forecast by the zero side (stated in the registration); the blind content is R1b, R2b, R3, R5.

## 8. Verdict

The interval-variance law of fact 2050 carries over to degree 2 with the closed form of Step 6: no pole term, the constant $A_N$ from conductor and gamma factor, and corners whose sizes are the coefficients $-2\Lambda_f(n)/n$. On the primes to $10^8$ the levels, eight corners (two signs, one absent), the bias $-2r$ and the independence of the three statistics agree with the predictions. Status: the closed form is proved (no hypothesis); its reading as a variance is proved under GRH for $L(E,s)$ and simple zeros; cross terms heuristic; the finite-$x$ offset of Section 6 is heuristic and open. The explicit formula is classical; the closed form with corners is ours, prior art not checked.

## Validation

```
S=<scratch dir>
python3 writeup/code/study/r220.py theory $S      # 4.5 min the first time (PARI zeros), 40 s with cached zeros
python3 writeup/code/study/r220_check.py pre $S   # 5 min (own L-series, Monte Carlo)
python3 writeup/code/study/r220.py sieve $S       # 5.5 min
python3 writeup/code/study/r220.py primes $S      # 15 s
python3 writeup/code/study/r220_check.py post $S  # 30 s
python3 writeup/code/study/r220.py posthoc $S     # 1 s
```
