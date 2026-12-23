# The "+1" between the short-interval and the long-interval variance of primes, and the crossover that exists (round 219, 23 Dec 2026)

Registration: [round219.txt](../../../data/study/preregister/round219.txt) (committed before any measurement on the primes). Code: [r219.py](../r219.py) (phases `theory`, `zeros`, `sieve`, `primes`; results [r219_theory.json](../../../data/study/r219_theory.json), [r219_zero.json](../../../data/study/r219_zero.json), [r219_primes.json](../../../data/study/r219_primes.json)), independent check [r219_check.py](../r219_check.py).

Status: rules R0–R6 passed; registered verdict (a): the $+1$ is a convention. Slips in section 9. Labels: **proved**, **conditional** (RH), **conjecture**, **computed**, **literature**.

**In short.** The short-interval law is quoted as $H(\ln(X/H) - \gamma - \ln 2\pi)$, the long-interval law of fact 2050 has $\ln(1/\delta) + 1 - \gamma - \ln 2\pi$. (1) Both are averages of one local law, variance$/H = \mathfrak D(H/x)$ at the point $x$, with the single constant $C = 1 - \gamma - \ln 2\pi$. (2) Averaging $\ln(x/H)$ uniformly over $[0, X]$ gives $\ln(X/H) - 1$: the $1$ is $-\int_0^1\ln t\,dt$. (3) The window does not enter the mean: the off-diagonal sum over zeros is the form factor beyond the Heisenberg time. (4) A crossover does exist, at $H \sim 1$, with an explicit function $e(H)$ from the singular series. On the primes to $3\cdot10^{10}$ the fixed-$H$ constant is $-2.40$ on $[0, X]$ and $-1.02$ on $[X, 2X]$, the dyadic mean at $\delta = 10^{-5}$ is $+0.006 \pm 0.014$ off $\mathfrak D$, and $e(H)$ is measured for $H = 1, \ldots, 3000$.

## 1. Conventions

$\psi(x) = \sum_{n \le x}\Lambda(n)$ (prime powers included, no half-weights). $\Delta = \psi(x+H) - \psi(x) - H$: the mean subtracted is the interval length. $H$ is either fixed or $H = \delta x$. $C := 1 - \gamma - \ln 2\pi = -1.415093$. $\mathfrak D(\delta)$ is the function of fact 2050; $\mathfrak D(\delta) = \ln(1/\delta) + C + \tfrac74\delta + O(\delta^2)$ (**proved**, expansion of the closed form; **computed**: $\mathfrak D - \ln(1/\delta) - C = 0.001749, 0.017413$ at $\delta = 10^{-3}, 10^{-2}$).

## 2. The local law and the dictionary

**Zero side (conditional, RH).** For fixed and for proportional $H$ alike, with $\delta = H/x$ and $w_\rho(\delta) = ((1+\delta)^\rho - 1)/\rho$:

$$\frac{\Delta(x)^2}{H} = \frac1\delta\Bigl|\sum_\rho w_\rho(\delta)\,x^{i\gamma}\Bigr|^2 + O(x^{-1}), \qquad \text{diagonal} = \frac1\delta\sum_\rho|w_\rho(\delta)|^2 = \mathfrak D(H/x).$$

The diagonal is a function of the point $x$. For any weight $W(x)\,dx$ of mass $1$ the diagonal part of the mean of $\Delta^2/H$ is $\int W(x)\,\mathfrak D(H/x)\,dx$. For fixed $H$ and the uniform weight on $[X, 2X]$:

$$\frac1X\int_X^{2X}\mathfrak D(H/x)\,dx = \frac HX\int_{H/2X}^{H/X}\mathfrak D(\delta')\,\frac{d\delta'}{\delta'^2},$$

an average of $\mathfrak D$ over the dyadic range of $\delta'$ with weight $\delta'^{-2}$ (**proved**, change of variable).

**Dictionary (calculus on the local law, leading order in $H/X$).**

| statistic | weight in $x$ | variance$/H$ | constant |
|---|---|---|---|
| $H = \delta x$ | any (ln-mean, $x\,dx$ on $[1, X]$, a dyadic window) | $\ln(1/\delta) + C$ | $-1.415093$ |
| $H$ fixed | uniform on $[0, X]$ or $[1, X]$ | $\ln(X/H) + C - 1$ | $-2.415093$ |
| $H$ fixed | uniform on $[X, 2X]$ | $\ln(X/H) + C + 2\ln 2 - 1$ | $-1.028798$ |
| $H$ fixed | $x^a\,dx$ on $[0, X]$, $a > -1$ | $\ln(X/H) + C - \tfrac1{a+1}$ | |
| $H$ fixed | at the point $x$ | $\ln(x/H) + C$ | $-1.415093$ |

The second line is the form $H(\ln(X/H) - \gamma - \ln 2\pi)$ of the short-interval literature (Montgomery–Soundararajan; quoted from memory, not re-read in this round); the first is Chan's form $\tfrac12\delta X^2(\ln(1/\delta) + 1 - \gamma - \ln 2\pi)$ and fact 2050. They are the same law: $\frac1X\int_0^X\ln(x/H)\,dx = \ln(X/H) - 1$.

**Sieve side (conjecture: Hardy–Littlewood with a power-saving error).** The same $1$ appears in the diagonal term: the density of $\Lambda(n)^2$ at $n$ is $\ln n$, and $\frac1X\sum_{n \le X}\Lambda(n)^2 = \ln X - 1 + o(1)$. At the point $x$, averaging over the position of the interval:

$$\frac{\mathbb E\,\Delta^2}{H} = \ln x - 1 + f(H), \qquad f(H) = \frac2H\sum_{1 \le h < H}(H - h)\,(\mathfrak S(h) - 1),$$

with $\mathfrak S$ the twin singular series ($0$ at odd $h$), and $f(H) = -\ln H + 2 - \gamma - \ln 2\pi + o(1)$ (**literature**: Montgomery–Soundararajan's sum of the singular series). So the sieve gives $\ln(x/H) + 1 - \gamma - \ln 2\pi$ locally, the same $C$. With the exact $\int\ln$ over the interval it gives $\ln(1/\delta) - \gamma - \ln 2\pi + \tfrac{1+\delta}{\delta}\ln(1+\delta)$, the "additive Hardy–Littlewood" curve of fact 2075, which is $\mathfrak D(\delta) - \tfrac74\delta + O(\delta^2)$ (**computed**: differences $0.001749, 0.017413, 0.166802$ at $\delta = 10^{-3}, 10^{-2}, 10^{-1}$).

## 3. The smooth zero density alone carries the constant

With $u = \ln(1+\delta)$ and the density $\frac1{2\pi}\ln\frac t{2\pi}$:

$$\frac2\delta\int_0^\infty\frac{4\sin^2(ut/2)}{t^2}\,\frac{\ln(t/2\pi)}{2\pi}\,dt = \frac u\delta\Bigl[\ln\frac1{\pi u} + 1 - \gamma - \ln 2\Bigr] = \ln\frac1\delta + 1 - \gamma - \ln 2\pi + O(\delta\ln\tfrac1\delta),$$

using $\int_0^\infty\frac{\sin^2 v}{v^2}\ln v\,dv = \frac\pi2(1 - \gamma - \ln 2)$ (**computed** in the check to $2\cdot10^{-5}$). So in the $\ln$-mean the constant comes from the diagonal and the mean density; no pair correlation enters (**conditional**: fact 2050). **Computed:** $\frac1\delta\sum_\rho|w_\rho|^2$ from the 40,000 zeros (height $33190.01$) plus the smooth tail and the $S(T)$ boundary term equals the closed form to $1.2\cdot10^{-9}$ at $\delta = 10^{-3}$ (head $5.3063172$, tail $0.1885963$), $5\cdot10^{-10}$ at $10^{-2}$, $2\cdot10^{-10}$ at $0.1$, $1.6\cdot10^{-9}$ at $0.5$. At $\delta = 1$ the tail needs Landau's term $2\Lambda(2)/(\pi\delta T) = 1.33\cdot10^{-5}$ (the mean of $\cos(\gamma\ln p^k)$ is $-\Lambda/(2\pi p^{k/2})$ per unit height, not $0$); with it the difference is $1.6\cdot10^{-10}$.

## 4. The window: why $u = \ln(1/\delta)/(2\pi L_w)$ is not a crossover variable

For a Hann window of $\ln$-length $L$ centred at $c = \ln x$ (**conditional**, exact):

$$\text{mean} = \mathfrak D(\delta) + O, \qquad O = \frac1\delta\sum_{\rho \ne \rho'}w_\rho\overline{w_{\rho'}}\,e^{i(\gamma - \gamma')c}\,h\bigl((\gamma - \gamma')L/2\bigr), \quad h(z) = \frac{\sin z}{z(1 - z^2/\pi^2)}.$$

The zeros that matter lie below height $\sim 1/\delta$, with spacing $2\pi/\ln(1/2\pi\delta)$; the window resolves them only if $L \gg \ln(1/\delta)$, so for a dyadic window almost every pair is unresolved. But each unresolved pair enters with the phase $e^{i(\gamma - \gamma')c}$. The expectation of $O$ is the form factor of the zeros at time $c = \ln x$, against the Heisenberg time $\ln(t/2\pi)$ at height $t$. The heights that matter are $t \lesssim x/H < x$: the time is beyond the Heisenberg time, where the form factor is $1$, i.e. the off-diagonal terms cancel on average (**conjecture**: pair correlation in Goldston–Montgomery's range $\alpha \ge 1$; on the sieve side: Hardy–Littlewood). Hence $\mathbb E\,O = 0$ for every window length, and $u$ governs only the size of the fluctuation of $O$.

**Computed (zero side, before the primes).** $O$ from the 40,000 zeros on the 14 dyadic windows $[10^6\cdot2^k, 10^6\cdot2^{k+1}]$: mean $+0.054$ (sd $0.415$) at $\delta = 10^{-3}$ ($u = 1.59$), $-0.021$ (sd $0.328$) at $10^{-2}$, $-0.056$ (sd $0.263$) at $0.1$, $-0.006$ (sd $0.030$) at $1$. A correction of $-1$ at $u = 1.59$ is $9.5$ standard errors away on the zero side alone.

What $u$ does control: the variance of $O$. For random phases it is $8\sum_{\gamma > \gamma'}|b_{\gamma\gamma'}|^2$; for white (Poisson-like) pairs this is $\mathfrak D^2\cdot2\delta/L$. On $[10^6, 10^{10}]$ at $\delta = 10^{-3}$ the zeros give $0.034$ against the white $0.081$: the window begins to resolve the zeros and their repulsion lowers the noise (**computed**; not a registered statement).

## 5. The crossover that exists: $H \sim 1$

The form factor is below $1$ only before the Heisenberg time, i.e. for zeros above height $\sim x$, i.e. for $H = \delta x \lesssim 1$. On the sieve side this regime is explicit (**conjecture**: Hardy–Littlewood; then exact):

$$\frac{\mathbb E\,\Delta^2}{H} = \mathfrak D(H/x) + e(H), \qquad e(H) := f(H) + \ln H - 2 + \gamma + \ln 2\pi,$$

$e(H) \to 0$ as $H \to \infty$, and $e(H) = \ln H - 2 + \gamma + \ln 2\pi$ for $H \le 1$, where the variance is $H(\ln x - 1)$: the regime $F(\alpha) = \alpha$ of Montgomery's theorem. The composite $\mathfrak D(H/x) + e(H)$ is a uniform approximation ($\mathfrak D$ exact at fixed $\delta$, $e$ exact for $H = o(x)$), not derived as one formula.

**Computed** ($\mathfrak S(h)$ to $2\cdot10^6$; direct double loop for $H \le 100$ in the check, agreement $3\cdot10^{-6}$):

| $H$ | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 30 | 64 | 100 | 300 | $10^3$ | $10^4$ | $10^5$ | $10^6$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $e(H)$ | 0.4151 | 0.1082 | 0.3939 | 0.1217 | -0.1525 | 0.1157 | -0.0314 | 0.1366 | -0.1105 | 0.0139 | 0.0368 | 0.0007 | 0.0053 | 0.0018 | 0.00006 | 0.00003 |

$\max|e|$ over integers: $0.19$ on $[10, 10^2]$, $0.057$ on $[10^2, 10^3]$, $0.0085$ on $[10^3, 10^4]$, $0.0026$ on $[10^4, 10^5]$, $4.4\cdot10^{-4}$ on $[10^5, 10^6]$. Under RH the exact identity mean $= \mathfrak D + O$ holds with all zeros; $e(H)$ is then the part of $O$ carried by the zeros above height $\sim x$, which no finite list of zeros contains.

## 6. Measurements (primes to $3\cdot10^{10}$, one sieve pass; $\pi(10^9) = 50847534$, $\psi(10^6) = 999586.5975$)

**Fixed $H$** (uniform mean over $x = 0, 1000, 2000, \ldots$; prediction: the mean of $\mathfrak D(H/x) + e(H)$ over the same points; SE: the registered Gaussian formula). The last columns are $V/H - \ln(X/H)$ with $X = 10^{10}$ (first and third block) or $2\cdot10^{10}$.

| window | $H$ | $V/H$ | predicted | diff | SE | $V/H - \ln(X/H)$ | predicted |
|---|---|---|---|---|---|---|---|
| $[0, 10^{10})$ | $10^3$ | 13.72132 | 13.70826 | +0.0131 | 0.0061 | -2.3968 | -2.4098 |
| | $10^4$ | 11.41621 | 11.40229 | +0.0139 | 0.0132 | -2.3993 | -2.4132 |
| | $10^5$ | 9.06644 | 9.09817 | -0.0317 | 0.0332 | -2.4465 | -2.4148 |
| | $10^6$ | 6.70583 | 6.79752 | -0.0917 | 0.0785 | -2.5045 | -2.4128 |
| $[0, 2\cdot10^{10})$ | $10^3$ | 14.40820 | 14.40141 | +0.0068 | 0.0046 | -2.4030 | -2.4098 |
| | $10^4$ | 12.11078 | 12.09543 | +0.0154 | 0.0099 | -2.3979 | -2.4132 |
| | $10^5$ | 9.81850 | 9.79118 | +0.0273 | 0.0253 | -2.3876 | -2.4149 |
| | $10^6$ | 7.52533 | 7.48962 | +0.0357 | 0.0612 | -2.3782 | -2.4139 |
| $[10^{10}, 2\cdot10^{10})$ | $10^3$ | 15.09509 | 15.09455 | +0.0005 | 0.0068 | -1.0230 | -1.0235 |
| | $10^4$ | 12.80536 | 12.78856 | +0.0168 | 0.0148 | -1.0102 | -1.0270 |
| | $10^5$ | 10.57056 | 10.48420 | +0.0864 | 0.0383 | -0.9424 | -1.0287 |
| | $10^6$ | 8.34483 | 8.18172 | +0.1631 | 0.0945 | -0.8655 | -1.0286 |

The constant is $-2.40$ on $[0, X)$ and $-1.02$ on $[X, 2X)$; the local value $-1.415$ is excluded in both (at $H = 10^3$: by $160$ and by $58$ SE). The largest deviations from the prediction are $2.3$ SE ($H = 10^5$ on $[10^{10}, 2\cdot10^{10})$) and $2.1$ SE; the twelve cells share data and are not independent.

**Proportional $H = \delta x$** (Hann mean over $\ln x$ of $\Delta^2/(\delta x)$; $r$ = measured $-\ \mathfrak D(\delta) - \langle e(\delta x)\rangle$). Dyadic windows, $k = 0..13$ ($k \le 12$ at $\delta = 1$):

| $\delta$ | $u$ | $\mathfrak D$ | mean $r$ | sd over windows | SE of mean | registered SE per window |
|---|---|---|---|---|---|---|
| $1.058\cdot10^{-5}$ | 2.63 | 10.0418 | +0.0064 | 0.0530 | 0.0142 | 0.0555 |
| $1.005\cdot10^{-4}$ | 2.11 | 7.7907 | +0.0169 | 0.1774 | 0.0474 | 0.1327 |
| $1.000\cdot10^{-3}$ | 1.59 | 5.4949 | +0.0535 | 0.4155 | 0.1110 | 0.2952 |
| $1.000\cdot10^{-2}$ | 1.06 | 3.2125 | -0.0213 | 0.3276 | 0.0876 | 0.4451 |
| $0.1000$ | 0.53 | 1.1027 | -0.0563 | 0.2632 | 0.0704 | 0.3514 |
| $1$ | 0 | 0.1876 | -0.0071 | 0.0310 | 0.0086 | 0.0481 |

Wider windows ($r$ per window; registered SE in brackets):

| $\delta$ | $[X, 16X]$, $X = 10^6, 1.6\cdot10^7, 2.56\cdot10^8$ | $u$ | $[10^6, 10^{10}]$ | $u$ |
|---|---|---|---|---|
| $10^{-5}$ | +0.0106, +0.0048, +0.0158 (0.028) | 0.66 | -0.0059 (0.015) | 0.20 |
| $10^{-4}$ | -0.0214, +0.1199, -0.0194 (0.066) | 0.53 | +0.0075 (0.036) | 0.16 |
| $10^{-3}$ | +0.0442, +0.0645, -0.0779 (0.148) | 0.40 | -0.0013 (0.081) | 0.12 |
| $10^{-2}$ | +0.2254, -0.1373, +0.0789 (0.168) | 0.26 | -0.0176 (0.029) | 0.08 |
| $0.1$ | +0.0916, +0.0679, +0.0637 (0.066) | 0.13 | -0.0033 (0.0037) | 0.04 |
| $1$ | +0.0023, -0.0036, +0.0051 (0.0092) | 0 | -0.0003 (0.0006) | 0 |

**Collapse.** Weighted fit of the 18 group means on $u$ (16 distinct values of $u$ from $0$ to $2.63$): slope $+0.0040 \pm 0.0052$, weighted mean $-0.0004 \pm 0.0006$. All curves are the zero curve; nothing depends on $u$. The correction $-1$ at large $u$ is excluded at $\delta = 10^{-5}$ by $70$ SE.

**Zero side against primes** (the term $O$ from the 40,000 zeros subtracted): $\max|r - O|$ over the cells $= 0.0046$ at $\delta = 10^{-3}$ (rms $0.0017$; the zeros reach only $33/\delta$), $3.9\cdot10^{-4}$ at $10^{-2}$, $1.6\cdot10^{-4}$ at $0.1$, $2\cdot10^{-5}$ at $1$. The zero side is valid for $\delta \ge 10^{-2}$, marginal at $10^{-3}$, not below: at $\delta = 10^{-5}, 10^{-4}$, for all fixed-$H$ cells and for small $H$ the primes are the only evidence.

**Small $H$** (all $n \in (1.008\cdot10^9, 1.2\cdot10^9]$, $\langle\ln x\rangle = 20.82094$; prediction $\langle\ln x\rangle - 1 + f(H)$; $e$ measured $= V/H - (\langle\ln x\rangle - \ln H + C)$; SE from 48 blocks):

| $H$ | $V/H$ | predicted | diff | SE | $e$ measured | $e(H)$ |
|---|---|---|---|---|---|---|
| 1 | 19.82034 | 19.82094 | -0.0006 | 0.0076 | +0.4145 | +0.4151 |
| 2 | 18.82039 | 18.82094 | -0.0006 | 0.0075 | +0.1077 | +0.1082 |
| 3 | 18.70066 | 18.70116 | -0.0005 | 0.0076 | +0.3934 | +0.3939 |
| 4 | 18.14081 | 18.14127 | -0.0005 | 0.0077 | +0.1213 | +0.1217 |
| 6 | 17.46022 | 17.46159 | -0.0014 | 0.0079 | -0.1539 | -0.1525 |
| 8 | 17.43922 | 17.44208 | -0.0029 | 0.0083 | +0.1128 | +0.1157 |
| 12 | 16.88400 | 16.88959 | -0.0056 | 0.0087 | -0.0370 | -0.0314 |
| 16 | 16.76300 | 16.76987 | -0.0069 | 0.0090 | +0.1297 | +0.1366 |
| 30 | 15.88738 | 15.89411 | -0.0067 | 0.0103 | -0.1173 | -0.1105 |
| 64 | 15.25361 | 15.26089 | -0.0073 | 0.0118 | +0.0067 | +0.0139 |
| 100 | 14.83334 | 14.83745 | -0.0041 | 0.0134 | +0.0327 | +0.0368 |
| 300 | 13.70726 | 13.70280 | +0.0045 | 0.0193 | +0.0052 | +0.0007 |
| 1000 | 12.48511 | 12.50335 | -0.0182 | 0.0299 | -0.0130 | +0.0053 |
| 3000 | 11.39619 | 11.40261 | -0.0064 | 0.0435 | -0.0033 | +0.0031 |

The oscillation of $e(H)$ between $-0.15$ and $+0.42$ for $H \le 30$ is in the primes to $0.007$.

**Rules.** R0 code checks; R1 the 12 fixed-$H$ cells within $4$ SE $+ 0.005$; R2 the six dyadic means within $3.5$ sem $+ 0.003$ ($t = +0.45, +0.36, +0.48, -0.24, -0.80, -0.83$) and above $-0.5$ at $u \ge 1.59$; R3 no cell of 107 beyond $4$ SE $+ 0.003$ (worst: $0.80$ of the bound); R4 slope and mean as above ($\mathrm{SE}_{\text{slope}} = 0.0052 \le 0.08$); R5 as above (bounds $0.03, 0.003, 0.001, 0.001$); R6 all 14 small-$H$ cells within $4$ SE $+ 0.005$ and the asymptotic law off by $0.41$ and $0.39$ at $H = 1, 3$. All passed. Check script: 17 checks, all passed.

## 7. Verdict

1. **The $+1$ is a convention** (registered criterion (a)). The local law has the one constant $1 - \gamma - \ln 2\pi$ in both regimes, on the zero side (section 3) and on the sieve side (section 2). The literature's $-\gamma - \ln 2\pi$ belongs to fixed $H$ averaged uniformly over $[1, X]$ and written with the top $X$ of the range.
2. **No crossover between (S) and (L).** One function $\mathfrak D(H/x)$ covers $H = x^\theta$ and $H = \delta x$; between $\delta = 10^{-5}$ and $1$ the primes follow it for dyadic, 16-fold and four-decade windows alike. The difference between the sieve curve and $\mathfrak D$ is the $O(\delta)$ background of fact 2086 ($\tfrac74\delta$) and the corners.
3. **The crossover is at $H \sim 1$**: $\mathfrak D(H/x) + e(H)$, with $e$ explicit from the twin singular series; on the zero side it is the form factor before the Heisenberg time.
4. **Fact 2086 (iii).** Its use is consistent: "the Montgomery–Soundararajan law $\mathfrak D \to \ln(1/\delta) + 1 - \gamma - \ln 2\pi$" is the local form of the sieve constant, and $B - A = 1 + \gamma + \ln 2\pi$ stands. The wording should say "local form" (the $[1, X]$ form reads $-\gamma - \ln 2\pi$). The step labelled heuristic there is not a constant but uniformity: the sieve derivation holds for $H \le x^{1/2-\epsilon}$ (given Hardy–Littlewood with error $x^{1/2+\epsilon}$), the zero theorem for fixed $\delta$ as the window grows, and the two ranges do not overlap. Each side gives $C$ on its own, so the constants agree without the matching; what the matching needs is $\mathbb E\,O = 0$ uniformly in $\delta$ (form factor $1$ beyond the Heisenberg time, including lower-order terms: **conjecture**). Measured: no deviation at $\delta = 10^{-5}$ to $\pm0.014$ and at $10^{-4}$ to $\pm0.047$.

## 8. Lesson

- Before looking for a mechanism behind a difference of constants, write each law at a point $x$. A constant attached to $\ln(X/H)$ depends on what $X$ is.
- "Unresolved pairs of zeros" does not mean "pair correlation changes the mean": the pairs carry phases, and the mean is the form factor at the time $\ln x$. Resolution changes the noise, not the expectation.
- The registered alternative was decided on the zero side for $\delta \ge 10^{-3}$ before the sieve ran; the registration said so and put the fresh evidence at $\delta \le 10^{-4}$, fixed $H$ and small $H$.

## 9. Registration slips

1. The Gaussian white SE underestimates the dyadic scatter at $\delta = 10^{-4}$ and $10^{-3}$ ($0.177$ against $0.133$; $0.415$ against $0.295$) and overestimates it at $\delta \ge 10^{-2}$. R2 uses the empirical scatter and R3 passes with margin, so no rule depends on it; the fixed-$H$ SE (same formula) may be low by a similar factor at $H \ge 10^5$, where the deviations are $2.3$ and $1.7$ SE.
2. The 16-block SE reported for fixed $H$ contains the trend of $\ln(x/H)$ across the blocks ($0.25$ on $[0, X)$) and is not a noise estimate.
3. Validation text: "the first small-$H$ block exactly" is met to $1.2\cdot10^{-13}$ relative (floating sums); the first version of the check script counted the prime 4507 twice in its own $\psi$ table and used an absolute tolerance there; both corrected, no change to r219.py.
4. Montgomery–Soundararajan and Chan are quoted from memory and from [CORNERS_22DEC.md](CORNERS_22DEC.md); no literature search was made in this round.
5. $\pi(3\cdot10^{10}) = 1300005926$ is printed as a reference value; it was not registered.

## 10. Open

1. Derive $\mathfrak D(H/x) + e(H)$ as one formula (the $O(\delta)$ background on the sieve side is the open point of fact 2086).
2. $e(H)$ from the zeros: the form factor with its arithmetic lower-order terms (Bogomolny–Keating) should reproduce the oscillation of $e$; its mean decays like $1/H$ (decade means $0.027, 0.0044, 0.00056, 0.00007$).
3. The noise of the window mean as a function of $u$: white for $u \gg 1$, reduced by the repulsion of the zeros for $u \lesssim 0.1$ ($0.034$ against $0.081$).
4. A prior-art check of the dictionary and of $e(H)$ (both are short computations; nothing here is claimed as new).
