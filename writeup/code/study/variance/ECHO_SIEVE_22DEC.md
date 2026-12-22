# The echo is already in the sieve: the corners of $\mathfrak D(\delta)$ from Hardy–Littlewood for affine pairs (round 202, 22 Dec 2026)

Registration: [round202.txt](../../../data/study/preregister/round202.txt) (committed before computing). Code: [r202.py](../r202.py) (sum rule, line mass on the primes, covariance of the $\psi$-error, assembly table; results [r202.json](../../../data/study/r202.json)), independent check [r202_check.py](../r202_check.py) ([r202_check.json](../../../data/study/r202_check.json)).

Status: all eight registered rules passed. The singular part of the covariance of the primes at the macroscopic scale (the corners of $\mathfrak D$ at $\delta = p^a - 1$, with the exact slope jumps, and the absence of corners elsewhere) follows from the Hardy–Littlewood conjecture for the pair of forms $(n, kn + j)$. The smooth part does not follow from pair asymptotics: a background $1/n + 1/m$ of the kernel, equal to $2\ln(1+\delta)$ in $\mathfrak D$, is missing, and without it the assembled variance is negative. Labels: **proved**, **heuristic**, **computed**.

## 1. The object: one kernel

Let $E(x) = (\psi(x) - x)/\sqrt x$ and $c_y$ the mean over $\ln x$ of $E(x)E(yx)$. With $y = 1 + \delta$ and $\Delta = \psi(yx) - \psi(x) - \delta x = \sqrt{yx}\,E(yx) - \sqrt x\,E(x)$,

$$\frac{\Delta^2}{x} = y\,E(yx)^2 + E(x)^2 - 2\sqrt y\,E(x)E(yx), \qquad \delta\,\mathfrak D(\delta) = (2 + \delta)\,c_1 - 2\,g(y), \qquad g(y) := \sqrt y\,c_y .$$

(**proved**, algebra; the mean of $E(yx)^2$ equals that of $E(x)^2$.) On the zero side (RH, simple zeros, diagonal terms only, as in Theorem A of [D_delta_proof.md](D_delta_proof.md)) $c_y = \sum_\rho y^{i\gamma}/\lvert\rho\rvert^2$, so $g(y) = \sum_\rho y^\rho/(\rho(1-\rho))$, and the explicit formulas for $\sum_\rho y^\rho/\rho$ and $\sum_{n \le y}\Lambda(n)/n$ give (**proved** under the same hypotheses; it is the tube form of Theorem B)

$$g(y) = \sum_{n \le y} \Lambda(n)\Bigl(\frac yn - 1\Bigr) - y\ln y + (1 + \gamma)\,y - \ln 2\pi + T(y), \qquad T(y) = \sum_{j \ge 1} \frac{y^{-2j}}{2j(2j+1)} .$$

$g(1) = 2 + \gamma - \ln 4\pi$. Checked against 40,000 zeros for 16 values of $y \in [1, 13]$: differences at most $7\cdot10^{-6}$ (**computed**). So $c_k$ is not "a constant times $-\Lambda(k)/\sqrt k$ plus a smooth term": $g$ is continuous with a corner at every prime power, and the clean signature of $\Lambda(k)$ is the second difference

$$A_k := g(k+1) - 2g(k) + g(k-1) - \bigl[s(k+1) - 2s(k) + s(k-1)\bigr] = \frac{\Lambda(k)}{k}, \qquad s(y) = -y\ln y + (1+\gamma)y - \ln 2\pi + T(y).$$

**The kernel.** Write $\varepsilon_n = \Lambda(n) - 1$. The covariance of $\psi(x) - x$ and $\psi(x') - x'$ under dilation averaging is $x\,g(x'/x)$, so the covariance density of $\varepsilon_n$ and $\varepsilon_m$ is $K(n, m) = \partial_x\partial_{x'}[x\,g(x'/x)] = (1/n)\,\kappa(m/n)$ with $\kappa(r) = -r\,g''(r)$. With $T''(r) = 1/(r^2(r^2-1))$ (**proved**), for $m > n$:

$$K(n,m) = -\sum_{k \ge 2} \Lambda(k)\,\delta(m - kn) \;+\; \frac1n + \frac1m \;-\; \frac{1}{2(m-n)} \;-\; \frac{1}{2(m+n)} .$$

The four smooth terms are the partial fractions of $(1/n)\,[1 - 1/(r(r^2-1))]$: the $1$ is the pole of $\zeta$, the rest the trivial zeros. The kernel says: the covariance of the primes at ratio $r$ is minus the prime-power measure at $r$, centred, plus an archimedean tail. That is the echo in prime language.

## 2. Mechanism (A) fails, mechanism (B) is right

**(A) Additive Hardy–Littlewood, $h$ up to $\delta x$** (**heuristic**, round 196). Inserting $\Lambda(n)\Lambda(n+h) \sim \mathfrak S(h)$ for all $h \le H = \delta x$, with the diagonal $\sum_{x < n \le yx}\Lambda(n)^2 = \delta x\ln x + yx\ln y - \delta x + \dots$ and $\sum_{h \le H}(H - h)\mathfrak S(h) = H^2/2 - \tfrac12 H\ln H + \tfrac12(1 - \gamma - \ln 2\pi)H$, gives

$$V_1(\delta) = \ln\frac1\delta - \gamma - \ln 2\pi + \frac{1+\delta}{\delta}\ln(1+\delta),$$

smooth in $\delta$, equal to the sieve law $V_0 = \ln(1/\delta) + 1 - \gamma - \ln 2\pi$ as $\delta \to 0$, and negative from $\delta$ between $0.2$ and $0.3$ on. It has no corners, and it cannot have any: for a fixed $h$ the pairs $(n, n+h)$ meet the line $m = kn$ at the single point $n = h/(k-1)$, so a mass of order one per unit length along that line changes $\sum_{n \le x}\Lambda(n)\Lambda(n+h)$ by $O(1)$, far below any admissible error term. The uniformity in $h$ is not the issue; the slicing by $h$ is blind to the lines. In kernel terms (A) keeps only the term $-1/(2(m-n))$ and the diagonal constant.

**(B) Affine pairs.** For $k \ge 1$ the Hardy–Littlewood constant of the forms $n$ and $kn + j$ is

$$\mathfrak S_k(j) = \prod_p \frac{1 - \nu_p/p}{(1 - 1/p)^2} = \mathbf 1[(j,k) = 1]\;\mathfrak S(jk),$$

because $\nu_p = p$ if $p \mid k,\ p \mid j$; $1$ if $p \mid k,\ p \nmid j$ or $p \nmid k,\ p \mid j$; $2$ otherwise (**proved**; $\mathfrak S$ is the twin series; enumeration of $\nu_p$ for $p \le 400$ in the check). In Ramanujan sums the local factor is $1 + c_p(j)/(p-1)^2$ for $p \nmid k$ and $1 - c_p(j)/(p-1)$ for $p \mid k$, and $\sum_j c_p(j) j^{-s} = \zeta(s)(p^{1-s} - 1)$, so (**proved**, $\operatorname{Re} s > 1$, and by continuation)

$$F_k(s) := \sum_{j \ge 1} \frac{\mathfrak S_k(j)}{j^s} = \zeta(s) \prod_{p \nmid k}\Bigl(1 + \frac{p^{1-s} - 1}{(p-1)^2}\Bigr) \prod_{p \mid k}\Bigl(1 - \frac{p^{1-s} - 1}{p - 1}\Bigr).$$

The product over all $p$ of the first factor is $\zeta(1+s)\,G(s)$ with $G$ analytic for $\operatorname{Re} s > -1$ and $G(0) = 1$. At $s = 1$ every factor is $1$: the mean of $\mathfrak S_k$ is $1$. At $s = 0$ the factor at $p \mid k$, divided by the factor it replaces, is $s\ln p + O(s^2)$. Hence the pole of $\zeta(1+s)$ survives only for $k = 1$ (the Montgomery–Soundararajan term $-\tfrac12\ln J$), is cancelled to the constant $\zeta(0)\ln p$ when $k$ is a power of $p$, and is over-cancelled to $0$ when $k$ has two prime factors:

$$F_k(0) = -\tfrac12\,\Lambda(k) \quad (k \ge 2), \qquad \sum_{j \ge 1}\Bigl(1 - \frac jJ\Bigr)\mathfrak S_k(j) = \frac J2 - \frac{\Lambda(k)}2 + O(J^{-1/2+\epsilon}),$$

and, summed over all $j \in \mathbb Z$ with $\mathfrak S_k(0) = 0$: $\sum_j w(j/J)(\mathfrak S_k(j) - 1) \to -\Lambda(k)\,w(0)$ (**proved** for the Cesàro weight by shifting the contour to $\operatorname{Re} s = -\tfrac12$; the identity $-\sum_{d \mid k}\mu(d)\ln d = \Lambda(k)$ in the form "one vanishing local factor per prime of $k$"). The same computation for $am - bn = j$, $(a,b) = 1$, puts a vanishing factor at every prime of $ab$: no mass at a rational ratio that is not a prime power or its inverse (**proved** for the series; not checked numerically).

**Hardy–Littlewood for $(n, kn+j)$ therefore puts the mass $-\Lambda(k)$ on the line $m = kn$** (**heuristic**: the conjecture itself, used for bounded $j$ and $n \to \infty$, which is its standard range). This is the delta term of the kernel exactly. In $\mathfrak D$ the two lines $m = kn$ and $n = km$ contribute $-(2/\delta)\Lambda(k)((1+\delta)/k - 1)$ for $k \le 1 + \delta$: the prime sum of fact 2050, slope jump $-2\Lambda(k)/(k(k-1))$ at $\delta = k - 1$, no corner at $6, 10, 12, \dots$

## 3. Assembly: what Hardy–Littlewood gives and what is missing

| piece of $K(n,m)$, $m > n$ | in $\mathfrak D(\delta)$ | source | label |
|---|---|---|---|
| diagonal and $-1/(2(m-n))$ | $V_1(\delta)$ | twin Hardy–Littlewood, Montgomery–Soundararajan constants | heuristic (classical) |
| $-\Lambda(k)\,\delta(m - kn)$ | $-(2/\delta)\sum_{n \le 1+\delta}\Lambda(n)((1+\delta)/n - 1)$ | Hardy–Littlewood for $(n, kn+j)$, section 2 | heuristic, constant proved |
| $-1/(2(m+n))$ | $\frac{2+\delta}{\delta}\ln(1 + \delta/2) - \frac{1+\delta}{\delta}\ln(1+\delta)$ | Goldbach Hardy–Littlewood: $\sum_{N \le X}(\mathfrak S(N) - 1) \sim -\tfrac12\ln X$ | heuristic (attribution) |
| $1/n + 1/m$ | $2\ln(1+\delta)$ | not from pair asymptotics | missing |

The sum of the four rows is $\mathfrak D(\delta)$ identically (**proved**, section 1; **computed** at 20 values, table below, last column equal to $\mathfrak D$ to all printed digits).

| $\delta$ | $\mathfrak D$ | $V_0$ | $V_1$ | $V_1$ + lines | + Goldbach | + $2\ln(1+\delta)$ |
|---|---|---|---|---|---|---|
| 0.05 | 1.69062 | 1.58064 | 1.60523 | 1.60523 | 1.59304 | 1.69062 |
| 0.1 | 1.10271 | 0.88749 | 0.93590 | 0.93590 | 0.91209 | 1.10271 |
| 0.2 | 0.60740 | 0.19435 | 0.28827 | 0.28827 | 0.24276 | 0.60740 |
| 0.3 | 0.38512 | -0.21112 | -0.07421 | -0.07421 | -0.13961 | 0.38512 |
| 0.5 | 0.20470 | -0.72195 | -0.50555 | -0.50555 | -0.60623 | 0.20470 |
| 0.7 | 0.16038 | -1.05842 | -0.76975 | -0.76975 | -0.90087 | 0.16038 |
| 0.9 | 0.17124 | -1.30973 | -0.95471 | -0.95471 | -1.11247 | 0.17124 |
| 1.0 | 0.18760 | -1.41509 | -1.02880 | -1.02880 | -1.19870 | 0.18760 |
| 1.1 | 0.14554 | -1.51040 | -1.09398 | -1.15699 | -1.33833 | 0.14554 |
| 1.3 | 0.09960 | -1.67746 | -1.20385 | -1.36381 | -1.56622 | 0.09960 |
| 1.5 | 0.08674 | -1.82056 | -1.29341 | -1.52446 | -1.74584 | 0.08674 |
| 1.8 | 0.10332 | -2.00288 | -1.40125 | -1.70931 | -1.95592 | 0.10332 |
| 2.0 | 0.12871 | -2.10824 | -1.46032 | -1.80690 | -2.06852 | 0.12871 |
| 2.2 | 0.09451 | -2.20355 | -1.51169 | -1.95636 | -2.23179 | 0.09451 |
| 2.5 | 0.07145 | -2.33138 | -1.57752 | -2.13989 | -2.43408 | 0.07145 |
| 3.0 | 0.07980 | -2.51371 | -1.66531 | -2.37155 | -2.69279 | 0.07980 |
| 3.3 | 0.07028 | -2.60902 | -1.70840 | -2.51153 | -2.84695 | 0.07028 |
| 3.7 | 0.07725 | -2.72343 | -1.75760 | -2.66549 | -3.01788 | 0.07725 |
| 4.0 | 0.09270 | -2.80139 | -1.78959 | -2.76230 | -3.12618 | 0.09270 |
| 4.1 | 0.08361 | -2.82608 | -1.79946 | -2.80737 | -3.17487 | 0.08361 |

**The missing term.** The Hardy–Littlewood pieces alone give a negative "variance" ($-1.20$ at $\delta = 1$ against $0.188$). The background is forced in part by positivity: with the lines alone, $g(y) \sim y\ln y$, while Cauchy–Schwarz demands $\lvert g(y)\rvert \le \sqrt y\,g(1)$; so the smooth part of $g''$ must be $-1/y$ plus terms decaying faster than $y^{-3/2}$, which is the kernel term $1/n$: per unit of $n$, the lines $m = kn$ carry $-\Lambda(k)$ at spacing $n$ and are neutralised by the density $+1/n$ (**proved** as a constraint, given a finite $c_1$; it does not say where the neutralising mass comes from in terms of pairs). The term $1/m$ is the mirror image of $1/n$ under $n \leftrightarrow m$ (it neutralises the lines $n = km$ in the region $n > m$) and would follow if the smooth kernel were one rational function on both sides of the diagonal (**heuristic**, not derived). A relative correction $1/n$ to the density of pairs near $(n, m)$ is below what a pair asymptotic states; in the picture of section 2 it is the total of all rational lines $am = bn$ with $ab \gtrsim n$, whose windows in $j$ overlap before their sums reach the limit $0$.

So the two layers are one object on the singular set (diagonal, the lines $m = kn$, the anti-diagonal), and the zeros still supply the smooth neutralising background, which is the pole of $\zeta$.

## 4. Registered tests

**(B) Sum rule, R1 and R2 (passed).** $B_k(J) = \sum_{j \le J}(1 - j/J)\mathfrak S_k(j) - J/2$ at $J = 10^6$:

| $k$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $B_k(10^6)$ | -0.34659 | -0.54934 | -0.34659 | -0.80473 | 0.00004 | -0.97302 | -0.34659 | -0.54934 | 0.00000 | 0.00004 | 0.00007 |
| $-\Lambda(k)/2$ | -0.34657 | -0.54931 | -0.34657 | -0.80472 | 0 | -0.97296 | -0.34657 | -0.54931 | 0 | 0 | 0 |

Largest deviation $6.5\cdot10^{-5}$ against the band $0.02$. For $k = 1$, $B_1(J) + \tfrac12\ln J = -0.70662, -0.70752, -0.70753$ at $J = 10^4, 10^5, 10^6$ (flat, as it must be). The check, with $\nu_p$ counted by enumeration, gives at $J = 2\cdot10^4$ deviations at most $5.5\cdot10^{-4}$ and agrees with the closed form of $\mathfrak S_3(j)$ to $8\cdot10^{-10}$ for all $j \le 2\cdot10^4$.

**(B′) Line mass on the primes, R3 and R4 (passed).** $n \in (10^6, 2\cdot10^7]$, $J = 64$, $L_k$ the covariance of $\Lambda(n)$ and $W_n = \sum_{\lvert j\rvert \le J}(1 - \lvert j\rvert/J)\Lambda(kn+j)$, $P_k(64)$ the exact finite-$J$ singular-series value:

| $k$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| $L_k$ | -0.6958 | -1.0763 | -0.6941 | -1.6174 | -0.0685 | -2.0506 | -0.6996 | -1.0774 |
| SE | 0.0174 | 0.0157 | 0.0124 | 0.0120 | 0.0224 | 0.0140 | 0.0108 | 0.0191 |
| $P_k(64)$ | -0.7061 | -1.0837 | -0.7061 | -1.6149 | -0.0700 | -2.0556 | -0.7061 | -1.0837 |
| $(L_k - P_k)/\mathrm{SE}$ | 0.59 | 0.47 | 0.96 | -0.21 | 0.07 | 0.36 | 0.60 | 0.33 |
| $-\Lambda(k)$ | -0.6931 | -1.0986 | -0.6931 | -1.6094 | 0 | -1.9459 | -0.6931 | -1.0986 |

All eight within one SE of the prediction (the $z$ values are small as a set, root mean square $0.5$; the block SE may be generous, and $k = 2, 4, 8$ share primes). The lines stand at $40$ to $146$ SE; $k = 6$ shows only its finite-$J$ value $-0.07$. The check reproduces $L_3 = -1.07632$ and $L_6 = -0.06852$ with a plain sieve and a direct convolution.

**(C) Covariance of the $\psi$-error, R5 to R8 (passed).** Primes to $10^9$, 89,480 grid points, $x \in [10^4, 10^9/13]$:

| $k$ | $c_k$ measured | infinite mean | window (zeros) | measured − window |
|---|---|---|---|---|
| 1 | 0.046761 | 0.046191 | 0.046708 | +0.000053 |
| 1.5 | 0.006059 | 0.005359 | 0.006037 | +0.000022 |
| 2 | -0.017486 | -0.017332 | -0.017497 | +0.000011 |
| 2.5 | 0.010250 | 0.009978 | 0.010219 | +0.000030 |
| 3 | -0.022034 | -0.020971 | -0.022068 | +0.000033 |
| 3.5 | 0.007595 | 0.007816 | 0.007592 | +0.000003 |
| 4 | -0.002096 | -0.002111 | -0.002106 | +0.000010 |
| 5 | -0.021020 | -0.020940 | -0.021034 | +0.000014 |
| 6 | 0.013365 | 0.013430 | 0.013343 | +0.000022 |
| 7 | -0.019799 | -0.020409 | -0.019813 | +0.000014 |
| 8 | -0.001669 | -0.002054 | -0.001671 | +0.000001 |
| 9 | 0.001451 | 0.001317 | 0.001455 | -0.000004 |
| 10 | 0.007305 | 0.007777 | 0.007270 | +0.000035 |
| 11 | -0.016690 | -0.016532 | -0.016713 | +0.000023 |
| 12 | -0.001344 | -0.002086 | -0.001353 | +0.000009 |
| 13 | -0.012796 | -0.011927 | -0.012779 | -0.000017 |

R5: largest $\lvert c_k - c_k^{\infty}\rvert = 0.00106$ ($k = 3$) against $0.002$. R6: largest $\lvert c_k - c_k^{\mathrm{win}}\rvert = 5.3\cdot10^{-5}$ ($k = 1$; the neglected $(\ln 2\pi)^2/x$ term alone is $3.8\cdot10^{-5}$ there) against $5\cdot10^{-4}$. The same comparison on the check's own sieve and window $x \le 10^8/13$: $6.5\cdot10^{-5}$.

| $k$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $A_k$ measured | 0.3457 | 0.3697 | 0.1712 | 0.3221 | 0.0018 | 0.2757 | 0.0865 | 0.1209 | 0.0029 | 0.2201 | -0.0088 |
| $\Lambda(k)/k$ | 0.3466 | 0.3662 | 0.1733 | 0.3219 | 0 | 0.2780 | 0.0866 | 0.1221 | 0 | 0.2180 | 0 |

R7: largest deviation $0.0088$ ($k = 12$) against $0.02$; the three composites $6, 10, 12$ are at $0.002, 0.003, -0.009$, the smallest prime-power value is $0.0865$. R8: the half-step controls $A'_{1.5}, A'_{2.5}, A'_{3.5} = -0.0014, -0.0029, -0.0010$ against $0.01$. By the identity of section 1 this is the information of $\mathfrak D(\delta)$ (fact 2071) in another form, as the registration says; it is not an independent confirmation of a new number.

## 5. Registration slips

- The registered prediction $c_1 = 0.046129$ used $T(1)$ truncated at 4000 terms; the exact value is $2 + \gamma - \ln 4\pi = 0.046191$. The scripts use the closed form $T(y) = -\tfrac12\ln(1 - y^{-2}) - y\,\mathrm{artanh}(1/y) + 1$. No rule changes outcome ($\lvert c_1 - c_1^\infty\rvert = 0.00057$ with the exact value, $0.00063$ with the registered one).
- The registration says 89,500 grid points; the grid has 89,480.

## 6. Prior art (abstract level; four web searches on 22 Dec 2026, no paper read in full)

- Classical: the corners themselves are Weil's explicit formula (fact 2050); twin Hardy–Littlewood gives the variance $H\ln(x/H)$ with the constant $1 - \gamma - \ln 2\pi$ for $H \le x^{1-\epsilon}$ (Goldston–Montgomery; Montgomery–Soundararajan 2004, sums of the singular series with lower-order terms; Kuperberg–Rodgers–Roditty-Gershon 2020 and Kuperberg 2022 for refinements); Hardy–Littlewood implies the pair correlation of the zeros with its arithmetic lower-order terms (Bogomolny–Keating 1996; only citations of it were seen, not the abstract); the tail of the singular series for prime pairs and Goldbach (Goldston–Hunts–Ngo 2014). The Ramanujan-sum form of the singular series for two linear forms is standard.
- Not found: the sum rule $\sum_j(\mathfrak S_k(j) - 1) = -\Lambda(k)$ for the forms $(n, kn+j)$, its reading as the line $m = kn$ of the covariance kernel, and the decomposition of $K$ into twin, Goldbach, affine and background parts. Given how short the computation is, it is likely to be known to people who work with Bogomolny–Keating's method (their off-diagonal terms use the same series); a search of the full texts (Bogomolny–Keating 1996, Conrey–Snaith ratios papers, Chan, Languasco–Perelli–Zaccagnini, Fiorilli) has not been done. Until then: "ours, prior art not excluded".

## 7. Open

1. The background $1/n + 1/m$ from the primes' side: a pair statement at relative precision $1/n$, or the aggregate of the unresolved rational lines $am = bn$. A direct test: the line-mass estimator of (B′) with $J$ of order $n$.
2. The sum rule for $am - bn = j$ (zero unless $ab$ is a prime power) by brute force.
3. Characters: with $\chi$ the same computation should give the lines $-\Lambda(k)\operatorname{Re}\chi(k)$ of fact 2072.
