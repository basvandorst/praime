# The variance of primes in $(x, (1+\delta)x]$ on the primes themselves: the zero law $\mathfrak D(\delta)$ and its corners at $p^k - 1$ (round 196, 22 Dec 2026)

Registration: [round196.txt](../../../data/study/preregister/round196.txt) (committed before any computation). Code: [r196.py](../r196.py), results [r196.json](../r196.json) and [r196_win2e7.json](../r196_win2e7.json); independent check [r196_check.py](../r196_check.py), output [r196_check_output.txt](../r196_check_output.txt) (0 of 38 checks failed). Every number below is printed by one of the two scripts.

Status: **passed** (all pre-registered rules R1, R2, R3 and the control; see section 5). Labels per step: proved / computed / empirical.

## 1. The hypothesis (H-A)

Fact 2050 ([D_delta_proof.md](D_delta_proof.md)): with $\Delta(x) = \psi((1+\delta)x) - \psi(x) - \delta x$ and $R(X,\delta) = \frac{2}{\delta X^2}\int_1^X \Delta(x)^2\,dx$, under RH the mean of $R(X,\delta)$ over $\ln X$ exists, and with simple zeros it equals

$$\mathfrak D(\delta) = \ln\frac1\delta - \gamma - \ln 2\pi + 2\ln(1+\delta) + \frac{2+\delta}{\delta}\ln\Bigl(1+\frac\delta2\Bigr) - \frac2\delta\sum_{n \le 1+\delta}\Lambda(n)\Bigl(\frac{1+\delta}{n} - 1\Bigr).$$

The prime-power sum gives $\mathfrak D$ a corner at every $\delta = p^k - 1$: the slope jumps by $-2\Lambda(n)/(n(n-1))$ at $\delta = n - 1$ ($-0.6931$ at $\delta = 1$, $-0.3662$ at $2$, $-0.1155$ at $3$, $-0.1609$ at $4$). The sieve law of rounds 189–195 (Montgomery–Soundararajan for $H \ll x$), extrapolated to $H = \delta x$, is the smooth function $S(\delta) = \ln\frac1\delta + 1 - \gamma - \ln 2\pi$; it agrees with $\mathfrak D$ as $\delta \to 0$, differs by $0.215$ at $\delta = 0.1$ and is negative for $\delta \ge 0.25$. Fact 2050 had been checked against 40,000 zeros only. H-A: the primes follow $\mathfrak D$, corners included, and not $S$.

## 2. The estimator (proved: same limit as the theorem)

$\psi$ (prime powers included) is computed exactly at the grid points $y_i = \ln 10 + ih$, $h = 10^{-5}$, up to $1.03\cdot 10^{10}$ (2,075,283 points), by one segmented sieve pass ($\pi(10^9) = 50{,}847{,}534$, $\pi(2\cdot10^9) = 98{,}222{,}287$, $\pi(10^{10}) = 455{,}052{,}511$ reproduced; 10,212 prime powers $p^k$, $k \ge 2$, added separately; 64 s). Each $\delta$ is realised as $\delta_k = e^{kh} - 1$ with $k = \mathrm{round}(\ln(1+\delta)/h)$, so that $(1+\delta_k)x_i = x_{i+k}$ is again a grid point and $\Delta_i = \psi_{i+k} - \psi_i - \delta_k x_i$ is exact; all formulas use $\delta_k$ ($|\delta_k - \delta| \le 5\cdot10^{-6}(1+\delta)$).

Primary statistic: the Hann-weighted mean over $y = \ln x \in [\ln 10^3, \ln 2\cdot10^9]$ ($L = 14.5087$, 1,450,865 points)

$$A(\delta) = \frac{\sum_i w_i\,\Delta_i^2/(\delta x_i)}{\sum_i w_i}, \qquad w_i = 1 - \cos\frac{2\pi(y_i - y_0)}{L}.$$

*Why this has the limit of the theorem (proved).* In [D_delta_proof.md](D_delta_proof.md), Theorem A, $R(e^U,\delta) = \frac2\delta\int_0^U V(y)e^{-2(U-y)}dy$ with $V(y) = \Delta(e^y)^2e^{-y}$, and Lemma 4 shows that the mean over $\ln X$ of $R$ equals $M_V/\delta$, where $M_V$ is the uniform (Weyl) mean of $V$. So $A(\delta)$, a weighted mean of $V/\delta$, has the same limit as the double mean, and any bounded Riemann-integrable weight gives the same limit (echo_law.md, Theorem 1(a)). The exact finite-window identity (Lemma 2(c) of the proof, with simple zeros) is

$$A(\delta) = \mathfrak D(\delta) + W(\delta) + (\text{grid and } x^{-5/2}\text{ terms}),\qquad W(\delta) = \frac1\delta\sum_{\lambda \ne \lambda'} c_\delta(\lambda)\overline{c_\delta(\lambda')}\,K(\lambda - \lambda'),$$

$c_\delta(\lambda) = ((1+\delta)^{1/2 + i\lambda} - 1)/(\tfrac12 + i\lambda)$ over both signs of the ordinates, and $K(\theta) = \int w(y)e^{i\theta y}dy = e^{i\theta y_c}\,\frac{\sin z}{z}\,\frac{\pi^2}{\pi^2 - z^2}$, $z = \theta L/2$ (checked against quadrature to $10^{-8}$ in the script). $W$ is the **window term**: the part of the finite average that the limit removes. It is computed from the 40,000 zeros (pairs with $|\lambda - \lambda'| < 60$, both signs; band 30 changes it by at most $1.5\cdot10^{-7}$, zeros to height 1000 only by at most $7.0\cdot10^{-4}$).

Secondary statistics (reported): the double mean of the theorem itself ($R(X)$ by the Riemann sum $\sum_{x_j \le X}\Delta_j^2 x_j h$, then the same Hann mean over $\ln X$); the octave spread (flat means of $V_i/\delta$ over the 20 octaves $[10^3 2^j, 10^3 2^{j+1})$, SE $= \mathrm{sd}/\sqrt{20}$; conservative, a Weyl mean has no independent samples); the subgrid $h = 2\cdot10^{-5}$ (grid error).

## 3. Results: the law (computed)

Grid: $\delta = 0.05, 0.10, \ldots, 4.00$ (80 values) and fine grids of step $0.005$ on $[n-1-0.1, n-1+0.1]$ for $n = 2,3,4,5$ and around the null point $\delta = 1.5$ (285 rows in all).

| $\delta$ | $A$ (primes) | SE (octaves) | $\mathfrak D$ | $A - \mathfrak D$ | $W$ (zeros) | $A - \mathfrak D - W$ | $S$ (sieve) | $A - S$ |
|---|---|---|---|---|---|---|---|---|
| 0.05 | 1.68951 | 0.0694 | 1.69062 | $-0.00111$ | $-0.00108$ | $-0.00003$ | $+1.5806$ | $+0.1089$ |
| 0.10 | 1.10238 | 0.0606 | 1.10271 | $-0.00033$ | $-0.00031$ | $-0.00003$ | $+0.8875$ | $+0.2149$ |
| 0.20 | 0.60692 | 0.0178 | 0.60741 | $-0.00049$ | $-0.00046$ | $-0.00003$ | $+0.1944$ | $+0.4126$ |
| 0.30 | 0.38521 | 0.0104 | 0.38513 | $+0.00008$ | $+0.00010$ | $-0.00001$ | $-0.2111$ | $+0.5963$ |
| 0.50 | 0.20467 | 0.0098 | 0.20470 | $-0.00003$ | $-0.00003$ | $-0.00000$ | $-0.7220$ | $+0.9266$ |
| 0.75 | 0.15941 | 0.0060 | 0.15948 | $-0.00007$ | $-0.00006$ | $-0.00001$ | $-1.1274$ | $+1.2868$ |
| 1.00 | 0.18755 | 0.0072 | 0.18759 | $-0.00004$ | $-0.00003$ | $-0.00001$ | $-1.4151$ | $+1.6027$ |
| 1.50 | 0.08685 | 0.0036 | 0.08674 | $+0.00011$ | $+0.00010$ | $+0.00000$ | $-1.8206$ | $+1.9074$ |
| 2.00 | 0.12873 | 0.0054 | 0.12870 | $+0.00003$ | $+0.00003$ | $-0.00000$ | $-2.1082$ | $+2.2370$ |
| 2.50 | 0.07149 | 0.0029 | 0.07145 | $+0.00005$ | $+0.00005$ | $-0.00000$ | $-2.3314$ | $+2.4029$ |
| 3.00 | 0.07988 | 0.0036 | 0.07980 | $+0.00008$ | $+0.00008$ | $+0.00000$ | $-2.5137$ | $+2.5936$ |
| 3.50 | 0.07152 | 0.0020 | 0.07145 | $+0.00006$ | $+0.00007$ | $-0.00000$ | $-2.6679$ | $+2.7394$ |
| 4.00 | 0.09272 | 0.0027 | 0.09270 | $+0.00002$ | $+0.00003$ | $-0.00000$ | $-2.8014$ | $+2.8941$ |

(The $\delta$ column shows the nominal value; the realised $\delta_k$ is in the json.) Over all 285 rows $\max|A - \mathfrak D| = 1.1\cdot10^{-3}$ (at $\delta = 0.05$; the only rows above $4\cdot10^{-4}$ are $0.05$ and $0.20$), mean of $A - \mathfrak D$ over the coarse grid $-1.7\cdot10^{-6}$; on the fine grids $\max|A - \mathfrak D| = 1.4\cdot10^{-4}$. After the window term, $\max|A - \mathfrak D - W| = 3.6\cdot10^{-5}$ over the 80 coarse $\delta$: the residual is the size of the grid error ($\max|A_{h=2\cdot10^{-5}} - A| = 1.1\cdot10^{-4}$) and of the truncation of $W$. The double mean of the theorem agrees with $A$ to $6.1\cdot10^{-4}$ and with $\mathfrak D$ to $5.0\cdot10^{-4}$ (its window term differs slightly, as the exponential memory of $R$ shifts the effective weight). $R(X,\delta)$ itself ranges over $0.69$–$1.75$ ($\delta = 0.1$), $0.130$–$0.289$ ($0.5$), $0.118$–$0.270$ ($1$) inside the window, and the 20 octave means at $\delta = 0.1$ run from $0.58$ to $1.52$: the variance is far from constant in $x$ (it is an almost periodic function of $\ln x$), only its $\ln x$-mean is $\mathfrak D$.

The sign of the deviation $A - \mathfrak D$ is the sign of $W$ in every row of the table, and $|A - \mathfrak D - W| \le 4\cdot10^{-5}$: on this window the primes are the 40,000 zeros to five decimals, for every $\delta$ from $0.05$ to $4$.

## 4. Results: the corners (computed)

Second differences $SD(\delta_0) = A(\delta_0 + 0.1) - 2A(\delta_0) + A(\delta_0 - 0.1)$ on the fine grids, against the same second difference of $\mathfrak D$ and of $\mathfrak D$ with the corner removed (the prime-power term of $n = \delta_0 + 1$ continued smoothly to the right); predicted corner content $-0.1\cdot 2\Lambda(n)/(n(n-1))$. Also the slope jump from straight-line fits on $[\delta_0 - 0.1, \delta_0 - 0.005]$ and $[\delta_0 + 0.005, \delta_0 + 0.1]$ (20 points each), for $A$ and for $\mathfrak D$ (the fit under-reads the true jump because $\mathfrak D$ is curved; the two fits are directly comparable).

| $\delta_0$ | $n$ | $SD_A$ (primes) | $SD_{\mathfrak D}$ | $SD_{\mathfrak D}$ without corner | $SD_A - SD_{\mathfrak D}$ | fit jump $A$ | fit jump $\mathfrak D$ | true jump of $\mathfrak D$ |
|---|---|---|---|---|---|---|---|---|
| 1.0 | 2 | $-0.05820$ | $-0.05841$ | $+0.00459$ | $+2.1\cdot10^{-4}$ | $-0.5765$ | $-0.5784$ | $-0.6931$ |
| 2.0 | 3 | $-0.03302$ | $-0.03314$ | $-0.00000$ | $+1.2\cdot10^{-4}$ | $-0.3288$ | $-0.3296$ | $-0.3662$ |
| 3.0 | 4 | $-0.01000$ | $-0.00991$ | $-0.00032$ | $-8.6\cdot10^{-5}$ | $-0.0989$ | $-0.0983$ | $-0.1155$ |
| 4.0 | 5 | $-0.01502$ | $-0.01502$ | $-0.00032$ | $+1.3\cdot10^{-6}$ | $-0.1495$ | $-0.1497$ | $-0.1609$ |
| 1.5 | – | $+0.00487$ | $+0.00503$ | $+0.00090$ | $-1.5\cdot10^{-4}$ | $+0.0518$ | $+0.0527$ | $0$ |

The primes reproduce the corner content to $2\cdot10^{-4}$ in the second difference at all four prime powers, including the two small ones ($n = 4$: $-0.0097$; $n = 5$: $-0.0147$), and show no corner at the null point. The corner at $\delta = 1$ is the prime $2$ entering the interval $(x, 2x]$ at its far end: $\mathfrak D$ has a local maximum there ($\mathfrak D'(1^-) = 0.189$, $\mathfrak D'(1^+) = -0.504$), and so does $A$.

## 5. The pre-registered rules

| rule | statement | result |
|---|---|---|
| R1 | $\lvert A - \mathfrak D\rvert \le 0.012 + 0.015\,\mathfrak D$ on all 285 rows | **pass**: worst row $\delta = 0.05$, $\lvert A - \mathfrak D\rvert = 0.00111$ (tol $0.0374$) |
| R2 | $\lvert A - \mathfrak D - W\rvert \le 2\cdot10^{-3}$ on the 80 coarse rows | **pass**: max $3.6\cdot10^{-5}$ |
| R3 | corners: $\lvert SD_A - SD_{\mathfrak D}\rvert \le 0.01$ at $\delta_0 = 1, 2, 3, 4, 1.5$; corner seen at $1, 2$ ($\lvert SD_A - SD_{\text{nocorner}}\rvert > 0.02$: $0.0628$, $0.0330$); sign at $3, 4$ ($-0.0097$, $-0.0147$) | **pass** (max deviation $2.1\cdot10^{-4}$) |
| control | $\lvert A - S\rvert > 3\,\mathrm{SE}$ and $> 5\,\mathrm{tol}$ at $\delta = 0.1, 0.5, 1$ | **pass**: $0.2149 > 0.1818, 0.1427$; $0.9266 > 0.0295, 0.0754$; $1.6027 > 0.0216, 0.0741$ |

The weakest margin is the control at $\delta = 0.1$ against the octave SE ($3.5\,\mathrm{SE}$): the octave spread there ($0.58$–$1.52$) is the almost periodic swing of $R$ itself, not an error of the mean, as the window term explains the mean to $3\cdot10^{-5}$. At $\delta = 0.5$ and $1$ the sieve law is off by $31$ and $74$ SE, and has the wrong sign.

**Independent check** ([r196_check.py](../r196_check.py)): primes from `sympy.primerange` to $10^8$ and the identical estimator in the window $[10^3, 2\cdot10^7]$ agree with r196.py (own sieve, `R196_WINDOW=1e3,2e7`) to $10^{-6}$ at $\delta = 0.1, 0.5, 1, 1.5, 2, 3$ ($A = 1.097423, 0.204743, 0.186953, 0.086548, 0.128383, 0.079863$; in this shorter window, $L = 9.90$, the deviations from $\mathfrak D$ are up to $5.3\cdot10^{-3}$, the larger window term); $\mathfrak D$ recomputed with mpmath and `factorint` agrees with the json to $6\cdot10^{-16}$ on all rows, $\mathfrak D(1) = \ln(27/4\pi) - \gamma$ to $10^{-25}$, the four slope jumps to $10^{-4}$ by numerical differentiation; $\mathfrak D$ from the 40,000 zeros (diagonal sum plus the smooth tail $\frac{2+\delta}{2\pi}\frac{\ln(T/2\pi)+1}{T}$) agrees with the closed form to $10^{-7}$ at $\delta = 0.1, 0.5, 1.5, 2.5, 3.5$ and shows the known Landau resonance $-1.3\cdot10^{-5}$, $-1.1\cdot10^{-5}$, $-4.4\cdot10^{-6}$ at $\delta = 1, 2, 3$ (C9 of the proof note).

## 6. What was changed during the run (self-improve)

The first pass did not miss; four technical changes, none to the hypothesis or the rules: (i) the fine grid around $\delta = 4$ reaches $4.1$, which needs $\psi$ to $1.02\cdot10^{10}$; the sieve was extended from $10^{10}$ to $1.03\cdot10^{10}$; (ii) the predicted jump at the null point $1.5$ was computed with `round(2.5) = 2` and printed $-0.693$; corrected to $0$ (reporting only, the rule used $SD_{\mathfrak D}$, which was right); (iii) `np.trapz` → `np.trapezoid` (numpy 2); (iv) the interpreter needs more than the 1 GB address-space cap to start on a second launch in one shell; the runs used separate shells and the 1.5 GB cap of CLAUDE.md. Scratch: `psi_grid.npy` (17 MB) deleted after the check.

## 7. Prior art (30-minute search, 22 Dec 2026)

- Saffari and Vaughan, *On the fractional parts of $x/n$ and related sequences II*, Ann. Inst. Fourier 27 (1977) 1–30: the mean-square bound for $\psi(x + \delta x) - \psi(x) - \delta x$ (under RH, $\ll \delta X^3\ln^2(2/\delta)$ over $[X, 2X]$), used by Goldston–Montgomery; the paper's text could not be fetched (numdam connection reset), so the exact theorem number is not quoted. No exact mean for fixed $\delta$ is attributed to it anywhere we looked.
- Goldston and Montgomery 1987 (*Pair correlation of zeros and primes in short intervals*): $\int_1^X(\psi(x + \delta x) - \psi(x) - \delta x)^2dx \sim \tfrac12\delta X^2\ln(1/\delta)$ uniformly for $X^{-1+\varepsilon} \le \delta \le X^{-\varepsilon}$, equivalent to pair correlation under RH; fixed $\delta$ is outside their range.
- Chan, *More precise pair correlation of zeros and primes in short intervals* (J. London Math. Soc. 2004, arXiv math/0206292): the second term $B = -\gamma - \ln 2\pi$ in the same range ($\tfrac12\delta X^2\ln(1/\delta) + C\delta X^2 + O(\delta X^2/\ln(1/\delta))$), our $S(\delta)$ to this order.
- Montgomery and Soundararajan (*Beyond pair correlation*, arXiv math/0003234; *Primes in short intervals* 2004): the sieve-side constant $1 - \gamma - \ln 2\pi$ for $H \ll x$.
- Languasco, Perelli and Zaccagnini (J. Math. Anal. Appl. 394 (2012); arXiv 1212.5704; Zaccagnini's survey arXiv 1603.02952): explicit quantitative relations between the Selberg integral and pair correlation under RH, again for $H = o(x)$.
- Brent, Platt and Trudgian, *The mean square of the error term in the prime number theorem* (J. Number Theory 238 (2022), arXiv 2008.06140): $\int_X^{2X}(\psi(x) - x)^2dx/X^2$ under RH, with the result that its limit does not exist; the case $\delta \to \infty$ of our setting, in the $X$-mean rather than the $\ln X$-mean.

Not found in any of these: the $\ln X$-mean of $R(X, \delta)$ for fixed $\delta$ as a closed form, its corners at $\delta = p^k - 1$, or a check of either on prime data. The nearest statements are the proof note's own references (de la Bretèche–Fiorilli 2021, Lemma 2.2, to $O(\delta)$; Bui–Keating–Smith 2016). This round adds the check on the primes.

## 8. What this does and does not show

- Empirical, on $x \le 2\cdot10^9$: the variance of $\psi$ over $(x, (1+\delta)x]$, averaged over $\ln x$, is the zero formula $\mathfrak D(\delta)$ with its prime-power corners, to $3.6\cdot10^{-5}$ once the finite window is accounted for by the zeros; the sieve extrapolation $S(\delta)$ fails from $\delta = 0.05$ on and is negative for $\delta \ge 0.25$, where the primes give $0.07$–$0.39$.
- The test is of the limit statement through a finite window of length $14.5$ in $\ln x$. Its window term is not noise: it is the off-diagonal zero sum, and the data match it. Nothing here tests RH or the simplicity of zeros beyond the 40,000 used; a multiple zero at height $\lambda_0$ would raise the mean by at least $\frac2\delta m_0(m_0 - 1)(\sqrt{1+\delta} - 1)^2/(\tfrac14 + \lambda_0^2)$ (proof note C1), which for $\lambda_0 > 33{,}190$ is below $10^{-9}$ at $\delta = 1$ and invisible at this precision.
- The octave SE overstates the uncertainty of a Weyl mean by two orders of magnitude; for future rounds the window term from the zeros is the right error model for any $\ln x$-average of a zero-sum statistic.
