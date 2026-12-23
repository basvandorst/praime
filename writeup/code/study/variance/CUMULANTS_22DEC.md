# Third and fourth cumulants of the prime error in ln-mean (round 216)

> **In short:** The second moment of the prime error has a closed form (fact 2050). Here the next two cumulants, for $E(x) = (\psi(x) - x)/\sqrt x$ and for the interval statistic $Y_\delta(x) = (\psi((1+\delta)x) - \psi(x) - \delta x)/\sqrt x$. (1) Under RH and linear independence of the ordinates the limiting law is symmetric and its excess kurtosis is $K = -3\sum_\rho |w_\rho|^4/(\sum_\rho |w_\rho|^2)^2 < 0$. (2) Both sums have closed forms: $\sum_\rho 1/|\rho|^4 = 2(c_1 + \sigma_2) = 7.420127\cdot10^{-5}$, so $K_E = -0.104330$; for the interval, $K(\delta)$ from one function $\Phi$ with prime-power terms. (3) On the primes to $3\cdot10^{10}$ the measured third and fourth cumulants over $[10^6, 10^{10}]$ equal the values computed from 40,000 zeros inside the registered tolerance (15 of 15), and lie inside the random-phase sampling distribution (10 of 10).

Pre-registration: [round216.txt](../../../data/study/preregister/round216.txt) (committed before any estimate on the primes). Code: [r216.py](../r216.py), independent check [r216_check.py](../r216_check.py) (52 checks, output in [r216_check_output.txt](../../../data/study/r216_check_output.txt)). Data: [r216_theory.json](../../../data/study/r216_theory.json), [r216_zero.json](../../../data/study/r216_zero.json), [r216_primes.json](../../../data/study/r216_primes.json).

## 1. Setting and conventions

$\rho = \tfrac12 + i\gamma$ (RH). "All" means both signs of $\gamma$, "pos" means $\gamma > 0$. $\gamma_E = 0.5772156649$ is Euler's constant; $\gamma_1 = -0.0728158455$ is the first Stieltjes constant, $\zeta(s) = 1/(s-1) + \gamma_E - \gamma_1(s-1) + \dots$

$$E(x) = -\sum_{\rho} \frac{x^{i\gamma}}{\rho} - \frac{\ln 2\pi}{\sqrt x} - \frac{\ln(1 - x^{-2})}{2\sqrt x}, \qquad Y_\delta(x) = \sqrt{1+\delta}\,E((1+\delta)x) - E(x) = -\sum_\rho x^{i\gamma} w_\rho, \quad w_\rho = \frac{(1+\delta)^\rho - 1}{\rho}.$$

For $E$ put $w_\rho = 1/\rho$. The ln-mean of $Y^2$ is $\sum_{\rm all}|w_\rho|^2$ (simple zeros): $c_1 = 2 + \gamma_E - \ln 4\pi = 0.0461914179$ for $E$ and $\delta\,\mathfrak D(\delta)$ for $Y_\delta$ (fact 2050, [D_delta_proof.md](D_delta_proof.md)).

## 2. The limit law under LI (proved, elementary; the model is classical)

Assume the positive ordinates are linearly independent over $\mathbb Q$ (LI). By Kronecker–Weyl the phases $\gamma \ln x$ are jointly equidistributed, so the ln-distribution of $Y$ is that of

$$X = \sum_{\gamma > 0} 2|w_\gamma| \cos(\theta_\gamma), \qquad \theta_\gamma \text{ independent, uniform}$$

(literature: Wintner 1935; Rubinstein–Sarnak 1994 for the general frame; characteristic function $\prod_{\gamma>0} J_0(2\xi|w_\gamma|)$).

- **Symmetry (proved).** Each term is symmetric ($\theta \to \theta + \pi$) and the terms are independent, so all odd cumulants vanish: skewness $0$.
- **Fourth cumulant (proved).** $a\cos\theta$ has $\kappa_2 = a^2/2$ and $\kappa_4 = \tfrac38a^4 - 3(a^2/2)^2 = -\tfrac38a^4$. Cumulants add over independent terms, with $a = 2|w_\gamma|$:

$$\kappa_2 = 2\sum_{\rm pos}|w|^2 = \sum_{\rm all}|w|^2, \qquad \kappa_4 = -6\sum_{\rm pos}|w|^4 = -3\sum_{\rm all}|w|^4,$$

$$K = \frac{\kappa_4}{\kappa_2^2} = -\frac32\,\frac{\sum_{\rm pos}|w|^4}{(\sum_{\rm pos}|w|^2)^2} = -3\,\frac{\sum_{\rm all}|w|^4}{(\sum_{\rm all}|w|^2)^2} < 0 .$$

The law is platykurtic: flatter than a Gaussian, because every term is bounded. Checked (computed): a Monte Carlo of $X$ with 2,000 zeros and $2\cdot10^5$ draws gives kurtosis $-0.1077$ against the formula's $-0.1084$ for 2,000 zeros, skewness $-0.002$.

- **Without LI (heuristic).** With generic ordinates the ln-mean of $Y^3$ is $-\sum w_1w_2w_3$ over triples with $\gamma_1 + \gamma_2 + \gamma_3 = 0$. Over a finite ln-range $L$ the triples with $|\gamma_1 + \gamma_2 + \gamma_3| \lesssim 1/L$ survive, so the measured skewness is not zero. Its value for a given window is computed directly from the zeros on the grid (section 5).

## 3. Closed form for $E$ (proved under RH)

Classical inputs (literature): $\sum_{\rm all} 1/\rho = 1 + \tfrac12\gamma_E - \tfrac12\ln 4\pi$ and $\sigma_2 = \sum_{\rm all} 1/\rho^2 = 1 + \gamma_E^2 + 2\gamma_1 - \pi^2/8 = -0.0461543173$ (from $(\ln\xi)''(0)$). Under RH $|\rho|^2 = \rho(1-\rho)$ and $1/(\rho(1-\rho)) = 1/\rho + 1/(1-\rho)$, so

$$\sum_{\rm all}\frac1{|\rho|^4} = \sum\Bigl(\frac1\rho + \frac1{1-\rho}\Bigr)^2 = 2\sigma_2 + 2\sum\frac1{\rho(1-\rho)} = 2(\sigma_2 + c_1),$$

$$\boxed{\ \sum_{\rm all}\frac1{|\rho|^4} = 6 + 2\gamma_E + 2\gamma_E^2 + 4\gamma_1 - \frac{\pi^2}4 - 2\ln 4\pi = 7.420127288\cdot10^{-5}\ }$$

The two parts nearly cancel ($c_1 = 0.0461914$, $\sigma_2 = -0.0461543$). Computed: the first 40,000 zeros give $7.420127285\cdot10^{-5}$, gap $2.6\cdot10^{-14}$, equal to the tail estimate. Hence

$$\kappa_4(E) = -2.226038\cdot10^{-4}, \qquad K_E = -\frac{3\cdot 2(\sigma_2 + c_1)}{c_1^2} = -0.104330 .$$

The first pair of zeros ($\gamma = \pm14.1347$) gives $2/(\tfrac14 + \gamma^2)^2 = 4.998\cdot10^{-5}$, 67 % of the sum: the kurtosis is mostly the footprint of the first zero.

## 4. Closed form for the interval statistic (proved; RH only to read the sum as $\sum|w|^4$)

Under RH $|w_\rho|^2 = H_\delta(\rho) = (y^\rho - 1)(y^{1-\rho} - 1)/(\rho(1-\rho))$, $y = 1 + \delta$. Expanding the square of the numerator and using $\rho \leftrightarrow 1 - \rho$:

$$\sum_{\rm all} |w_\rho|^4 = (y^2 + 4y + 1)\,\Phi(1) - 4(1+y)\,\Phi(y) + 2\,\Phi(y^2), \qquad \Phi(z) = \sum_{\rm all}\frac{z^\rho}{(\rho(1-\rho))^2}.$$

$\Phi$ comes from Perron's formula with the kernel $F(s) = 1/(s(1-s))^2 = 1/s^2 + 1/(s-1)^2 + 2/s - 2/(s-1)$, the Mellin transform of $f(t) = (1+t)\ln t - 2(t-1)$ on $t \ge 1$. $F$ decays like $|s|^{-4}$, so the contour shift converges absolutely. Residues: at $s = 1$ (triple pole) with $-\zeta'/\zeta(s) = 1/(s-1) - \gamma_E + \eta_1(s-1)$, $\eta_1 = \gamma_E^2 + 2\gamma_1$; at $s = 0$ (double pole) with $-\zeta'/\zeta(0) = -\ln 2\pi$ and derivative $\eta_1 - \pi^2/12$; at the trivial zeros. With $L = \ln z$, for $z \ge 1$:

$$\Phi(z) = z\Bigl(\tfrac12L^2 - (2+\gamma_E)L + 3 + 2\gamma_E + \eta_1\Bigr) - (L+2)\ln 2\pi + \eta_1 - \frac{\pi^2}{12} - \sum_{k\ge1}\frac{z^{-2k}}{(2k(2k+1))^2} - \sum_{n\le z}\Lambda(n)\,f(z/n).$$

At $z = 1$ this reduces to $2(c_1 + \sigma_2)$ (using $\sum_k (2k(2k+1))^{-2} = \pi^2/6 - 3 + 2\ln 2$): the two derivations agree. Computed: $\Phi$ against the zeros at 9 values of $z \in [1, 16]$ to $3\cdot10^{-14}$; $\sum|w|^4$ at 11 values of $\delta$ to $8.5\cdot10^{-13}$, inside the tail bound $(1+\sqrt y)^4\cdot2.6\cdot10^{-14}$; the check script repeats this with mpmath and constants from $\zeta$-derivatives.

$$K(\delta) = -3\,\frac{\sum_{\rm all}|w_\rho(\delta)|^4}{(\delta\,\mathfrak D(\delta))^2}$$

| $\delta$ | $\delta\,\mathfrak D$ | $\sum_{\rm all}\mid w\mid^4$ | $K(\delta)$ closed | $K$ from 40,000 zeros + tail estimate |
|---|---|---|---|---|
| 0.05 | 0.084531 | $9.597223\cdot10^{-5}$ | $-0.04029$ | $-0.04029$ |
| 0.1 | 0.110271 | $4.021349\cdot10^{-4}$ | $-0.09921$ | $-0.09921$ |
| 0.2 | 0.121480 | $1.039496\cdot10^{-3}$ | $-0.21132$ | $-0.21132$ |
| 0.5 | 0.102351 | $3.282578\cdot10^{-4}$ | $-0.09400$ | $-0.09400$ |
| 1 | 0.187597 | $1.972450\cdot10^{-3}$ | $-0.16814$ | $-0.16817$ |
| 2 | 0.257411 | $3.520281\cdot10^{-3}$ | $-0.15938$ | $-0.15941$ |
| 3 | 0.239402 | $1.528885\cdot10^{-3}$ | $-0.08003$ | $-0.08004$ |

(The zero column uses the mean-value estimate $(1+y)(\ln(T/2\pi)+1)/(\pi T)$ for the tail of $\sum|w|^2$; the true tail differs by up to 5 %, which explains the last digits.) More values: $K(0.01) = -0.0051$, $K(0.02) = -0.0123$, $K(0.3) = -0.2205$, $K(0.75) = -0.1150$, $K(1.5) = -0.0654$, $K(4) = -0.1353$, $K(10) = -0.1307$, $K(100) = -0.1179$. So $K \to 0$ as $\delta \to 0$ (short intervals become Gaussian, in line with Montgomery–Soundararajan), $K$ is not monotone (the first zero's weight $|y^\rho - 1|^2 = y + 1 - 2\sqrt y\cos(\gamma\ln y)$, $\gamma = 14.13$, is largest at $\gamma\ln y = \pi, 3\pi$, i.e. $\delta = 0.25, 0.95$, and smallest at $2\pi, 4\pi$, i.e. $\delta = 0.56, 1.43$: $K$ is deep near the former and shallow near the latter), and for large $\delta$ it oscillates around $K_E$.

**Corners (proved from the formula, checked by finite differences).**

- $K$ inherits the first-derivative corners of $\mathfrak D$ at $\delta = p^k - 1$: slope jump $-2KJ/\mathfrak D$ with $J = -2\Lambda(n)/(n(n-1))$. Finite differences of the closed form (step $10^{-4}$): $-1.2422, -0.9068, -0.2317, -0.4698$ at $\delta = 1, 2, 3, 4$ against $-1.2425, -0.9070, -0.2317, -0.4698$.
- The numerator $\sum|w|^4$ is smoother: $f(1) = f'(1) = f''(1) = 0$, $f'''(1) = 1$, so it is $C^2$ with jumps in the third derivative only. From $2\Phi(y^2)$: $-16\Lambda(n)/n^{3/2}$ at $\delta = \sqrt n - 1$ for every prime power $n$: new corner positions $\sqrt2 - 1, \sqrt3 - 1, \sqrt5 - 1, \dots$ From $-4(1+y)\Phi(y)$: $+4(1+n)\Lambda(n)/n^3$ at $\delta = n - 1$, where $n^2$ contributes too; total $4(n-3)\Lambda(n)/n^3$ (zero at $n = 3$). One-sided third differences (step $5\cdot10^{-4}$): $-3.902, -3.369, -2.296, -1.675, -0.484$ at $\sqrt n - 1$, $n = 2, 3, 5, 7, 8$, against $-3.921, -3.383, -2.303, -1.681, -0.490$; at $\delta = 1, 2, 3, 4$: $-0.337, 0.004, 0.045, 0.106$ against $-0.347, 0, 0.043, 0.103$; controls at $0.3, 0.9$: $0.019, 0.012$ (step bias).

## 5. Measurement on the primes (computed; pre-registered)

**Grid.** $x_j = 10^6 e^{jh}$, $h = \ln 2/1386$ (ratio $1.00050023$), base points $j = 1..18416$ ($x \le 10^{10}$, ln-range $9.21$); $1 + \delta_k = e^{kh}$, $k = 191, 811, 1386, 2197$: $\delta_k = 0.100231, 0.500182, 1, 2.000363$. $\psi(x_j)$ from an odd-only segmented sieve to $3.0004\cdot10^{10}$ (code checks: $\pi(10^9) = 50847534$, $\psi(10^6) = 999586.597$). Estimators: plain means over the grid; $k_2, k_3, k_4$ central sample cumulants, $g_1 = k_3/k_2^{3/2}$, $g_2 = k_4/k_2^2$.

**Zero side.** $E$ from the first 40,000 zeros on the same grid (direct sum), same estimators. Truncation: the tail beyond $\gamma = 33190 (corrected in round 218; the registration prints 37586)$ has variance $V$ (exact from the closed forms); modelled as white noise on the grid (heuristic), giving standard deviations of the differences; registered tolerance $= 5$ sd. **Null.** 200 draws of independent uniform phases with the same weights and grid.

| | $k_2$ primes | $k_2$ zeros $+ V$ | $k_3$ primes | $k_3$ zeros | tol | $k_4$ primes | $k_4$ zeros | tol |
|---|---|---|---|---|---|---|---|---|
| $E$ | 0.046530 | 0.046595 | $+5.579\cdot10^{-4}$ | $+5.513\cdot10^{-4}$ | $8.1\cdot10^{-5}$ | $-6.284\cdot10^{-4}$ | $-6.283\cdot10^{-4}$ | $9.0\cdot10^{-5}$ |
| $Y_{0.1}$ | 0.112203 | 0.112319 | $-1.220\cdot10^{-3}$ | $-1.227\cdot10^{-3}$ | $2.9\cdot10^{-4}$ | $-1.764\cdot10^{-3}$ | $-1.808\cdot10^{-3}$ | $5.0\cdot10^{-4}$ |
| $Y_{0.5}$ | 0.101720 | 0.101823 | $+1.232\cdot10^{-3}$ | $+1.230\cdot10^{-3}$ | $2.9\cdot10^{-4}$ | $-1.548\cdot10^{-3}$ | $-1.564\cdot10^{-3}$ | $4.7\cdot10^{-4}$ |
| $Y_1$ | 0.188196 | 0.188507 | $+6.94\cdot10^{-4}$ | $+5.27\cdot10^{-4}$ | $5.8\cdot10^{-4}$ | $-1.0549\cdot10^{-2}$ | $-1.0543\cdot10^{-2}$ | $1.3\cdot10^{-3}$ |
| $Y_2$ | 0.261197 | 0.261497 | $-2.569\cdot10^{-3}$ | $-2.665\cdot10^{-3}$ | $9.2\cdot10^{-4}$ | $-1.7522\cdot10^{-2}$ | $-1.7511\cdot10^{-2}$ | $2.4\cdot10^{-3}$ |

Tolerances for $k_2$: $1.6, 3.5, 3.7, 5.6, 7.4\cdot10^{-4}$; differences $-0.65, -1.16, -1.03, -3.10, -3.00\cdot10^{-4}$.

| | $g_1$ primes | $g_1$ zeros | percentile | $g_1/{\rm sd}$ | $g_2$ primes | $g_2$ zeros | $K$ (limit) | null mean $\pm$ sd | percentile | $(g_2 - K)/{\rm sd}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $E$ | $+0.0556$ | $+0.0550$ | 91.0 | $+1.27$ | $-0.2903$ | $-0.2906$ | $-0.1043$ | $-0.106 \pm 0.137$ | 8.0 | $-1.36$ |
| $Y_{0.1}$ | $-0.0325$ | $-0.0327$ | 21.0 | $-0.84$ | $-0.1401$ | $-0.1438$ | $-0.0995$ | $-0.111 \pm 0.142$ | 47.5 | $-0.29$ |
| $Y_{0.5}$ | $+0.0380$ | $+0.0380$ | 81.0 | $+0.88$ | $-0.1496$ | $-0.1515$ | $-0.0941$ | $-0.088 \pm 0.128$ | 32.0 | $-0.44$ |
| $Y_1$ | $+0.0085$ | $+0.0065$ | 64.5 | $+0.22$ | $-0.2978$ | $-0.2976$ | $-0.1681$ | $-0.170 \pm 0.133$ | 15.5 | $-0.98$ |
| $Y_2$ | $-0.0192$ | $-0.0200$ | 31.5 | $-0.46$ | $-0.2568$ | $-0.2568$ | $-0.1596$ | $-0.158 \pm 0.136$ | 22.5 | $-0.72$ |

(Null sd of $g_1$: $0.044, 0.039, 0.043, 0.038, 0.042$.)

**Rules.**

- **RA passed, 15 of 15.** The third and fourth cumulants of the primes equal the zero-side values to $0.0$–$1.4$ model sd. In particular $E$ has skewness $+0.0556$ on $[10^6, 10^{10}]$, predicted $+0.0550$ by the zeros: a finite-range value that LI sends to $0$.
- **RB passed, 10 of 10** inside the range of the draws; none outside the central 95 %. As registered, RB follows from RA plus the zero-side percentiles; it says the zeros' own phases at this window look like a random-phase draw at third and fourth order.
- **RC (reported).** Distance from the limit at most 1.4 null sd. Over a ln-range of 9.2 the null sd of $g_2$ is 0.13–0.14 and 78–93 % of null draws have $g_2 < 0$: the sign of the kurtosis is not decidable from one such window; all five measured values are negative. The null mean of $g_2$ matches $K$ to 0.012, so the estimator has no visible bias.
- Pointwise: rms of $E_{\rm primes} - E_{\rm zeros}$ is $0.00951$ against $\sqrt V = 0.00958$.

**One thing that is not clean.** All five $k_2$ differences are negative, $-1.4$ to $-2.8$ model sd, and for $E$ the same sign appears with 10,000 and 20,000 zeros ($-2.0$, $-1.6$ sd; check F5). The five statistics share one $E$, and the truncations are nested, so this is about one event of 2 to 3 sd, inside the tolerance; but the white-tail model for the truncation (independence of the tail from the main part on a grid with $\gamma h > 18$, where frequencies alias) is a heuristic and may understate the covariance. Open: derive the aliased cross term.

## 6. Validation

[r216_check.py](../r216_check.py), nothing imported from r216.py, 52 checks: constants from $(\ln\xi)'(0)$, $(\ln\xi)''(0)$ with mpmath; $\Phi$ and $\sum|w|^4$ from an mpmath implementation against the zeros; the corner jumps; Monte Carlo of the limit law; $\psi$ from sympy primes on $[10^6, 3\cdot10^7]$ (right endpoints to $9.0\cdot10^7$) against the sieve grid (max difference $1.3\cdot10^{-6}$ absolute) and the estimators written again (agreement $10^{-9}$); the zero sum by direct matrix evaluation on every 64th point (agreement $2\cdot10^{-12}$); tolerances, RA and RB recomputed; a second null by shifting the origin (40 draws, 3,000 zeros: mean $g_2$ $-0.121$, sd $0.120$ against $-0.106$, $0.137$). Parts D2–F need the scratch files `psi_grid.npy` and `E_zero40.npy` written by `r216.py zeros` and `r216.py sieve`.

Run: `r216.py theory|zeros|sieve|primes <scratch>` in that order (0.5 s, 70 s, 115 s, 0.1 s), then `r216_check.py <scratch>` (about 100 s); all under 900 MB.

## 7. Classical and ours

- Classical (not read in full; three searches, result summaries only): the limiting distribution under RH (Wintner 1935), the random-phase model under LI and its symmetry (Rubinstein–Sarnak 1994; Akbary–Ng–Shahabi 2014 for the general existence theorem), tails (Montgomery 1980, Monach 1980), $\sum 1/|\rho|^2 = 2 + \gamma_E - \ln 4\pi$ and $\sum 1/\rho^2$ in closed form.
- One line from the classical characteristic function, but not found stated: $K = -3\sum|w|^4/(\sum|w|^2)^2$ and the value $K_E = -0.104330$ with $\sum 1/|\rho|^4 = 2(c_1 + \sigma_2)$.
- Ours, prior art not excluded: the interval version $K(\delta)$ with the closed form through $\Phi$, the third-derivative corners at $\delta = \sqrt{p^k} - 1$, and the measurement on the primes with the finite-range prediction.

## 8. Lessons

- A fourth-power sum over zeros is as closed as the second: any kernel that is a rational function of $s$ times powers $y^s$ reduces to Perron sums with polynomial-log kernels. The order of vanishing of the kernel at $t = 1$ sets the order of the corner: first derivative for the variance, third for the fourth cumulant.
- Squaring the weight doubles the argument: the fourth cumulant sees prime powers at $y^2 = n$, so corners appear at square roots.
- At ln-range 9 the limit values (skewness 0, $K$) are within 1.4 sd of anything; the sharp test is primes against zeros on the same grid, which holds to a few percent of the sampling sd.
- Registration slips: the registration says "$\sum|w|^4$ at 11 deltas to $4\cdot10^{-13}$"; the largest difference is $8.5\cdot10^{-13}$ (at $\delta = 3$), still inside the tail bound. The check's sub-window right endpoint is $9.0\cdot10^7$, not $9.1\cdot10^7$. The first run of the theory phase timed out (a slow $\Lambda$ helper) and cost 10 CPU minutes.
