# The class covariance at the macroscopic scale: sieve against zeros, character by character (round 198, 22 Dec 2026)

Registration: [round198.txt](../../../data/study/preregister/round198.txt) (committed before computing). Code: [r198.py](../r198.py) (sieve and estimator, results [r198.json](../../../data/study/r198.json), character table [r198_psichi.npz](../../../data/study/r198_psichi.npz), 35 MB, not for git), [r198_rules.py](../r198_rules.py) (the registered rules on the JSON, [r198_rules.json](../../../data/study/r198_rules.json)), independent check [r198_check.py](../r198_check.py) ([r198_check.json](../../../data/study/r198_check.json)).

Status: R1 (levels) passed for all 8 objects; R3 (corner signs, including the three sign flips against $\zeta$) passed 7 of 7; R2 (sieve control rejected) passed at $\delta = 1, 2, 3$ for all objects and at $\delta = 0.1$ for $\zeta$, failed at $\delta = 0.5$ for 5 objects on the registered 3 SE clause; R4 (off-diagonal terms zero) **failed as registered**, and the failure is reproduced by the zeros to $6\cdot10^{-4}$: the cross terms are the finite-window residue of near-coincident ordinates of different $L$-functions. Every deviation in this note is a property of the window $x \in [10^6, 2\cdot10^9]$, not of the hypothesis; see section 5.

## 1. What was tested

Facts 2066-2067 (rounds 191-192) give, at the sieve scale $H \ll x$, the covariance matrix of the counts of primes in the residue classes mod $q$ in blocks of length $H$: diagonal in the Dirichlet characters, $E\lvert X_\chi\rvert^2 = (H/\lambda^2)(B + \ln \mathrm{cond}\,\chi)$ with $B = \ln(x/H) + 1 - \gamma - \ln 2\pi$, $\lambda = \ln x$. Fact 2050 (section 5 of [D_delta_proof.md](D_delta_proof.md)) gives, at the macroscopic scale $H = \delta x$ and under GRH, the mean over $\ln x$ of $\lvert\psi((1+\delta)x,\chi) - \psi(x,\chi)\rvert^2/(\delta x)$ for a primitive $\chi$ mod $q$ with $\chi(-1) = (-1)^a$:

$$\mathfrak D_\chi(\delta) = \ln\frac{q}{2\pi\delta} - \gamma + \Omega_a(\delta) - \frac{2}{\delta}\sum_{n \le 1+\delta}\Lambda(n)\,\mathrm{Re}\,\chi(n)\Bigl(\frac{1+\delta}{n} - 1\Bigr),\qquad \Omega_0 = \frac{2+\delta}{\delta}\ln\Bigl(1+\frac{\delta}{2}\Bigr),\quad \Omega_1 = \frac{2(1+\delta)}{\delta}\ln(1+\delta) - \Omega_0,$$

and for $\zeta$ (the principal character, with $\psi(x) - x$) the $\mathfrak D(\delta)$ of fact 2050, which has the extra pole term $2\ln(1+\delta)$. Since $\Omega_a(0^+) = 1$, the sieve law continued to $H = \delta x$ is the $\delta \to 0$ limit of $\mathfrak D_\chi$:

$$S_\chi(\delta) = \ln\frac{\mathrm{cond}\,\chi}{2\pi\delta} + 1 - \gamma \qquad\text{(the control; no } \Omega\text{, no prime powers, no pole term)}.$$

The hypothesis H-C of the registration: at $H = \delta x$ the matrix is still diagonal in the characters, with $\ln\mathrm{cond}\,\chi$ replaced by $\mathfrak D_\chi$, so that at every $\delta_0 = n - 1$ ($n$ a prime power) the variance has a corner whose slope jump is $J = -2\Lambda(n)\,\mathrm{Re}\,\chi(n)/(n(n-1))$: $-0.693\,\mathrm{Re}\,\chi(2)$ at $\delta = 1$, $-0.366\,\mathrm{Re}\,\chi(3)$ at $\delta = 2$, $-0.116\,\mathrm{Re}\,\chi(4)$ at $\delta = 3$. For $\chi_4$ at $\delta = 2$ ($\chi_4(3) = -1$), for $\chi_3$ and $(\cdot/5)$ at $\delta = 1$ ($\chi(2) = -1$) the corner has the opposite sign to the one of $\zeta$. The off-diagonal terms $E\,\Delta_\chi\bar\Delta_\psi$ ($\chi \ne \psi$) and $E\,\Delta_\chi^2$ (complex $\chi$) should vanish in the $\ln$-mean: their zero double sums have no diagonal.

**Objects.** $\zeta$; $\chi_3$, $\chi_4$ (odd); $\chi_5 = (\cdot/5)$ (even); $\chi_{5c}$ (odd, $\chi(2) = i$); $\chi_7 = (\cdot/7)$ (odd); $\chi_{7c3}$ (even, order 3, $\chi(3) = e^{2\pi i/3}$); $\chi_{7c6}$ (odd, order 6, $\chi(3) = e^{\pi i/3}$). Every non-principal character mod 3, 4, 5, 7 is primitive, so $\mathrm{cond}\,\chi = q$ and the control differs from $\mathfrak D_\chi$ only by $\Omega_a - 1$ and the prime terms (for $\zeta$ also by $2\ln(1+\delta)$).

## 2. Estimator (as registered)

Grid $u_j = 10^6 r^{j+1}$, $r = 1 + 2\cdot10^{-5}$, $j = 0, \ldots, J-1$ with $J = 460{,}522$ ($u_{J-1} \approx 10^{10}$); the $x$-points are the $N = 380{,}048$ grid points $\le 2\cdot10^9$ (uniform in $\ln x$ over $\ln 2000 = 7.60$). The right endpoints are grid points too: $(1+\delta_k)u_j = u_{j+k}$, $\delta_k = r^k - 1$, $k = \mathrm{round}(\ln(1+\delta)/\ln r)$, so $\lvert\delta_k - \delta\rvert \le 5\cdot10^{-5}$ and every prediction is evaluated at $\delta_k$. 136 values of $\delta$: the regular grid $0.05, \ldots, 4.00$ and the fine points $\delta_0 \pm 0.01, \ldots, \pm 0.09$ at $\delta_0 = 1, 2, 3$ and $4 - 0.01, \ldots, 4 - 0.09$ (the registration says "116", a counting slip; the rule used 9 points per side and is unchanged).

$$V_\chi(\delta) = \frac1N\sum_{j<N}\frac{\lvert\Delta_\chi(u_j)\rvert^2}{\delta_k u_j},\qquad \Delta_\chi(x) = \psi(u_{j+k},\chi) - \psi(u_j,\chi)\ \ (\text{for }\zeta\text{: } \psi(u_{j+k}) - \psi(u_j) - (u_{j+k} - u_j)),$$

$C_{\chi\psi} = N^{-1}\sum \Delta_\chi\bar\Delta_\psi/(\delta_k u_j)$, normalised $c = C_{\chi\psi}/\sqrt{V_\chi V_\psi}$, and $Q_\chi = N^{-1}\sum\Delta_\chi^2/(\delta_k u_j)$ for complex $\chi$. SE: the standard deviation of the 11 octave means divided by $\sqrt{11}$ (a proxy; the finite-window deviation of a $\ln$-mean is deterministic given the zeros, and section 5 computes it exactly). One segmented sieve to $1.00001\cdot10^{10}$ (53 s) accumulated $\Lambda(n)$ per grid cell and per unit class mod 420 (96 columns, float64; the prime powers of 2, 3, 5, 7 in a 97th column and listed explicitly, so every $\psi(\cdot,\chi)$ is exact); the table is in the scratch folder (`r198_psi_inc_mod420.npz`, 155 MB), the per-object series $\psi(u_j,\chi)$ in `r198_psichi.npz`.

## 3. Levels: R1 passed, R2 passed from $\delta = 1$ on

Measured $V$ $\pm$ SE / $\mathfrak D_\chi$ / sieve control $S_\chi$ (all at $\delta_k$):

| object | $\delta = 0.1$ | $\delta = 0.5$ | $\delta = 1$ | $\delta = 2$ | $\delta = 3$ |
|---|---|---|---|---|---|
| $\zeta$ | 1.1106 $\pm$ 0.0647 / 1.1026 / 0.8874 | 0.2044 $\pm$ 0.0121 / 0.2047 / $-$0.7219 | 0.1915 $\pm$ 0.0092 / 0.1876 / $-$1.4151 | 0.1301 $\pm$ 0.0088 / 0.1287 / $-$2.1082 | 0.0789 $\pm$ 0.0048 / 0.0798 / $-$2.5137 |
| $\chi_3$ | 2.0725 $\pm$ 0.2643 / 2.0582 / 1.9860 | 0.6729 $\pm$ 0.0792 / 0.6938 / 0.3767 | 0.2368 $\pm$ 0.0173 / 0.2397 / $-$0.3165 | 0.2473 $\pm$ 0.0140 / 0.2465 / $-$1.0096 | 0.2242 $\pm$ 0.0291 / 0.2166 / $-$1.4151 |
| $\chi_4$ | 2.3039 $\pm$ 0.2577 / 2.3459 / 2.2737 | 0.9626 $\pm$ 0.1402 / 0.9814 / 0.6644 | 0.5206 $\pm$ 0.0457 / 0.5274 / $-$0.0288 | 0.1890 $\pm$ 0.0138 / 0.1876 / $-$0.7219 | 0.2910 $\pm$ 0.0262 / 0.2864 / $-$1.1274 |
| $\chi_5$ | 2.5906 $\pm$ 0.1599 / 2.5214 / 2.4968 | 0.9968 $\pm$ 0.1116 / 1.0032 / 0.8875 | 0.4086 $\pm$ 0.0411 / 0.4107 / 0.1943 | 0.2285 $\pm$ 0.0238 / 0.2341 / $-$0.4988 | 0.3359 $\pm$ 0.0289 / 0.3291 / $-$0.9043 |
| $\chi_{5c}$ | 2.6034 $\pm$ 0.1652 / 2.5691 / 2.4968 | 1.1873 $\pm$ 0.0891 / 1.2046 / 0.8875 | 0.7459 $\pm$ 0.0255 / 0.7505 / 0.1943 | 0.4053 $\pm$ 0.0192 / 0.4107 / $-$0.4988 | 0.2709 $\pm$ 0.0228 / 0.2654 / $-$0.9043 |
| $\chi_7$ | 2.9934 $\pm$ 0.2854 / 2.9055 / 2.8333 | 1.5129 $\pm$ 0.2106 / 1.5411 / 1.2240 | 1.1278 $\pm$ 0.1174 / 1.0870 / 0.5308 | 0.4061 $\pm$ 0.0279 / 0.4006 / $-$0.1623 | 0.3792 $\pm$ 0.0540 / 0.3839 / $-$0.5678 |
| $\chi_{7c3}$ | 2.8967 $\pm$ 0.1563 / 2.8579 / 2.8333 | 1.3639 $\pm$ 0.1231 / 1.3397 / 1.2240 | 0.7530 $\pm$ 0.0366 / 0.7472 / 0.5308 | 0.3994 $\pm$ 0.0206 / 0.3973 / $-$0.1623 | 0.3245 $\pm$ 0.0382 / 0.3125 / $-$0.5678 |
| $\chi_{7c6}$ | 2.8540 $\pm$ 0.1954 / 2.9055 / 2.8333 | 1.5366 $\pm$ 0.1228 / 1.5411 / 1.2240 | 1.0605 $\pm$ 0.0523 / 1.0870 / 0.5308 | 0.9238 $\pm$ 0.0414 / 0.9205 / $-$0.1623 | 0.7148 $\pm$ 0.0291 / 0.7108 / $-$0.5678 |

**R1 passed** for every object: no $\delta_k \le 3$ with $\lvert V - \mathfrak D_\chi\rvert > \max(3\,\mathrm{SE}, 0.1\,\mathfrak D_\chi)$ (0 of 8 $\times$ 127), and the mean of $V/\mathfrak D_\chi - 1$ over the 80 regular $\delta$ is $+0.0014$ ($\zeta$), $+0.0050$ ($\chi_3$), $-0.0095$ ($\chi_4$), $+0.0176$ ($\chi_5$), $-0.0092$ ($\chi_{5c}$), $+0.0054$ ($\chi_7$), $+0.0112$ ($\chi_{7c3}$), $-0.0003$ ($\chi_{7c6}$), all within the registered $\pm0.03$. The octave means scatter by $\pm50\,\%$ (e.g. $\chi_4$ at $\delta = 0.5$: 0.45 to 1.64 over the 11 octaves), so the SE is 5-15 % of $V$ at $\delta \le 0.5$ and 2-10 % beyond; the half-window means at $\delta = 1$ differ by 1-6 % except $\chi_7$ (0.962 against 1.293).

**R2.** $z = (V - S_\chi)/\mathrm{SE}$ and the gap $\lvert V - S_\chi\rvert/\mathfrak D_\chi$:

| object | $\delta = 0.1$ | $\delta = 0.5$ | $\delta = 1$ | $\delta = 2$ | $\delta = 3$ |
|---|---|---|---|---|---|
| $\zeta$ | 3.5, 0.20 | 76.7, 4.53 | 174.6, 8.56 | 253.4, 17.39 | 541.7, 32.49 |
| $\chi_3$ | 0.3, 0.04 | 3.7, 0.43 | 32.1, 2.31 | 90.0, 5.10 | 56.3, 7.57 |
| $\chi_4$ | 0.1, 0.01 | 2.1, 0.30 | 12.0, 1.04 | 66.2, 4.86 | 54.1, 4.95 |
| $\chi_5$ | 0.6, 0.04 | 1.0, 0.11 | 5.2, 0.52 | 30.5, 3.11 | 42.9, 3.77 |
| $\chi_{5c}$ | 0.6, 0.04 | 3.4, 0.25 | 21.6, 0.73 | 47.0, 2.20 | 51.5, 4.43 |
| $\chi_7$ | 0.6, 0.06 | 1.4, 0.19 | 5.1, 0.55 | 20.4, 1.42 | 17.5, 2.47 |
| $\chi_{7c3}$ | 0.4, 0.02 | 1.1, 0.10 | 6.1, 0.30 | 27.3, 1.41 | 23.4, 2.86 |
| $\chi_{7c6}$ | 0.1, 0.01 | 2.5, 0.20 | 10.1, 0.49 | 26.2, 1.18 | 44.1, 1.80 |

The control is rejected at $\delta = 1, 2, 3$ for all 8 objects ($z \ge 5.1$, gap $\ge 0.30\,\mathfrak D$) and at $\delta = 0.1$ for $\zeta$ ($z = 3.5$: the pole term $2\ln 1.1 = 0.19$). At $\delta = 0.5$ the registered clause fails for $\chi_4, \chi_5, \chi_7, \chi_{7c3}, \chi_{7c6}$ ($z$ = 2.1, 1.0, 1.4, 1.1, 2.5) and the registered margin $0.2\,\mathfrak D$ was not attainable for the even characters: the control's true distance there is $\Omega_0(0.5) - 1 = 0.112$, i.e. $0.11\,\mathfrak D$ for $\chi_5$ and $0.10\,\mathfrak D$ for $\chi_{7c3}$ (a registration error, not a result; the measured gaps are $0.11$ and $0.10$, right on the prediction). So R2 holds where the control is more than the window noise away, and the sieve law is wrong by a factor that grows to $8.6$ ($\zeta$) and $1.0$-$2.3$ (characters) of $\mathfrak D$ at $\delta = 1$: the sieve constant $B + \ln\mathrm{cond}\,\chi$ is the $\delta \to 0$ limit and nothing more.

## 4. Corners: R3 passed, the three sign flips included

One-sided slopes by least squares on the 9 fine points on each side; jump $= s_+ - s_-$; predicted $J$; and "D-fit", the same estimator applied to $\mathfrak D_\chi$ itself (its curvature biases the 9-point slopes by up to $0.08$, so D-fit is the fair reference):

| object | $\delta_0 = 1$ ($n = 2$) | $\delta_0 = 2$ ($n = 3$) | $\delta_0 = 3$ ($n = 4$) |
|---|---|---|---|
| $\zeta$ | $-$0.612 ($J$ $-$0.693; D-fit $-$0.584) R3 | $-$0.344 ($-$0.366; $-$0.331) R3 | $-$0.092 ($-$0.116; $-$0.099) |
| $\chi_3$ | +0.659 (+0.693; +0.711) R3 | $-$0.012 (0; $-$0.001) | $-$0.116 ($-$0.116; $-$0.111) |
| $\chi_4$ | +0.013 (0; +0.082) | +0.372 (+0.366; +0.365) R3 | $-$0.032 (0; $-$0.005) |
| $\chi_5$ | +0.820 (+0.693; +0.725) R3 | +0.411 (+0.366; +0.353) | $-$0.100 ($-$0.116; $-$0.119) |
| $\chi_{5c}$ | $-$0.034 (0; +0.082) | +0.003 (0; +0.016) | +0.062 (+0.116; +0.118) |
| $\chi_7$ | $-$0.834 ($-$0.693; $-$0.547) R3 | +0.459 (+0.366; +0.382) R3 | $-$0.102 ($-$0.116; $-$0.112) |
| $\chi_{7c3}$ | +0.393 (+0.347; +0.411) | +0.208 (+0.183; +0.188) | +0.052 (+0.058; +0.057) |
| $\chi_{7c6}$ | +0.527 (+0.347; +0.397) | $-$0.144 ($-$0.183; $-$0.167) | +0.050 (+0.058; +0.065) |

**R3 passed 7 of 7**: every registered corner has the predicted sign and a magnitude within $[0.5, 1.5]\,\lvert J\rvert$. The corner of $\chi_4$ at $\delta = 2$ is $+0.372$ where $\zeta$ has $-0.344$ (predicted $+0.366$ and $-0.366$); $\chi_3$ and $\chi_5$ at $\delta = 1$ have $+0.659$ and $+0.820$ where $\zeta$ has $-0.612$. The 17 exploratory corners follow too: all 11 nonzero ones have the right sign (the complex characters with $\mathrm{Re}\,\chi(n) = \pm\tfrac12$ give half jumps, $+0.393$, $+0.208$, $-0.144$ against $+0.347$, $+0.183$, $-0.183$), and the 6 with $J = 0$ ($\chi(n) = 0$ or $\mathrm{Re}\,\chi(n) = 0$) give $\lvert\mathrm{jump}\rvert \le 0.034$. The registration's list has one hand-slip ($\chi_{7c3}$ at $n = 3$ written as $-0.183$; $\mathrm{Re}\,\chi_{7c3}(3) = -\tfrac12$ gives $+0.183$, which the code derives from the character table). The control predicts no corner anywhere.

## 5. Off-diagonal terms: R4 failed as registered, and the zeros reproduce the failure

Measured: $\max\lvert c\rvert = 0.364$ ($\chi_5 \times \chi_7$, $\delta = 3$); 191 of 3680 $z$-entries above 3 (5.2 %, registered $\le 3\,\%$); $\lvert Q_\chi\rvert/V_\chi$ up to $0.220$ ($\chi_{7c6}$, $\delta = 0.1$). The largest: $\chi_5 \times \chi_7$ $-0.364$ ($\delta = 3$) and $-0.254$ ($\delta = 0.5$); $\chi_4 \times \chi_{7c3}$ $-0.272$ ($\delta = 0.5$); $\chi_7 \times \chi_{7c3}$ $-0.133 + 0.219i$ ($\delta = 1$, $z_{\mathrm{im}}$ up to 9.3); $\chi_4 \times \chi_{5c}$ $-0.218 - 0.083i$. The pairs with $\zeta$, $\chi_3$, $\chi_4$ among themselves stay below $0.085$.

The check script computes the same statistics from the zeros: $A_\chi(u_j) = \sum_\rho c_\rho u_j^{i\gamma}$ over all zeros of $L(s,\chi)$ with $\lvert\gamma\rvert \le 1000$ (PARI `lfunzeros`, 823-958 ordinates per sign per character, each block of 100 counted against Riemann-von Mangoldt with mean $S$ between 0.49 and 0.51, sampled zeros confirmed by mpmath to $\lvert L(\tfrac12 + i\gamma, \chi)\rvert < 10^{-12}$, the PARI character identified with ours by $L(2,\chi)$ to $10^{-16}$; $\zeta$'s zeros from the repo file), and the window means $E_{\mathrm{win}}[C_{\chi\psi}] = N^{-1}\sum A_\chi\bar A_\psi/\delta$, $E_{\mathrm{win}}[Q_\chi] = N^{-1}\sum A_\chi^2/\delta$ on the same 380,048 points. Result: **all 140 cross terms agree with their window expectation to $6.0\cdot10^{-4}$** (max over pairs and the five $\delta$), and the 15 $Q$ terms to $6.5\cdot10^{-4}$. The cross terms are therefore the finite-window residue $\sum_{\rho\in\chi,\rho'\in\psi} c_\rho\bar c_{\rho'}\langle x^{i(\gamma - \gamma')}\rangle$, whose kernel $(e^{i\omega L} - 1)/(i\omega L)$, $L = 7.60$, does not suppress pairs with $\lvert\gamma - \gamma'\rvert \lesssim 1/L$. Zeros of one $L$-function repel (the smallest gap among the ordinates of each of our seven characters below 1000 is 0.08-0.15 and the low ones are 1.3-5.3 apart), zeros of different $L$-functions do not: $\chi_5 \times \chi_7$ has the pair $19.541 / 19.612$ (gap 0.071), $\chi_4 \times \chi_{7c3}$ has $25.729 / 25.723$ (gap 0.006) and $32.592 / 32.610$ (0.018), $\chi_7 \times \chi_{7c3}$ has $23.163 / 23.204$ and $12.490 / 12.533$ (0.04), and for $Q_{\chi_{7c6}}$ the ordinates of $L(\chi)$ and of $L(\bar\chi)$ (the negatives) nearly coincide. This is why the diagonal converges in a window of $\ln 2000$ (R1 passed to 1-2 %) and the off-diagonal does not: the asymptotic statement $E\,\Delta_\chi\bar\Delta_\psi \to 0$ needs $L \gg 1/\min\lvert\gamma - \gamma'\rvert$, i.e. $L \sim 10^2$ for these pairs, far beyond any computation. As a test of the hypothesis "zeros of different $L$-functions are uncorrelated" (Goldston-Yildirim's Theorem C condition), the window of this round has no power; what it establishes is that the measured cross terms contain nothing beyond the explicit formula with the known low zeros.

The same bookkeeping on the diagonal: $V - E_{\mathrm{win}}[V]$ equals the tail of the zeros above $T = 1000$, $\mathfrak D_\chi - \mathrm{diag}_T$ (0.041-0.054 at $\delta = 0.1$, 0.003-0.005 at $\delta = 3$), to $3.7\cdot10^{-4}$ in all 40 cases. The registered consistency tolerance ($0.01\,\mathfrak D + (2/(\pi T\delta))\ln(qT/2\pi)$) is failed in 9 of 40 cases by the letter, because its truncation bound omitted the "$+1$" of $\int_T^\infty \ln(t/2\pi)\,dt/t^2$ and is smaller than the true tail; with the tail taken from the closed form the agreement is $3.7\cdot10^{-4}$ or better. The measured $V$ thus differ from $\mathfrak D_\chi$ only by the window's off-diagonal residue of the same $L$-function (between $-0.052$ and $+0.071$ at $\delta = 0.1$, between $-0.009$ and $+0.041$ at $\delta = 1$), exactly as Theorem A$_\chi$ of the proof file allows for a finite $L$.

## 6. Independent check ([r198_check.py](../r198_check.py))

(1) A plain sieve of Eratosthenes to $10^8$ (no `common.py`), $\psi(x,\chi)$ by `searchsorted` with long-double cumulative sums, the identical estimator on the 149,788 grid points $\le 2\cdot10^7$: agrees with r198.py's sub-window means to $1.6\cdot10^{-11}$ relative (all 8 objects, $\delta = 0.1, 0.5, 1, 2, 3$). (2) $\mathfrak D_\chi$ recomputed from scratch (prime powers by trial division): agrees with r198.py to $6\cdot10^{-15}$ and with the 16 tabulated values of the proof file to $4.4\cdot10^{-7}$ (the $\zeta$ entries there have 6 decimals). (3) The zeros and the window expectations of section 5.

## 7. Changes after registration (all recorded)

- Guard for the identically zero imaginary part of real-real cross terms (SE 0, a division by zero in the first analysis run; no number changed).
- The check script's memory (sympy's `primerange` materialises a list far above the 1 GB cap; replaced by a plain numpy sieve; the long-double weight arrays freed before the zero sums; `A_\chi` stored in complex64). The zero sums were extended from $\chi_3, \chi_4$ to all seven characters and $\zeta$ and to the cross and $Q$ terms, because R4 had failed and the question was whether the zeros predict the failure (they do).
- `r198_rules.py` added to evaluate the registered rules and the derived columns from the JSON files; no statistic was redefined.

## 8. Prior art

The $\delta \to 0$ constant for $\zeta$ is Goldston-Montgomery (1987) and Montgomery-Soundararajan (2004); for a single $L$-function Bui-Keating-Smith ([arXiv 1506.03741](https://arxiv.org/abs/1506.03741)) give the variance $\sim \delta x(\ln(1/\delta) + \ln q - \gamma - \ln 2\pi + \ldots)$ in the Selberg class, degree 1. Goldston-Yildirim (Canad. J. Math. 1998, "Primes in short segments of arithmetic progressions"; abstract via [arXiv math/0004149](https://arxiv.org/abs/math/0004149)) prove under GRH a lower bound of the right order for the variance of primes in one progression in short intervals, and their Theorem C relates the asymptotic to the hypothesis that the zeros of different Dirichlet $L$-functions are uncorrelated, which is precisely the off-diagonal statement of section 5. Yildirim (1991) and Özlük (JNT 1996, the $q$-analogue of pair correlation, averaged over $q$) are the pair-correlation side; Languasco-Perelli-Zaccagnini ([arXiv 1311.0597](https://arxiv.org/abs/1311.0597)) extend Goldston-Montgomery's equivalence; Kandhil-Languasco-Moree (MPIM preprint 2024-34) use pair correlation of Dirichlet $L$-functions towards Montgomery's conjecture. None of these was read in full here (abstracts and the repo's earlier notes); the finite-$\delta$ closed form with the character-weighted corners is fact 2050's, and a measurement of those corners on the primes, character by character, was not found.

## 9. Lesson

At $H = \delta x$ the sieve constant $B + \ln\mathrm{cond}\,\chi$ survives only as the $\delta \to 0$ limit; the primes show the zeros' $\Omega_a$, the pole term of $\zeta$ and the prime-power corners with the sign of $\mathrm{Re}\,\chi(n)$, to 1-2 % in a window of $\ln 2000$. The diagonal converges because the zeros of one $L$-function repel; the off-diagonal does not, because the zeros of two $L$-functions do not, and a $\ln$-window has to be longer than the inverse of their smallest gap. Test the window before the hypothesis: compute the estimator's expectation from the zeros on the same grid.
