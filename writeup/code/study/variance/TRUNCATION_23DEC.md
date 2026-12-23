# The truncation error of the explicit formula in the second cumulant (round 218)

> **In short:** Round 216 found the variance of the prime error on a geometric grid below "zero sum of 40,000 zeros plus tail mass" for all five statistics, at $-1.4$ to $-2.8$ model standard deviations. (1) The tail mass used there is exact; a mis-estimate is excluded. (2) The offset is the cross term between kept and omitted zeros; on a grid of step $h$ it is made by the omitted zeros within a few hundred of the multiples of $2\pi/h$, has mean zero and an exactly computable variance. (3) The zeros 40,001 to 100,000 account for $-3.9\cdot10^{-5}$ of the $-6.5\cdot10^{-5}$; the remainder is $-1.16$ sd. (4) On three new grids the offset at 40,000 zeros is positive ($+2.9$, $+2.1$, $+4.9\cdot10^{-5}$): no grid-independent term. The strict registered rule fails by one row of 24 ($+2.17$ sd); the pooled test passes.

Pre-registration: [round218.txt](../../../data/study/preregister/round218.txt) (committed before any new estimate on the primes). Code: [r218.py](../r218.py), independent check [r218_check.py](../r218_check.py) (48 checks, output in [r218_check_output.txt](../../../data/study/r218_check_output.txt)). Data: [r218_zero.json](../../../data/study/r218_zero.json), [r218_alias.json](../../../data/study/r218_alias.json), [r218_known.json](../../../data/study/r218_known.json), [r218_primes.json](../../../data/study/r218_primes.json). Round 216: [CUMULANTS_22DEC.md](CUMULANTS_22DEC.md).

## 1. Setting and conventions

$\rho = \tfrac12 + i\gamma$ (RH); "all" means both signs of $\gamma$. $\psi(x) = \sum_{n \le x}\Lambda(n)$, $E(x) = (\psi(x) - x)/\sqrt x$, $u = \ln x$. Statistics: $E$ and $Y_k(x_j) = e^{kh/2}E(x_{j+k}) - E(x_j)$ (labels M0.1, M0.5, M1, M2). $k_2$ is the plain variance over the base points. $c_1 = \sum_{\rm all}1/|\rho|^2 = 2 + \gamma_E - \ln 4\pi = 0.0461914179$.

Zeros: the first 100,000 (Odlyzko's list, $\pm3\cdot10^{-9}$; the first 40,000 agree with the list of round 216 to $2.97\cdot10^{-9}$). Cut-offs $T_N$: $5447.862$, $9877.783$, $18046.464$, $33190.012$, $74920.827$ for $N = 5{,}000$, $10{,}000$, $20{,}000$, $40{,}000$, $100{,}000$. (The note of round 216 prints "$\gamma > 37586$" for 40,000 zeros; that is a slip, the cut-off is $33190.012$.)

$$Z_N(x) = -\sum_{|\gamma| \le T_N}\frac{x^{i\gamma}}{\rho} - \frac{\ln 2\pi}{\sqrt x} - \frac{\ln(1 - x^{-2})}{2\sqrt x}, \qquad R_N = E - Z_N = -\sum_{|\gamma| > T_N}\frac{x^{i\gamma}}{\rho}.$$

The two elementary terms are on the zero side, as in round 216. No grid point is a prime power: $10^6\cdot2^{a/b}$ is rational only when $b \mid a$, and then it is $2^{6+m}5^6$. So $\psi = \psi_0$ on every grid and no jump convention enters (proved).

Grids: $u_i = \ln10^6 + (i + {\rm off})h$. W1 = base points with $x \in [10^6, 10^{10}]$; W2 = the next $k_{\max}$ points, $x \in (10^{10}, 3\cdot10^{10}]$, statistic $E$ only.

| grid | $h$ | off | points W1 | points W2 | shifts $k$ | status |
|---|---|---|---|---|---|---|
| A | $\ln2/1386$ | 0 | 18416 | 2197 | 191, 811, 1386, 2197 | W1 known (round 216), W2 blind |
| B | $\ln2/1000$ | 0 | 13287 | 1585 | 138, 585, 1000, 1585 | blind |
| C | $\ln2/1386$ | $\tfrac12$ | 18416 | 2197 | as A | blind |
| D | $\ln2/1000$ | $\tfrac12$ | 13287 | 1585 | as B | blind |

## 2. The decomposition

**D1 (proved, algebra).** With $V_N$ the tail mass of the statistic,

$$d_N := k_2(E) - k_2(Z_N) - V_N = \bigl[k_2(R_N) - V_N\bigr] + 2\,{\rm cov}(Z_N, R_N) \quad\text{on the grid.}$$

**D2 (computed). The tail mass of round 216 is exact.** Round 216 used $V_N = c_1 - \sum_{\rm kept}1/|\rho|^2$ (and $\delta\mathfrak D(\delta)$ minus the kept sum for the M's): no integral approximation, no density model. The integral $(\ln(T/2\pi) + 1)/(\pi T)$ differs from it by very little:

| $N$ | exact $V_N$ | integral | difference |
|---|---|---|---|
| 5,000 | $4.536708\cdot10^{-4}$ | $4.537025\cdot10^{-4}$ | $-3.2\cdot10^{-8}$ |
| 10,000 | $2.693984\cdot10^{-4}$ | $2.694050\cdot10^{-4}$ | $-6.6\cdot10^{-9}$ |
| 20,000 | $1.580858\cdot10^{-4}$ | $1.580895\cdot10^{-4}$ | $-3.7\cdot10^{-9}$ |
| 40,000 | $9.180095\cdot10^{-5}$ | $9.180180\cdot10^{-5}$ | $-8.4\cdot10^{-10}$ |
| 100,000 | $4.412724\cdot10^{-5}$ | $4.412745\cdot10^{-5}$ | $-2.1\cdot10^{-10}$ |

The primes agree: the mean of $R_N^2$ on grid A is $2.6707\cdot10^{-4}$, $1.5730\cdot10^{-4}$, $9.009\cdot10^{-5}$, $4.366\cdot10^{-5}$ at $N = 10{,}000$ to $100{,}000$, that is $0.5$ to $1.9\,\%$ below $V_N$. The hypothesis "V is off by 30 to 40 %" is excluded. The whole offset sits in the cross term: $2\,{\rm cov}(Z_N, R_N) = -1.060\cdot10^{-4}$, $-6.44\cdot10^{-5}$, $-6.34\cdot10^{-5}$ at $N = 10{,}000$, $20{,}000$, $40{,}000$.

**D3 (proved inside the model; the model is the heuristic).** Give the omitted zeros independent uniform phases and keep the kept zeros at their true values. The cross term is linear in the tail: $2\,{\rm cov}(Z, R) = \sum_i a_iR(u_i)$ with $a = (2/J)(Z - \bar Z)$ on the $J$ base points (for $Y_k$ the same with the two shifts). Hence

$$\mathbb E\,d = -m_0, \quad m_0 = \mathbb E\,\bar R^2 = \frac1{J^2}\sum_{j,j'}C(u_j - u_{j'}), \qquad {\rm Var}\,d = a^{\mathsf T}Ca + {\rm Var}\bigl(\overline{R^2}\bigr),$$

with the two-point function of the tail $C_N(v) = \sum_{\rm omitted,\,all}e^{i\gamma v}/|\rho|^2$. The mean of the cross term is zero. The mean removal costs $m_0 = 1.7\cdot10^{-9}$ for $E$ on grid A. The last variance term (Gaussian approximation, $\tfrac2{J^2}\sum C^2$) changes no sd by more than $0.03\,\%$. So in this model there is no systematic term.

**D4 (proved given fact 2075; computed). The tail's two-point function is known exactly.** By fact 2075, $\sum_{\rm all}y^{i\gamma}/|\rho|^2 = g(y)/\sqrt y$ with

$$g(y) = \sum_{n \le y}\Lambda(n)\Bigl(\frac yn - 1\Bigr) - y\ln y + (1 + \gamma_E)\,y - \ln2\pi + \sum_{j \ge 1}\frac{y^{-2j}}{2j(2j+1)},$$

so

$$C_N(v) = g(e^v)\,e^{-v/2} - \sum_{\rm kept,\,all}\frac{e^{i\gamma v}}{|\rho|^2}.$$

Mean and variance of $d$ under random phases therefore use the true positions of all omitted zeros. Checked against the 100,000 zeros: $g(y)/\sqrt y$ at $y = 1.5$, $7.3$, $31.5$, $100$ to $2.4\cdot10^{-9}$. On the lattice of grid A at $N = 100{,}000$: $C(mh)/C(0) = +0.0067$, $+0.0056$, $+0.0052$ at $m = 1, 2, 3$, and $\max_{m \ge 1}|C(mh)/C(0)| = 0.047$, at $m = 1386$, the lag $\ln 2$.

**The tail is correlated along the prime-power lines (derived; computed).** $g(y)/\sqrt y$ has a corner at every prime power $n$: slope jump $\Lambda(n)/\sqrt n$ in $\ln y$. A corner of jump $J$ has Fourier transform $-J/\gamma^2$, so the zeros above $T$ leave $-(J/2\pi)\cdot2\int_T^\infty d\gamma/\gamma^2$ there:

$$C_N(\ln n) \approx -\frac{\Lambda(n)}{\sqrt n\,\pi\,T_N}.$$

At $N = 100{,}000$: $-2.0831\cdot10^{-6}$, $-2.6947\cdot10^{-6}$, $-2.6202\cdot10^{-6}$ at $n = 2, 3, 31$ against $-2.0824$, $-2.6948$, $-2.6204\cdot10^{-6}$. Relative to $C(0)$ this is $-\Lambda(n)/(\sqrt n(\ln(T/2\pi) + 1))$: $-4.7\,\%$ at $n = 2$. The tail at $x$ and at $2x$ is anticorrelated; grid A contains both.

**D5 (computed). The aliasing.** In frequency, ${\rm Var}(2\,{\rm cov}) = 4\sum_{\rm omitted}|\hat a(\gamma')|^2/|\rho'|^2$ with $\hat a$ the grid transform of $Z - \bar Z$. $Z$ has its power at the low zeros ($14.13$, $21.02$, ...) and the grid repeats in frequency every $\Omega = 2\pi/h$: $12563.70$ for $h = \ln2/1386$, $9064.72$ for $h = \ln2/1000$. So the cross term is made by the omitted zeros within a few hundred of the multiples $k\Omega$; the others do not matter. Three consequences, all seen:

- The exact sd does not follow $\sqrt{V_N}$. For $E$ on grid A:

| $N$ | 5,000 | 10,000 | 20,000 | 40,000 | 100,000 |
|---|---|---|---|---|---|
| white model (round 216) | $7.22\cdot10^{-5}$ | $5.49\cdot10^{-5}$ | $4.16\cdot10^{-5}$ | $3.14\cdot10^{-5}$ | $2.16\cdot10^{-5}$ |
| exact, random phases | $6.01\cdot10^{-5}$ | $5.99\cdot10^{-5}$ | $3.94\cdot10^{-5}$ | $3.25\cdot10^{-5}$ | $2.26\cdot10^{-5}$ |

  It does not drop from 5,000 to 10,000 zeros (no multiple of $\Omega$ lies between $5448$ and $9878$) and drops once $12563.7$ is passed. On grid B the flat step is between 10,000 and 20,000.
- For the M's the white model understates the sd by 23 to 29 % at $N \ge 40{,}000$, because the tail of $Y_k$ is correlated at lag $k$. Round 216's "$-2.8$ sd" for M1 is $-2.18$ exact sd.
- A test with a known band (kept 3,000 zeros, "omitted" 3,001 to 23,000, grid A): formula sd $4.507\cdot10^{-5}$, 300 random-phase draws $4.481\cdot10^{-5}$, white model $7.197\cdot10^{-5}$; the 2,419 band zeros within 1000 of $12563.7$ carry $97.2\,\%$ of the variance with $5.9\,\%$ of the tail mass. With the true phases the band gives $-4.53\cdot10^{-5}$, $-1.00$ sd.

With model ordinates beyond 100,000 (smooth counting function, jitter of 0.3 spacings) the variance is $0.91$ to $1.01$ of the exact one.

**D6 (proved, algebra). The part fixed by known zeros.**

$$d_N - d_{100000} = \Delta_N := \bigl[k_2(Z_{100000}) - k_2(Z_N)\bigr] - (V_N - V_{100000}),$$

computable from the zeros alone. The rows for different $N$ are one residual $r = d_N - \Delta_N$ per (grid, window, statistic); the corrected expectation of $d_N$ is $\Delta_N - m_0$, with the sd of $d_{100000}$.

For $E$ on grid A, $\Delta_{40000} = -3.884\cdot10^{-5}$: the zeros 40,001 to 100,000 account for $-3.9\cdot10^{-5}$ of the $-6.51\cdot10^{-5}$ of round 216. Which zeros (computed, [r218_alias.json](../../../data/study/r218_alias.json)):

| zeros 40,001..100,000 used | number | tail mass | $\Delta$ rebuilt |
|---|---|---|---|
| within 100 of $3\Omega, 4\Omega, 5\Omega$ | 855 | $7.6\cdot10^{-7}$ | $-1.96\cdot10^{-5}$ |
| within 1000 | 9,365 | $7.9\cdot10^{-6}$ | $-3.71\cdot10^{-5}$ |
| all others | 50,635 | $3.97\cdot10^{-5}$ | $-1.8\cdot10^{-6}$ |
| all | 60,000 | $4.77\cdot10^{-5}$ | $-3.88\cdot10^{-5}$ |

Windows of $\pm300$ around $3\Omega$, $4\Omega$, $5\Omega$ give $-2.32\cdot10^{-5}$, $-1.38\cdot10^{-5}$, $+1.33\cdot10^{-5}$: random signs, shrinking with $k$.

**D7 (computed). The other candidates.** The elementary terms: mean of $S^2$ is $3.7\cdot10^{-7}$; they change $k_2(Z)$ by $+3.5\cdot10^{-6}$ and are included on the zero side. Mean removal: $-2\cdot10^{-9}$. Jump convention: none. Leakage at the cut-off without aliasing: contained in $a^{\mathsf T}Ca$.

| candidate | size for $E$, grid A, $N = 40{,}000$ | sign |
|---|---|---|
| tail mass mis-estimated | $0$ (exact); integral form $-8\cdot10^{-10}$ | none |
| mean of $R^2$ on the primes minus $V$ | $-1.7\cdot10^{-6}$ | negative, $1.9\,\%$ of $V$ |
| elementary terms $S$ | $0$ (on the zero side; $3.5\cdot10^{-6}$ if dropped) | none |
| mean removal | $-2.9\cdot10^{-9}$ | negative |
| jump convention | $0$ | none |
| cross term, zeros 40,001..100,000 | $-3.88\cdot10^{-5}$ | fixed by the zeros |
| cross term, zeros beyond 100,000 | $0 \pm 2.26\cdot10^{-5}$ (measured $-2.63\cdot10^{-5}$) | random |

## 3. Predicted against measured

Known rows (grid A, W1), reproduced to $10^{-11}$:

| | $d_{40000}$ | exact sd at 40,000 | $z$ | white $z$ (round 216) | $\Delta_{40000}$ | residual $r$ | sd | $z$ |
|---|---|---|---|---|---|---|---|---|
| $E$ | $-6.51\cdot10^{-5}$ | $3.25\cdot10^{-5}$ | $-2.00$ | $-2.07$ | $-3.88\cdot10^{-5}$ | $-2.63\cdot10^{-5}$ | $2.26\cdot10^{-5}$ | $-1.16$ |
| M0.1 | $-1.161\cdot10^{-4}$ | $8.85\cdot10^{-5}$ | $-1.31$ | $-1.65$ | $-8.11\cdot10^{-5}$ | $-3.50\cdot10^{-5}$ | $6.23\cdot10^{-5}$ | $-0.56$ |
| M0.5 | $-1.034\cdot10^{-4}$ | $9.04\cdot10^{-5}$ | $-1.14$ | $-1.41$ | $-9.30\cdot10^{-5}$ | $-1.04\cdot10^{-5}$ | $6.40\cdot10^{-5}$ | $-0.16$ |
| M1 | $-3.105\cdot10^{-4}$ | $1.424\cdot10^{-4}$ | $-2.18$ | $-2.78$ | $-1.700\cdot10^{-4}$ | $-1.405\cdot10^{-4}$ | $9.81\cdot10^{-5}$ | $-1.43$ |
| M2 | $-2.998\cdot10^{-4}$ | $1.892\cdot10^{-4}$ | $-1.58$ | $-2.02$ | $-1.248\cdot10^{-4}$ | $-1.751\cdot10^{-4}$ | $1.311\cdot10^{-4}$ | $-1.34$ |

The correlations of $E$ with M0.1, M0.5, M1, M2 on grid A are $0.88$, $0.76$, $0.90$, $0.90$: the five negative signs are one event. $\chi^2$ of the five residuals with their correlation matrix: $3.66$.

$E$, W1, all $N$ and all grids (measured $d_N$; predicted $\Delta_N$; the residual and its $z$ are the same for every $N$ by D6):

| grid | | 5,000 | 10,000 | 20,000 | 40,000 | 100,000 | sd | $z$ |
|---|---|---|---|---|---|---|---|---|
| A (known) | measured | $-1.143\cdot10^{-4}$ | $-1.083\cdot10^{-4}$ | $-6.52\cdot10^{-5}$ | $-6.51\cdot10^{-5}$ | $-2.63\cdot10^{-5}$ | $2.26\cdot10^{-5}$ | $-1.16$ |
| | predicted | $-8.80\cdot10^{-5}$ | $-8.20\cdot10^{-5}$ | $-3.89\cdot10^{-5}$ | $-3.88\cdot10^{-5}$ | $0$ | | |
| B | measured | $-3.96\cdot10^{-5}$ | $-3.36\cdot10^{-5}$ | $-3.7\cdot10^{-6}$ | $+2.94\cdot10^{-5}$ | $-1.41\cdot10^{-5}$ | $2.49\cdot10^{-5}$ | $-0.57$ |
| | predicted | $-2.54\cdot10^{-5}$ | $-1.95\cdot10^{-5}$ | $+1.04\cdot10^{-5}$ | $+4.35\cdot10^{-5}$ | $0$ | | |
| C | measured | $+6.09\cdot10^{-5}$ | $+5.73\cdot10^{-5}$ | $+2.02\cdot10^{-5}$ | $+2.06\cdot10^{-5}$ | $+3.38\cdot10^{-5}$ | $2.27\cdot10^{-5}$ | $+1.49$ |
| | predicted | $+2.71\cdot10^{-5}$ | $+2.34\cdot10^{-5}$ | $-1.37\cdot10^{-5}$ | $-1.33\cdot10^{-5}$ | $0$ | | |
| D | measured | $+4.42\cdot10^{-5}$ | $+4.00\cdot10^{-5}$ | $+6.36\cdot10^{-5}$ | $+4.87\cdot10^{-5}$ | $+4.02\cdot10^{-5}$ | $2.49\cdot10^{-5}$ | $+1.62$ |
| | predicted | $+3.9\cdot10^{-6}$ | $-2\cdot10^{-7}$ | $+2.34\cdot10^{-5}$ | $+8.4\cdot10^{-6}$ | $0$ | | |

All 24 rows, $z = (d_{100000} + m_0)/{\rm sd}$:

| grid | W1 $E$ | W1 M0.1 | W1 M0.5 | W1 M1 | W1 M2 | W2 $E$ |
|---|---|---|---|---|---|---|
| A | $-1.16$ | $-0.56$ | $-0.16$ | $-1.43$ | $-1.34$ | $-0.41$ |
| B | $-0.57$ | $+0.23$ | $-0.46$ | $-1.09$ | $-0.56$ | $+1.15$ |
| C | $+1.49$ | $+1.51$ | $+1.49$ | $+0.96$ | $+0.96$ | $-1.29$ |
| D | $+1.62$ | $+1.79$ | $+1.17$ | $+2.17$ | $+1.40$ | $+1.38$ |

Change of grid, $E$ at 40,000 zeros: $-6.51\cdot10^{-5}$ on A, and $+2.94\cdot10^{-5}$, $+2.06\cdot10^{-5}$, $+4.87\cdot10^{-5}$ on B, C, D (predicted $+4.35$, $-1.33$, $+0.84\cdot10^{-5}$, each $\pm2.3$ to $2.5\cdot10^{-5}$). A term that does not depend on the grid would give about $-6.5\cdot10^{-5}$ on all four.

## 4. Rules and verdict

- **R1 passed** (identity D6; the check recomputes $\Delta_N$ with its own estimators, agreement $7\cdot10^{-17}$).
- **R2 failed** (the decision rule as posed: all 24 rows within 2 sd and pooled $\chi^2 \le 36.415$). One row is outside: M1 on grid D at $+2.17$ sd. The pooled $\chi^2$ is $24.55$ on 24. The registration states that under the model this rule passes with probability $0.50$, the $\chi^2$ part alone with $0.95$.
- **R3 passed** (blind rows only): $\chi^2 = 20.89$ on 19 (limit $30.144$); mean $z$ of $E$, W1 on B, C, D $= +0.85$ with sd $0.57$. A grid-independent term of round 216's size would put that mean between $-1.2$ and $-2$.
- **R4 passed** (tail mass on the primes): mean $R_{100000}^2 - V = -4.7$, $-2.7$, $-8.8$, $-3.1\cdot10^{-7}$ on A, B, C, D, tolerance $2.5\cdot10^{-6}$.

**Verdict by the registered rule: "not explained"**, through one positive row on a blind grid. What the data say beyond the rule: the offset of round 216 has no systematic part. It is the aliased cross term of grid A; $60\,\%$ of it is fixed by the zeros 40,001 to 100,000 near $3\Omega$, $4\Omega$, $5\Omega$, the rest is $-1.16$ sd of the zeros beyond. The residual as a function of $N$ is constant (D6); as a function of the grid it is $-1.16$, $-0.57$, $+1.49$, $+1.62$ sd for $E$ on A, B, C, D.

**Open.** (a) The interleaved grids C and D lie at $+1.5$ sd in all five statistics, and M1 on D at $+2.17$; the blind $\chi^2$ is ordinary, so this is reported, not claimed. (b) At $N = 40{,}000$ and $100{,}000$ the mean of $R^2$ in W1 is below the exact tail mass on all four grids ($0.5$ to $2.3\,\%$), and at $100{,}000$ above it in W2 on all four; at smaller $N$ the sign is mixed, and each value is within the tolerance. Split by quarter of $\ln x$ (exploratory, after the run, four grids pooled, $N = 100{,}000$): $-0.05$, $-1.54$, $-0.07$, $-0.27\cdot10^{-6}$ against $V = 4.41\cdot10^{-5}$. Which assumption to test next: that the off-diagonal pairs of omitted zeros average to zero over a window of ln-length 9 (Montgomery's form factor equal to 1 beyond the Heisenberg time); a longer window or the same split at $N = 40{,}000$ would show whether the deficit follows $x$ or the window.

## 5. Validation

[r218_check.py](../r218_check.py) imports nothing from r218.py; 48 checks, all pass, 185 s. $c_1$ and $\sum1/|\rho|^4 = 7.420127287\cdot10^{-5}$ from mpmath and from the zeros (gap $6.7\cdot10^{-15}$); the zero list (count against the smooth counting function, two lists against each other); $g(y)$ written again in mpmath; the exact tail masses of all statistics ($6\cdot10^{-16}$); $C_{100000}(mh)$ by direct summation at all $20614 + 14873$ lags ($1.7\cdot10^{-14}$); $\psi$ from sympy primes for $x \le 9\cdot10^7$ on the four grids (relative $10^{-12}$); the zero sums by direct matrix evaluation on every 97th point ($2.8\cdot10^{-12}$); all 120 values $d_N$ and all $\Delta_N$ with estimators written again; $a^{\mathsf T}Ca$ of the 24 rows by direct correlation without FFT (relative $10^{-9}$); the variance formula against a Monte Carlo with a known band; the four rule outcomes. Code checks before the run: $\pi(10^9) = 50847534$, $\psi(10^6) = 999586.597$, grid A byte-identical to the stored grid of round 216, round 216's five differences to $10^{-11}$, its stored zero sum to $2.5\cdot10^{-12}$.

Run (each as `(ulimit -v 900000; timeout 1500 nice python3 ... > LOG 2>&1)`): `r218.py zeros <scratch>` (43 s), `r218.py alias <scratch>` (18 s), `r218.py sieve <scratch>` (69 s), `r218.py known <scratch>`, `r218.py primes <scratch>` (under 1 s each), then `r218_check.py <scratch>` (185 s). The comparison with round 216's stored arrays needs its scratch folder next to this one (`<scratch>/../r216`); without it those two lines are skipped.

## 6. Registration slips

- The verdict string printed by `r218.py primes` said "isolated fluctuation on grid A" for the case "R2 fails, R3 passes"; the row outside is on grid D. The string was reworded after the run; the JSON is otherwise identical (compared).
- Two tolerances of the check script were wrong on its first run and were changed: the constant $7.420127288\cdot10^{-5}$ is quoted to ten digits, so the test is $10^{-14}$, not $5\cdot10^{-15}$; and $g(y)/\sqrt y$ was tested against the zeros at the prime $y = 31$, where the truncated zero sum has the corner term above. That became check B4.
- R1 as coded in r218.py is an identity of the code itself; the independent content is check F2.
- The rows of grid A, W1 at $N = 5{,}000$ were asked for as blind; by D6 they are fixed by the known rows and the zeros, and the registration says so.
- No literature search this round (by instruction). The exact two-point function of the tail and the alias windows are stated as computed here, prior art not examined.

## 7. Lessons

- On a grid, the truncation error of a zero sum is not white. The cross term with the kept part lives in the omitted zeros near the multiples of $2\pi/h$; its sd has steps where a multiple is passed, and adding zeros elsewhere does not help.
- The two-point function of the omitted zeros needs no density model: the closed form for all zeros minus the kept ones gives it exactly, at every lag. The same trick gives the tail's anticorrelation along $x \to p^kx$.
- When a longer zero list exists, use it before modelling: 60,000 further zeros turned a $-2.0$ sd offset into a computed $-3.9\cdot10^{-5}$ plus $-1.16$ sd.
- Several statistics built from one $E$ on one grid are one draw (correlations $0.76$ to $0.90$). A rule "every row within 2 sd" on 24 rows passes only half the time under the model; state that probability in the registration, and prefer the pooled $\chi^2$ with the predicted covariance.
- A second grid with another step or an interleaved origin is an almost independent draw of the truncation error (largest correlation between grids $0.077$) at the price of one sieve pass.
