# From the zeros back to the coefficients: the explicit formula as an inverse problem (round 227, 23 December 2026)

> **In short:** The variance law of round 220 has a corner of size $-2\Lambda_f(n)/n$ at $\delta = n-1$, so the zeros carry the coefficients. Turned into a procedure: (1) a Gaussian explicit formula on the window $u < \ln 2$, where no prime sits, gives the class and the conductor to $10^{-7}$; (2) the same formula on $u \ge \ln 2$ is a linear system for $\Lambda_f(p^k)$, solved with error bars; (3) integrality of $a_p$ rounds the estimates, and each rounded prime is removed. On 14 blind zero lists to height 300 or 1000 (nine elliptic curves, two characters, Ramanujan's $\Delta$) every class, conductor and rank came out right and all 2865 claimed coefficients were correct; 400 to 560 zeros of a curve gave $a_p$ for the 170 to 180 primes up to 1013 to 1069. Three of six registered rules failed: one list was defective and was flagged, the recovered range varies from curve to curve, and one $z$-score exceeded its bound.

Registration: [round227.txt](../../../data/study/preregister/round227.txt), committed before the blind zero lists were made.
Code: [r227_rec.py](../r227_rec.py) (reconstruction; numpy and scipy only), [r227.py](../r227.py) (known objects, blind lists, scoring), [r227_check.py](../r227_check.py) (independent check).
Data: [r227_validate.json](../../../data/study/r227_validate.json), [r227_score.json](../../../data/study/r227_score.json), [r227_check.json](../../../data/study/r227_check.json).

Labels: **proved**, **heuristic**, **computed**, **classical (from memory)**: no source was opened in this round and no literature search was made. Everything called ours has the status "ours, prior art not checked".

## 1. Conventions

Analytic normalisation, critical line $\mathrm{Re}\,s = \tfrac12$, zeros $\rho = \tfrac12 + i\gamma$. $-L'/L(s) = \sum\Lambda_f(n)n^{-s}$ and $x_n = \Lambda_f(n)/\sqrt n$.

- Degree 1: $L(s,\chi)$, $\chi$ primitive mod $q$, parity $a$; completed function $(q/\pi)^{s/2}\Gamma((s+a)/2)L$; $\Lambda_f(p^j) = \chi(p)^j\ln p$. Zeta: $q = 1$, $a = 0$, with a pole.
- Degree 2, weight $k$, level $N$: completed function $(\sqrt N/2\pi)^s\Gamma(s + \tfrac{k-1}2)L$; $\Lambda_f(p) = a_p\ln p/p^{(k-1)/2}$ with $a_p$ the integer coefficient (for $k = 2$ the trace of Frobenius); good $p$: $\Lambda_f(p^j) = (\alpha^j + \beta^j)\ln p$ with $\alpha + \beta = a_p/p^{(k-1)/2}$, $\alpha\beta = 1$; $p \mid N$: $\Lambda_f(p^j) = (a_p/p^{(k-1)/2})^j\ln p$.
- Input: the ordinates $\gamma$ with $\vert\gamma\vert \le T$. A list with only $\gamma \ge 0$ is symmetric (self-dual object); a list with negative ordinates is complete (complex character). $\gamma = 0$ appears $r$ times ($r$ the order of the central zero).

## 2. The identity behind every estimator

**Step 1 (explicit formula with a test function; classical, from memory; derived again here).** Let $h$ be entire with Gaussian decay and $g(x) = \frac1{2\pi}\int h(r)e^{-irx}dr$. Integrate $\frac{\Lambda'}{\Lambda}(s)\,h((s-\tfrac12)/i)$ over the boundary of the strip $-1 \le \mathrm{Re}\,s \le 2$; use the functional equation on the left edge and move every term to the critical line:

$$\sum_\rho h(\gamma_\rho) = \bigl[h(\tfrac i2) + h(-\tfrac i2)\bigr]_{\text{pole}} + \frac1{2\pi}\int h(r)\bigl[\ln Q + \Phi_G(r)\bigr]dr - \sum_n\frac{\Lambda_f(n)\,g(\ln n) + \overline{\Lambda_f(n)}\,g(-\ln n)}{\sqrt n},$$

with $Q = q$, $\Phi_G(r) = -\ln\pi + \mathrm{Re}\,\psi(\tfrac{1/2 + a + ir}2)$ in degree 1 and $Q = N$, $\Phi_G(r) = -2\ln2\pi + 2\,\mathrm{Re}\,\psi(\tfrac k2 + ir)$ in degree 2 ($\psi$ the digamma function). The bracket with the pole is present for zeta only.

**Step 2 (Gaussian; proved from Step 1).** Take $h(r) = e^{-r^2/2\sigma^2}e^{iru}$. Then $g(x) = \kappa(x - u)$, $\kappa(t) = \frac\sigma{\sqrt{2\pi}}e^{-\sigma^2t^2/2}$, and

$$F(u) := \sum_\rho e^{-\gamma^2/2\sigma^2}e^{i\gamma u} = P(u) + \mathrm{Sm}(u) - \sum_n\bigl[x_n\,\kappa(u - \ln n) + \overline{x_n}\,\kappa(u + \ln n)\bigr],$$

$$\mathrm{Sm}(u) = \frac1\pi\int_0^\infty e^{-r^2/2\sigma^2}\cos(ru)\,[\ln Q + \Phi_G(r)]\,dr,\qquad P(u) = 2e^{1/8\sigma^2}\cosh\tfrac u2\ \text{(zeta)}.$$

The left side is a function of the zeros alone; the right side is a smooth term known up to the class and $\ln Q$, minus one Gaussian of width $1/\sigma$ at each $\ln p^k$ with height $x_{p^k}\kappa(0)$. The zeros are the Fourier transform of the prime powers: this duality is classical; the use below is ours.

**Step 3 (the cut at $T$; proved bound, heuristic size).** With $\sigma = T/c$ the omitted zeros change $F$ by at most $2\int_T^\infty e^{-r^2/2\sigma^2}dN(r) \approx 2\rho(T)\,\sigma e^{-c^2/2}/c$, $\rho$ the density of zeros; relative to $\kappa(0)$ this is about $5\rho\,e^{-c^2/2}/c$: $2\cdot10^{-8}$ for $c = 6$. Measured in the window of Step 4: $2\cdot10^{-9}$ to $9\cdot10^{-9}$ (computed). The cut is the only error of the method, and its size is read off the data.

## 3. The estimators

**Step 4 (class and conductor; proved up to the size of the cut).** On $0 \le u \le \ln 2 - 6/\sigma$ no prime power contributes: $F(u) = P(u) + \mathrm{Sm}(u)$ up to $e^{-18}$. For each class (zeta; degree 1 with $a = 0, 1$; degree 2 with $k = 2, 4, \ldots, 16$) one number, $\ln Q$, is fitted by least squares. The true class leaves a residual of $10^{-8}\kappa(0)$, every other class at least $10^{-2}\kappa(0)$ (computed, section 5): the shape of the smooth term for $u > 0$ is the Fourier transform of the gamma factor, a sum over the trivial zeros, and it differs from class to class at order 1. $N = \mathrm{round}(Q)$.
Two further routes, reported only: (i) the counting function, $N(t) = d\,\frac t{2\pi}\ln\frac t{2\pi e} + \frac t{2\pi}\ln Q + c_0$, least squares; $c_0 = \tfrac78$ for zeta, $\tfrac a4 - \tfrac18$ in degree 1, $\tfrac{k-1}4 - \tfrac r2$ in degree 2; (ii) the level of the variance sum $K$ at $\delta = 0.5$ (fact 2095, with the tail of the zero sum).

**Step 5 (coefficients; a linear Gaussian model, heuristic error bars).** On the grid $u \in [0.40, \ln(13T) - 5/\sigma]$, step $0.5/\sigma$, $c = 6$:

$$y(u) := \mathrm{Sm}(u) + P(u) - F(u) = \sum_{m = p^k \le 13T}x_m\,\kappa(u - \ln m) + \text{noise}.$$

The noise sd $\eta$ is the rms of $F - P - \mathrm{Sm}$ in the prime-free window (measured, no fit). Prior: $x_m$ centred with sd $\ln p/p^{j/2}$ (Sato-Tate: $a_p$ has variance 1 in analytic normalisation), times 1.5 for $j \ge 2$. The posterior mean and sd come from a QR factorisation of the ridge system. The white-noise model is conservative: the true noise lives at frequencies above $T$.

**Step 6 (rigidity: rounding and peeling; ours).** Weight $k$: $A_p = x_p\,p^{k/2}/\ln p$ is an integer with $\vert A_p\vert \le 2p^{(k-1)/2}$. Claimed when $\vert A_p - \mathrm{round}(A_p)\vert + 5\,\mathrm{sd}(A_p) < \tfrac12$. Degree 1: $\chi(p) = x_p\sqrt p/\ln p$ lies in $\{\pm1\}$ (symmetric list) or in the $\varphi(q)$-th roots of unity (complete list), $0$ allowed when $p \mid q$. A claimed prime fixes all its powers ($\alpha^j + \beta^j$ by the recurrence $t_j = a\,t_{j-1} - t_{j-2}$, or $a^j$ at a bad prime, which is known because $N$ is known); these columns leave the system and it is solved again. $P_{\rm rec}$ is the largest $P$ with every prime up to $P$ claimed.

**Step 7 (flags).** The reconstruction reports failure when: the structure residual exceeds $10^{-6}$; $Q$ is more than $0.1$ from an integer; a pole comes with $Q \ne 1$; a unique rounding violates the Hasse bound; an independent estimate of $x_{p^j}$ is more than 6 sd from the value forced by $a_p$; the prime-side residual exceeds 10 times the noise.

## 4. Linear against quadratic, and the resolution laws

**Step 8 (the variance sum is linear in the zeros; proved).** $K(\delta) = \sum_\rho\vert((1+\delta)^\rho - 1)/\rho\vert^2 = (y+1)c_1 - 2\sum_\rho y^\rho/(\rho(1-\rho))$, $y = 1+\delta$ (round 220, Step 5). It is quadratic in $w_\rho$ but a single sum over zeros: a linear functional of the zero measure with kernel $1/(s(1-s))$, the explicit formula for $S(y) = \sum_{n\le y}\Lambda_f(n)(y/n - 1) = y\int_1^y\psi_f(t)t^{-2}dt$. One derivative of $S(y)/y$ gives $\psi_f(y)/y^2$. So the corner of $K$ and the jump of $\psi_f$ are the same information: both use each zero through $y^{i\gamma}$, both need $\gamma$ to relative accuracy $1/(\gamma\ln n)$, neither uses a phase relation between two zeros. The quadratic route is a linear route with one more integration, that is, with a smoother test function. It is not a new channel.

**Step 9 (the corner estimator and its exact leakage; proved up to the conditional convergence of the density formula).** $K'' = K''_{\rm smooth} - 2\sum_m\frac{\Lambda_f(m)}m\delta(y - m)$, $K''_{\rm smooth}(y) = -2\sum_{\text{trivial zeros }s}y^{s-2}$ ($+\,2/y + 2/y^2$ for zeta). The second difference with step 1 integrates $K''$ against the hat function of half-width 1, which vanishes at $n \pm 1$: for the full sum $D_2(n) = K(n+1) - 2K(n) + K(n-1) = \mathrm{sm}_2(n) - 2\Lambda_f(n)/n$ exactly. With the sum cut at $T$ the omitted zeros have density $\rho(\gamma) - \frac1\pi\sum_mx_m\cos(\gamma\ln m)$ on each side; inserting this,

$$\mathrm{raw}(n) := -\tfrac n2\bigl[D_{2,T}(n) + \text{smooth tail} - \mathrm{sm}_2(n)\bigr] = \sum_m(\delta_{nm} + R_{nm})\Lambda_f(m),$$

$$R_{nm} = \frac n{\pi\sqrt m}\sum_{j=-1}^{1}c_j\sqrt{n+j}\,\Bigl[I\bigl(\ln\tfrac{n+j}m\bigr) + I\bigl(\ln((n+j)m)\bigr)\Bigr],\quad c = (1,-2,1),\quad I(\theta) = \int_T^\infty\frac{\cos\gamma\theta}{\gamma^2}d\gamma = \frac{\cos\theta T}T - \vert\theta\vert\bigl(\tfrac\pi2 - \mathrm{Si}(\vert\theta\vert T)\bigr).$$

$I(0) = 1/T$, so $R_{nn} = -2n/(\pi T)$ and $R_{n,n\pm1} = +n/(\pi T)$; all other entries are $O(n^2/(\vert m-n\vert T^2))$. Leading order:

$$\mathrm{raw}(n) - \Lambda_f(n) = -\frac n{\pi T}\bigl[2\Lambda_f(n) - \Lambda_f(n-1) - \Lambda_f(n+1)\bigr]:$$

the cut hat function is a blurred hat, and the estimator returns the coefficient minus $n/(\pi T)$ times its discrete Laplacian. Error exponents $a = 1$ in $n$ and $b = 1$ in $T$, constant $1/\pi$ times the size of the Laplacian (about $2\ln n$ for a prime between two composites). The term $2\Lambda_f(n)/(\pi T)$ of round 220 is the diagonal of $R$. Inverting $I + R$ on $n \le 48$ removes the first order.

**Step 10 (the raw linear estimator; heuristic).** $\psi_f(n+\tfrac12) - \psi_f(n-\tfrac12)$ from the explicit formula cut at $T$ uses a box in place of the hat. Its kernel in $\ln y$ is the Dirichlet kernel: a prime power $m$ leaks with weight about $n/(\pi T\vert m-n\vert)$, to all distances. Same exponents $(1,1)$, longer range, a logarithm more.

**Step 11 (the Gaussian has a threshold, not a power law; heuristic + computed).** In Step 5 the error of an isolated $x_p$ is $\eta$ divided by the root of the number of grid points under one Gaussian: $10^{-9}$, independent of $p$. It stays there until the primes crowd inside one kernel width and the system loses rank. For free real amplitudes a band $[-T, T]$ carries $T/\pi$ numbers per unit of $u$ (Nyquist); the prime powers have density $e^u/u$ at $u = \ln P$, so stable linear recovery ends near $\pi(P) = T/\pi$. Rounding and peeling go beyond it: below the front everything is exact, and the front prime has to be separated only from what lies above it. The front stops at the first pair of twin primes $(p, p+2)$ that cannot be split. Computed: a pair is split iff $2T/p > \tau$, with $\tau$ between $0.55$ and $0.75$ for integer $a_p$ of weight 2 and between $0.27$ and $0.31$ for values $\pm1$ ($c = 6$, zeros in double precision). Hence

$$P(T) = \text{the last prime before the first twin pair above } 2T/\tau \approx 2.7\,T \text{ to } 3.7\,T \quad(\text{weight 2}),$$

registered as the same for every curve. The blind run refuted that part: the stopping pair depends on the object (section 6). For higher weight the tolerance $p^{-k/2}\ln p$ on $x_p$ falls below the noise first: $P$ is then set by precision, $p^{k/2}/\ln p < 1/(10\,\mathrm{sd}(x_p))$.

## 5. Known objects (computed, before registration)

`r227.py validate`, 37 of 37 checks. $c = 6$. "rms" is the structure residual of the true class relative to $\kappa(0)$, "next" that of the best wrong class; $d$, $\ln Q$, $c_0$ are from the counting function; "claimed" counts primes with a unique rounding; no claim was wrong.

| object | $T$ | zeros | $Q$ recovered | rms | next | $d$ (count) | $\ln Q$ (count) | $c_0$ | $\ln Q$ from $K$ | $\ln Q$ true | claimed | $P_{\rm rec}$ | $\chi^2$/dof | max $\vert z\vert$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zeta | 300 | 138 | 1.00000000 | $2.9\cdot10^{-9}$ | 0.074 | 1.0005 | $-0.00003$ | 0.876 | 0.00004 | 0 | 331 | 2221 | 0.85 | 3.65 |
| 11a | 300 | 388 | 10.99999997 | $8.0\cdot10^{-9}$ | 0.037 | 1.9992 | 2.39787 | 0.250 | 2.39784 | 2.39790 | 172 | 1021 | 0.63 | 2.85 |
| 11a | 1000 | 1678 | 10.99999997 | $5.2\cdot10^{-9}$ | 0.011 | 1.9997 | 2.39790 | 0.252 | 2.39791 | 2.39790 | 389 | 2683 | 0.39 | 2.63 |
| 37a | 300 | 446 | 36.99999990 | $8.6\cdot10^{-9}$ | 0.037 | 1.9997 | 3.61101 | $-0.254$ | 3.61097 | 3.61092 | 172 | 1021 | 0.27 | 2.41 |
| $\chi_{-4}$ | 300 | 203 | 3.99999999 | $4.2\cdot10^{-9}$ | 0.024 | 1.0012 | 1.38626 | 0.129 | 1.38626 | 1.38629 | 301 | 1993 | 0.85 | 3.26 |
| $\chi_5(2,\cdot)$, complex | 300 | 427 | 4.99999999 | $4.4\cdot10^{-9}$ | 0.024 | 0.9999 | 1.60943 | 0.125 | 1.60938 | 1.60944 | 301 | 1993 | 0.25 | 2.15 |
| $\chi_{29}(2,\cdot)$, complex | 300 | 595 | 28.99999995 | $5.8\cdot10^{-9}$ | 0.024 | 1.0010 | 3.36727 | 0.126 | 3.36724 | 3.36730 | 205 | 1259 | 0.32 | 2.33 |
| weight 16, level 1 | 300 | 277 | 1.00000000 | $6.3\cdot10^{-9}$ | 0.014 | 1.9787 | 0.00784 | 3.445 | n/a | 0 | 4 | 7 | 0.07 | 1.62 |

- Three routes to the conductor: the Gaussian window ($10^{-8}$ relative), the counting function ($3\cdot10^{-5}$ in $\ln Q$ for weight 2; worse for weight 16, where the $1/t$ terms of the gamma factor are not in the three-term model), the level of $K$ at $\delta = 0.5$ ($5\cdot10^{-5}$). The constant $c_0$ shows the class: $0.876$ (zeta, $\tfrac78$), $0.25$ (weight 2), $-0.25$ (weight 2, $r = 1$), $0.125$ (odd character).
- Zeta: 138 zeros give $\Lambda(p) = \ln p$ for the 331 primes to 2221: more coefficients than zeros, because each is one bit.
- The front on 11a and 37a (Step 11): 108 primes at $T = 160$, 108 and 115 at 200, 172 at 300, 205 at 450, 284 at 600 (scratch run before registration, not kept in a JSON); $T/\pi$ is 51, 64, 95, 143, 191.
- Controls on 11a ($T = 300$): zero 10 removed: residual $6.0\cdot10^{-2}$, flagged; the zero nearest $T/2$ removed: $7.7\cdot10^{-4}$, flagged; 11a and 37a merged: $0.37$, flagged; zero 10 moved by $10^{-4}$: $2.3\cdot10^{-6}$, flagged; the zero nearest $0.95T$ removed: $1.0\cdot10^{-8}$, not flagged (its weight is $e^{-16}$), 170 primes still claimed.

Corner route against the linear route (zeta, $T = 300$; errors of $\Lambda(n)$):

| $n$ | $\Lambda(n)$ | raw corner | predicted $R\Lambda$ | corner with $(I+R)^{-1}$ | raw linear |
|---|---|---|---|---|---|
| 2 | 0.69315 | $-0.00066$ | $-0.00061$ | $-0.00006$ | $+0.01480$ |
| 3 | 1.09861 | $-0.00233$ | $-0.00245$ | $+0.00016$ | $+0.00782$ |
| 5 | 1.60944 | $-0.01359$ | $-0.01330$ | $-0.00028$ | $-0.02633$ |
| 6 | 0 | $+0.02321$ | $+0.02270$ | $+0.00062$ | $-0.02815$ |
| 7 | 1.94591 | $-0.02487$ | $-0.02408$ | $-0.00075$ | $+0.03064$ |
| 11 | 2.39790 | $-0.05427$ | $-0.05650$ | $+0.00142$ | $-0.03166$ |

At $n = 6$, where $\Lambda = 0$, the raw corner estimator returns $+0.023 = (6/300\pi)(\ln5 + \ln7)$: the leak of the two neighbours. The Gaussian route has error $10^{-9}$ at all these $n$.

## 6. The blind run (computed; registered rules)

Lists made by `r227.py blind-make` after the registration commit; reconstruction by `r227_rec.py` without the key; scoring by `r227.py score`; independent check `r227_check.py post` (own point counts by Legendre symbols, own $\tau$, own character values, own functional for $N$ and $a_2$): 88 of 89 checks, the one failure being the count of obj05 below.

| list | object (key) | $T$ | zeros | $N$ true | $Q$ recovered | class recovered | $r$ true / found | claimed | wrong | $P_{\rm rec}$ | $d$ (count) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| obj01 | 14a1 | 300 | 400 | 14 | 14.0000000 | degree 2, weight 2 | 0 / 0 | 172 | 0 | 1021 | 2.0001 |
| obj02 | 26a1 | 300 | 429 | 26 | 25.9999999 | degree 2, weight 2 | 0 / 0 | 170 | 0 | 1013 | 1.9987 |
| obj03 | 43a1 | 300 | 453 | 43 | 42.9999999 | degree 2, weight 2 | 1 / 1 | 170 | 0 | 1013 | 1.9985 |
| obj04 | 15a1 | 300 | 403 | 15 | 15.0000000 | degree 2, weight 2 | 0 / 0 | 180 | 0 | 1069 | 1.9995 |
| obj05 | $\chi_{19}(7,\cdot)$, complex, even | 300 | 553 | 19 | 18.9998876 | degree 1, even | 0 / 0 | 108 | 0 | 593 | 0.9624 |
| obj06 | 26b1 | 300 | 429 | 26 | 25.9999999 | degree 2, weight 2 | 0 / 0 | 172 | 0 | 1021 | 2.0020 |
| obj07 | 15a1 | 1000 | 1727 | 15 | 15.0000000 | degree 2, weight 2 | 0 / 0 | 462 | 0 | 3271 | 1.9999 |
| obj08 | 53a1 | 300 | 463 | 53 | 52.9999998 | degree 2, weight 2 | 1 / 1 | 180 | 0 | 1069 | 2.0007 |
| obj09 | 14a1 | 1000 | 1716 | 14 | 14.0000000 | degree 2, weight 2 | 0 / 0 | 389 | 0 | 2683 | 2.0000 |
| obj10 | 389a1 | 300 | 558 | 389 | 388.9999987 | degree 2, weight 2 | 2 / 2 | 170 | 0 | 1013 | 1.9993 |
| obj11 | 17a1 | 300 | 409 | 17 | 17.0000000 | degree 2, weight 2 | 0 / 0 | 180 | 0 | 1069 | 1.9983 |
| obj12 | Kronecker $(24/\cdot)$, even | 300 | 289 | 24 | 24.0000000 | degree 1, even | 0 / 0 | 331 | 0 | 2221 | 1.0006 |
| obj13 | $\Delta$ (weight 12) | 300 | 277 | 1 | 1.0000000 | degree 2, weight 12 | 0 / 0 | 9 | 0 | 23 | 1.9860 |
| obj14 | 19a1 | 300 | 415 | 19 | 19.0000000 | degree 2, weight 2 | 0 / 0 | 172 | 0 | 1021 | 2.0009 |

2865 claimed coefficients, none wrong. For $\Delta$ the nine values $\tau(2), \ldots, \tau(23)$ came out exactly ($\tau(23) = 18643272$), from 277 zeros, with the weight found, not given.

**obj05 was flagged, and the flag was right (post hoc).** Structure residual $3.4\cdot10^{-5}$ against the limit $10^{-6}$; $Q = 18.99989$. After the scoring the list was recomputed with a finer subdivision in PARI (`lfunzeros(L, 300, 32)`): the registered list lacks two zeros, a close pair at $\gamma = -195.634$ and $-195.581$ (distance $0.053$), which `lfunzeros` with its default subdivision had skipped. The procedure had therefore detected a defect of its input that the generator did not know about. On the repaired list (555 zeros; not a registered result): residual $5.1\cdot10^{-9}$, $Q = 18.99999997$, no flag, 205 claimed (the calibration value), none wrong, $P_{\rm rec} = 1259$ ([r227_posthoc.json](../../../data/study/r227_posthoc.json)). The 108 claims made on the defective list were all correct.

**Controls.** ctrl1 (10th zero of 14a1 removed): residual $6.1\cdot10^{-2}$, flagged. ctrl2 (zero nearest $T/2$ removed): $7.9\cdot10^{-4}$, flagged. ctrl3 (14a1 and 26a1 merged): $0.37$, flagged. Reported only: ctrl4 (zero nearest $0.95T$ removed): not flagged, as predicted, 170 claimed; ctrl5 (10th zero moved by $10^{-4}$): $2.2\cdot10^{-6}$, flagged, and the powers of 2 disagree with $a_2$ by 11 and 17 sd.

**Corner route on the nine blind curves** (RMS over the curves of the error of $\Lambda_f(n)$):

| $n$ bin | 2-3 | 4-5 | 6-8 | 9-12 | 13-17 | 18-24 | 25-32 | 33-40 |
|---|---|---|---|---|---|---|---|---|
| raw corner, $T = 300$ | 0.00527 | 0.0157 | 0.0255 | 0.0377 | 0.0519 | 0.0730 | 0.120 | 0.139 |
| predicted $R\Lambda$ | 0.00527 | 0.0157 | 0.0255 | 0.0376 | 0.0519 | 0.0728 | 0.120 | 0.140 |
| corner with $(I+R)^{-1}$ | 0.000094 | 0.00012 | 0.00039 | 0.00047 | 0.00088 | 0.0020 | 0.0048 | 0.0064 |
| raw linear | 0.0161 | 0.0126 | 0.0277 | 0.0432 | 0.0781 | 0.111 | 0.127 | 0.211 |

| $T$ ($n = 2..12$) | 150 | 170 | 190 | 210 | 230 | 250 | 275 | 300 |
|---|---|---|---|---|---|---|---|---|
| raw corner | 0.0554 | 0.0492 | 0.0420 | 0.0383 | 0.0356 | 0.0329 | 0.0290 | 0.0273 |
| predicted $R\Lambda$ | 0.0555 | 0.0491 | 0.0418 | 0.0383 | 0.0356 | 0.0329 | 0.0291 | 0.0273 |
| corner with $(I+R)^{-1}$ | 0.00084 | 0.00071 | 0.00086 | 0.00047 | 0.00046 | 0.00029 | 0.00029 | 0.00036 |
| raw linear | 0.0849 | 0.0753 | 0.0641 | 0.0720 | 0.0533 | 0.0427 | 0.0558 | 0.0311 |

Exponents: $a = 1.163$ (the matrix $R$ with the true coefficients gives $1.164$), $b = 1.031$ ($1.028$); regression of the actual raw error on $R\Lambda$: $0.9973$, correlation $0.9993$ (351 points). Raw linear route: $a = 1.06$, $b = 1.21$, errors 1 to 3 times larger and irregular in $T$.

**Rules.**

| Rule | Outcome |
|---|---|
| R1 class, conductor ($\vert Q - N\vert < 0.1$), central order, 14 lists | passed (14 of 14; largest $\vert Q - N\vert$: $1.1\cdot10^{-4}$ on the defective list, $1.3\cdot10^{-6}$ otherwise) |
| R2 no wrong claim; counts at least 138 / 312 / 241 / 164 / 5 | **failed**: no wrong claim among 2865, but obj05 has 108 claims against 164 (defective list; 205 on the repaired list, post hoc) |
| R2b $P_{\rm rec} = 1021$ on at least 7 of 9 curves at $T = 300$ and $2683$ on both at $T = 1000$ | **failed**: 1021 on 3, 1013 on 3, 1069 on 3; at $T = 1000$: 2683 and 3271 |
| R3 pooled $\chi^2$/dof in $[0.15, 1.3]$, max $\vert z\vert \le 4.5$ | **failed** on the maximum: $\chi^2$/dof $= 0.516$ over 3509 entries, max $\vert z\vert = 4.63$ ($\Delta$, $n = 911$; also $4.61$ and $4.55$ at $919$, $907$) |
| R4 corner law: $a \in [0.7, 1.5]$, $b \in [0.8, 1.25]$, regression in $[0.9, 1.1]$, correlation $\ge 0.8$ | passed ($1.163$, $1.031$, $0.9973$, $0.9993$) |
| R5 ctrl1-3 flagged, no genuine list flagged | **failed** formally: the three controls are flagged; obj05 is flagged too, and it was in fact defective |

What the failures say.

1. R2b: the registered statement "the front stops at the same prime for every curve" is false. The stop is at a twin pair in all five distinct cases (before $(1019, 1021)$, $(1031, 1033)$, $(1091, 1093)$ with $1087$, $(2687, 2689)$, $(3299, 3301)$), with $2T/p$ between $0.55$ and $0.74$ there, inside the registered range of $\tau$; but which pair stops the front depends on the coefficients. The calibration on two curves gave 1021 twice by chance. The assumption that failed: that the posterior sd at the front depends on the prime positions only. It does, but the claim rule also contains $\vert A - \mathrm{round}(A)\vert$, which is the actual error, and that is object-dependent. Next: state the law as a range, $P(T) \in [2T/0.75, 2T/0.55]$ up to the next twin pair, and test it at more heights.
2. R3: the three largest $z$ sit on $\Delta$ at $n = 907, 911, 919$, in the unresolved zone above the front, where the posterior is close to the prior. The pooled mean square ($0.52$) says the error bars are conservative on average; the tail beyond 4.5 sd says they are not Gaussian there. The assumptions to break next: white noise (the true noise has frequencies above $T$ only) and a Gaussian prior for a bounded coefficient.
3. R5 and R2: one cause, the defective list. The lesson is about the generator: PARI's `lfunzeros` with default subdivision can skip a close pair, and the structure residual is a test for it.

## 7. Registration slips

1. The scoring code for R2b was written after the registration (the rule itself was registered).
2. The first run of `score` stopped on a key error (the key of $\Delta$ holds $\tau(p)$ for $p \le 3000$, the reconstruction has unknowns to 3900); the scoring now skips entries beyond the key. No rule changed.
3. The complex blind character was generated with two zeros missing (above). The registered list was scored as it was.
4. The registration says "seen on 11a and 37a" for the front at other heights; those numbers come from a scratch scan and are not in a JSON file.
5. The prediction for the real character (301) was taken from $\chi_{-4}$; the blind one gave 331, the value seen for zeta. Rule unaffected.
6. The first version of the deconvolution set the noise level from the fit residual and gave only 12 to 19 primes at $T = 300$; the noise is now measured in the prime-free window. This was before registration.

## 8. What is classical and what is ours

- Classical (from memory, not re-read): the explicit formula with a test function (Riemann, Guinand, Weil); the picture of zeros and prime powers as Fourier duals; computing $a_p$ or testing modularity from zeros or from the functional equation is known in several forms (for instance the numerical checks of the functional equation in PARI and in Rubinstein's lcalc; "an L-function is determined by finitely many coefficients"). Whether this exact procedure exists in print was not checked.
- Ours, prior art not checked: (i) the prime-free window $u < \ln 2$ as a one-parameter test for class and conductor, with separation $10^{-8}$ against $10^{-2}$; (ii) the Bayesian deconvolution with rounding and peeling, and its measured range ($a_p$ for 170 to 180 primes from 400 to 560 zeros; beyond the Nyquist count $T/\pi$ by a factor 1.2 to 2.1); (iii) the stop of the front at twin primes; (iv) the leakage matrix $R$ of the cut variance sum, with the discrete-Laplacian law at first order (regression $0.997$, correlation $0.999$ on blind curves); (v) the statement that the variance route is a linear route with a triangular test function.

## 9. Verdict

The zeros determine the object in a usable way. From the ordinates up to 300 alone: class, weight and conductor to seven digits, the rank from the list, and every $a_p$ up to about $3.4\,T$ for a curve, with no wrong value among 2865 on blind lists. The corner of the variance law does carry $\Lambda_f(n)$, but as an estimator it is the linear explicit formula with a triangular kernel: its raw error is $-(n/\pi T)$ times the discrete Laplacian of $\Lambda_f$, exponents $(1, 1)$, against $10^{-9}$ for the Gaussian kernel below its threshold. The resolution law in its sharp registered form (one $P(T)$ for all curves) failed; what stands is: the range ends at a twin pair with $2T/p$ between $0.55$ and $0.75$. Open: a derivation of $\tau$; the law at $T$ beyond 1000; zeros given to fewer digits (a zero moved by $10^{-4}$ is already flagged, so $\tau$ and the flag threshold must be restated as functions of the precision); a noise model with the right spectrum.

## Validation

```
S=<scratch dir>          # the known-object zeros of 11a, 37a are read from the path ZCACHE in r227.py
python3 writeup/code/study/r227.py validate $S          # 1.5 min; 37 checks, ends in PASS
python3 writeup/code/study/r227_check.py selftest $S    # 5 s; 10 checks
python3 writeup/code/study/r227.py blind-make $S        # 4.5 min (PARI; two curves to height 1000); runs once
python3 writeup/code/study/r227.py rec-all $S           # 1.5 min; no PARI, no key
python3 writeup/code/study/r227.py score $S             # 20 s; exit status 1 (R2, R2b, R3, R5 fail)
python3 writeup/code/study/r227_check.py post $S        # 40 s; 88 of 89, exit status 1
```
