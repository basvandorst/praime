# RH as positivity of the prime covariance, and what finite matrices pin (round 215, 22 Dec 2026)

Registration: [round215.txt](../../../data/study/preregister/round215.txt) (committed before the counterfactual and pinning runs; the proof, the sup table and the unperturbed spectra came first, as the registration says). Code: [r215.py](../r215.py) (`base`: [r215_base.json](../../../data/study/r215_base.json); `rules`: [r215.json](../../../data/study/r215.json)), independent check [r215_check.py](../r215_check.py) ([r215_check.json](../../../data/study/r215_check.json), 70 checks). Earlier rounds: [BACKGROUND_22DEC.md](BACKGROUND_22DEC.md) (213), [ECHO_SIEVE_22DEC.md](ECHO_SIEVE_22DEC.md) (202), [PLACES_22DEC.md](../bootstrap/PLACES_22DEC.md) (203).

Status: R1–R5, R7–R10 passed; R6 failed in clause (c) on one grid (section 6). Labels: **proved**, **literature**, **computed**, **heuristic**.

**In short.** With $g(y) = \sum_{n \le y}\Lambda(n)(y/n - 1) - y\ln y + (1+\gamma)y - \ln 2\pi + T(y)$ and $c_1 = 2 + \gamma - \ln 4\pi$: (1) RH holds if and only if $v \mapsto g(e^{\lvert v\rvert})e^{-\lvert v\rvert/2}$ is of positive type, if and only if $g(y) \le c_1\sqrt y$ for all $y \ge 1$; the $2\times2$ matrices suffice. (2) Up to $10^8$ the ratio $g/(c_1\sqrt y)$ stays in $[-0.491, 0.535]$ away from $y = 1$. (3) The $N \times N$ matrices have smallest eigenvalue of order $10^{-3}$, not exponentially small, so they pin the weight of the prime 2 only to $5\cdot10^{-8}$ at $y = 10^8$, against $10^{-21}$ at support 6 for Weil's form. (4) Positivity pins $B$ from both sides, $A$ and $T$ from below only. (5) Chebyshev's identity and Stirling give a zero-free sum rule that fixes $A$ and $B$ but not $T$; the rule of round 213 needs the functional equation.

## 1. The equivalence

Notation: $L(y) = \sum_{n \le y}\Lambda(n)(y/n - 1)$, $T(y) = \sum_{j \ge 1} y^{-2j}/(2j(2j+1))$, $B = 1 + \gamma$, $A = -\ln 2\pi$, $g = L - y\ln y + By + A + T$ on $y \ge 1$, $c(v) = g(e^{\lvert v\rvert})e^{-\lvert v\rvert/2}$ for real $v$, $c(0) = g(1) = c_1 = 0.0461914$.

**Inputs.**

- (E) **proved**, no hypothesis ([D_delta_proof.md](D_delta_proof.md), step 2): for $y \ge 1$, $g(y) = \sum_\rho y^\rho/(\rho(1-\rho))$, absolutely convergent, zeros with multiplicity. In particular $c_1 = \sum_\rho 1/(\rho(1-\rho))$.
- (M) **proved**, by termwise integration, for $\operatorname{Re} s > 1$:
$$F(s) := \int_1^\infty g(y)\,y^{-s-1}dy = -\frac{\zeta'}{\zeta}(s)\frac{1}{s(s-1)} - \frac{1}{(s-1)^2} + \frac{B}{s-1} + \frac{A}{s} + \sum_{j\ge1}\frac{1}{2j(2j+1)(s+2j)} .$$
($\int_n^\infty (y/n - 1)y^{-s-1}dy = n^{-s}/(s(s-1))$; $\int_1^\infty y\ln y\,y^{-s-1}dy = (s-1)^{-2}$.) The right side is meromorphic in $\mathbb C$, regular at $s = 1$, with a simple pole of residue $m_\rho/(\rho(1-\rho)) \ne 0$ at every zero $\rho$.
- (L) **literature** (Landau's lemma, e.g. Montgomery–Vaughan, *Multiplicative Number Theory I*, Lemma 15.1; quoted from memory): if $f \ge 0$ on $[1, \infty)$ and $\int_1^\infty f(y)y^{-s-1}dy$ converges for $\operatorname{Re} s > \sigma_1$ and continues analytically to a neighbourhood of the real segment $(\sigma_0, \sigma_1]$, then it converges for $\operatorname{Re} s > \sigma_0$.
- (R) **literature**: $\zeta(s) \ne 0$ for real $0 < s < 1$ (from $(1 - 2^{1-s})\zeta(s) = \sum (-1)^{n-1}n^{-s} > 0$).

**Theorem 1.** The following are equivalent.

1. RH (all non-trivial zeros on the line; they need not be simple).
2. $c$ is of positive type on $\mathbb R$: every matrix $[c(v_i - v_j)] = [c(\ln(y_i/y_j))]$ is positive semi-definite.
3. Every $2 \times 2$ such matrix is positive semi-definite: $\lvert g(y)\rvert \le c_1\sqrt y$ for all $y \ge 1$.
4. $g(y) \le c_1\sqrt y$ for all $y \ge 1$.
4′. $g(y) \ge -c_1\sqrt y$ for all $y \ge 1$.
5. $g(y) = O(y^{1/2+\epsilon})$ for every $\epsilon > 0$.

Proof (**proved**, given (E), (M), (L), (R)).

- $1 \Rightarrow 2$. Under RH, $\rho = \tfrac12 + i\gamma$, $\rho(1-\rho) = \lvert\rho\rvert^2 > 0$, and by (E) $c(v) = \sum_\rho e^{i\gamma v}/\lvert\rho\rvert^2$ for $v \ge 0$. The zeros come in conjugate pairs, so the sum is real and even and the formula holds for all $v$: $c$ is the Fourier transform of the finite positive measure $\mu = \sum_\rho\lvert\rho\rvert^{-2}\delta_\gamma$ (mass $c_1$). Multiplicities only change the weights.
- $2 \Rightarrow 3$: the matrix on $\{0, v\}$. $3 \Rightarrow 4, 4'$ and $3 \Rightarrow 5$: trivial.
- $5 \Rightarrow 1$. If $g = O(y^{1/2+\epsilon})$, the integral in (M) converges absolutely and is analytic in $\operatorname{Re} s > \tfrac12 + \epsilon$. It equals the right side for $\operatorname{Re} s > 1$, hence everywhere in that half-plane; the right side has a pole at every zero; so no zero has real part above $\tfrac12 + \epsilon$. This uses no oscillation theorem.
- $4 \Rightarrow 1$. $f = c_1\sqrt y - g \ge 0$ has transform $c_1/(s - \tfrac12) - F(s)$, analytic on the real segment $(\tfrac12, \infty)$ by (M) and (R). By (L) the integral converges for $\operatorname{Re} s > \tfrac12$, so $F$ is analytic there: no zeros. $4' \Rightarrow 1$ in the same way. $\blacksquare$

**Corollary (dichotomy; proved).** $\limsup_{y\to\infty} g(y)/\sqrt y$ is either $c_1 = 2 + \gamma - \ln 4\pi$ (RH) or $+\infty$ (not RH). Under RH, $c$ is an absolutely convergent trigonometric series, hence almost periodic (Bohr): $c(\tau) > c_1 - \epsilon$ for arbitrarily large $\tau$; no linear independence is needed. If the limsup is finite, $g \le K\sqrt y$ for $y \ge y_0$ and the argument of $4 \Rightarrow 1$ applies with $K$. So the constant in 4 cannot be lowered on any half-line, and no constant works without RH. The value $-c_1$ on the other side is approached only if all $\cos(\gamma v)$ can be near $-1$ together (true under linear independence; not claimed).

Remarks.
- "$c(y_i/y_j)$ is the $\ln$-mean covariance of $E(x) = (\psi(x) - x)/\sqrt x$" needs RH and simple zeros (round 202). Theorem 1 does not use that reading.
- Each entry needs only the primes up to $y_i/y_j$, in closed form.
- Under RH more inequalities hold for free, e.g. Krein's $\lvert c(u) - c(v)\rvert^2 \le 2c_1(c_1 - c(u - v))$.

**What is in print** (three web searches on 22–23 Dec 2026; result pages and abstracts only, no paper read in full).
- The direction RH $\Rightarrow \lvert G(x) - \ln 2\pi\rvert \le 0.0462\sqrt x$ is equation (I.4) of the exposition read in [ALPOGE_ZETA_22DEC.md](../reading/ALPOGE_ZETA_22DEC.md); $G$ there is our $g + \ln 2\pi - T$. Its Step 1 (a bound $G \le x^\theta$ on windows $[Y, Y^{3/2}]$ for arbitrarily large $Y$ gives a zero-free half-plane) is far stronger than our $5 \Rightarrow 1$ and $4 \Rightarrow 1$, which need the bound for all $y$. So the equivalence $1 \Leftrightarrow 3 \Leftrightarrow 4$ is a corollary of known statements; we did not find it stated with the sharp constant as a criterion. The constant $\sum_\rho 1/(\rho(1-\rho)) = 2 + \gamma - \ln 4\pi$ is classical (it appears in Ramanujan's and Nicolas–Robin's RH-equivalent limsup statements for $\sigma(n)$; Lagarias's survey of Euler's constant, arXiv 1303.1856, search summary).
- Positive-type formulations: Weil's criterion (Weil 1952; Yoshida 1992; Bombieri 2000); closest to ours, M. Suzuki, *Aspects of the screw function corresponding to the Riemann zeta function* (arXiv 2206.03682) and *The screw line of the Riemann zeta-function* (arXiv 2209.04658): RH if and only if an explicit function built from the primes, with zero side $\sum_\gamma (e^{i\gamma t} - 1)/\gamma^2$, is a screw function (abstract and search summary only). Our $c$ is the bounded cousin with weights $1/\lvert\rho\rvert^2$: Weil's form on the translates of $e^{-x/2}\mathbf 1_{x > 0}$. **Status: classical in substance; the packaging "RH $\Leftrightarrow$ the $2\times2$ minors $\Leftrightarrow$ one one-sided inequality with the constant $c_1$" not found, prior art not excluded.**

## 2. How close $c/c_1$ comes to $\pm1$ up to $10^8$ (computed)

Sieve to $10^8$ ($\psi(10^8) = 99998242.7966$), long-double running sums. Between consecutive prime powers $g$ is smooth and $c$ has at most one stationary point, a maximum, at the root of $y(S_1 + B - 2 - \ln y) + S_0 - A = 0$ ($S_1 = \sum\Lambda(n)/n$, $S_0 = \psi$; $T$ neglected in the location above $y = 60$); minima are at prime powers. Both were evaluated for every interval. Near $y = 1$: $c/c_1$ falls from $1$ to $-0.209$ at $y = 1.1648$.

| range | $\max c/c_1$ | at $y$ | $\min c/c_1$ | at $y$ |
|---|---|---|---|---|
| $[2, 10]$ | 0.2938 | 5.9464 | $-0.4540$ | 3 |
| $[10, 10^2]$ | 0.3552 | 34.4896 | $-0.3766$ | 17 |
| $[10^2, 10^3]$ | 0.3934 | 208.1148 | $-0.4188$ | 103 |
| $[10^3, 10^4]$ | 0.4043 | 3099.7135 | $-0.3438$ | 9413 |
| $[10^4, 10^5]$ | 0.3581 | 11016.0087 | $-0.3774$ | 56519 |
| $[10^5, 10^6]$ | 0.3926 | 164922.3234 | $-0.4910$ | 319439 |
| $[10^6, 10^7]$ | 0.3977 | 5604380.3014 | $-0.3795$ | 6862369 |
| $[10^7, 10^8]$ | 0.5346 | 34186454.4254 | $-0.4006$ | 39226493 |

Records on $[2, 10^8]$: $+0.5346$ at $y = 34{,}186{,}454.43$ and $-0.4910$ at the prime $319{,}439$. All 16 values agree with the sum over 40,000 zeros to $1.4\cdot10^{-4}$ (the minima sit on corners, where the zero sum converges slowly). First local extrema: min $-0.2089$ (1.1648), max $0.1415$ (1.5905), min $-0.3752$ (2), max $0.2230$ (2.4478), min $-0.4540$ (3), max $0.1842$ (3.5975), min $-0.0457$ (4), max $0.0672$ (4.2982), min $-0.4533$ (5), max $0.2939$ (5.9344), min $-0.4418$ (7). Under RH with simple zeros the mean square of $c$ is $\sum_\rho\lvert\rho\rvert^{-4} = 7.42\cdot10^{-5}$ (Parseval for an almost periodic function; the value **computed** from 40,000 zeros), a standard deviation of $0.186\,c_1$: the records are at 2.9 and 2.6 standard deviations, $c_1$ itself at 5.4. The approach to the supremum is slow.

## 3. The finite matrices (computed; explained by the zeros)

$M(h, N) = [c((i-j)h)]_{i,j < N}$, Toeplitz; $h \in \{0.05, 0.1, 0.2, \tfrac14\ln 2\}$, $N \le N_{\max} = 369, 185, 93, 107$ ($e^{(N-1)h} \le 10^8$). Float64 throughout: no eigenvalue is small (condition numbers 84 to 797).

| $N$ | $h = 0.05$ | $h = 0.1$ | $h = 0.2$ | $h = \tfrac14\ln 2$ |
|---|---|---|---|---|
| 2 | $4.17\cdot10^{-2}$ | $3.93\cdot10^{-2}$ | $3.79\cdot10^{-2}$ | $3.68\cdot10^{-2}$ |
| 8 | $1.93\cdot10^{-2}$ | $2.40\cdot10^{-2}$ | $2.95\cdot10^{-2}$ | $2.45\cdot10^{-2}$ |
| 16 | $1.49\cdot10^{-2}$ | $1.71\cdot10^{-2}$ | $1.49\cdot10^{-2}$ | $1.22\cdot10^{-2}$ |
| 32 | $1.26\cdot10^{-2}$ | $9.14\cdot10^{-3}$ | $1.06\cdot10^{-2}$ | $4.74\cdot10^{-3}$ |
| 64 | $8.58\cdot10^{-3}$ | $5.17\cdot10^{-3}$ | $7.01\cdot10^{-3}$ | $3.00\cdot10^{-3}$ |
| 96 | $5.95\cdot10^{-3}$ | $4.48\cdot10^{-3}$ | | $1.72\cdot10^{-3}$ |
| 128 | $4.92\cdot10^{-3}$ | $4.27\cdot10^{-3}$ | | |
| 256 | $3.03\cdot10^{-3}$ | | | |
| $N_{\max}$ | $2.35\cdot10^{-3}$ | $3.58\cdot10^{-3}$ | $5.96\cdot10^{-3}$ | $1.64\cdot10^{-3}$ |

(entries: $\lambda_{\min}$; $\lambda_{\max}$ grows like $N c_1\cdot0.11$: $1.87, 0.96, 0.50, 0.58$ at $N_{\max}$.) Positive for every $N$ from 2 to $N_{\max}$ (R1; the minimum over $N$ is the value at $N_{\max}$). Fitted decay $\lambda_{\min} \propto N^{-0.63}, N^{-0.64}, N^{-0.51}, N^{-1.0}$ for $N \ge 16$ (descriptive; 10, 8, 6, 7 points).

Explanation (**heuristic**, supported by the numbers). $u^{T}Mu = \sum_\rho\lvert\rho\rvert^{-2}\lvert\hat u(\gamma h)\rvert^2$ with $\hat u(\theta) = \sum_k u_k e^{ik\theta}$: the measure of the zeros folded modulo $2\pi/h$. More than half of the mass $c_1$ sits on zeros above $\gamma = 31$ (the first four pairs carry $0.0199$), and these fold almost uniformly. So the matrix is "a few heavy atoms plus a nearly flat floor"; the lowest vector puts its spectrum in the widest gap between the heavy folded atoms ($\theta = 0$ for $h = 0.2$ and $\tfrac14\ln 2$; $\theta/h = 55.5$ and $29.0$ for $h = 0.05$ and $0.1$), and $\lambda_{\min}$ is the floor there at resolution $2\pi/(Nh)$. It decreases like a power of $N$ because a longer window resolves more atoms out of the floor. Evidence: the matrix built from the first 40,000 zeros has $\lambda_{\min}$ lower by $8.9\cdot10^{-5}$, $9.1\cdot10^{-5}$, $9.1\cdot10^{-5}$, $6.1\cdot10^{-5}$, i.e. by the tail mass $c_1 - \sum_{\gamma < \gamma_{40000}} = 9.18\cdot10^{-5}$ acting as a multiple of the identity (R2); the largest single contributions to $\lambda_{\min}$ are zeros at heights 300 to 1600 (for $h = 0.2$: $\gamma = 313.99, 439.92, 628.33$, close to multiples of $2\pi/h = 31.42$).

**Contrast with round 203.** There the smallest eigenvalue of Weil's form on support $L$ is $10^{-23}$ at $e^L = 6$. Here the test functions are the $N$ translates of one fixed function $e^{-x/2}\mathbf 1_{x>0}$, whose transform $1/(\tfrac12 + i\gamma)$ decays like $1/\gamma$ only: the high zeros are not suppressed, and $\lambda_{\min}$ is $10^{-3}$ at $y = 10^8$.

## 4. Counterfactuals: how fast the matrices detect a wrong prime

Thresholds are generalised eigenvalues (**proved**): $M + \varepsilon P \ge 0$ exactly for $\varepsilon \in [-1/\mu_{\max}, -1/\mu_{\min}]$, $Pu = \mu Mu$. Each was confirmed by $\lambda_{\min}(M + 0.9\varepsilon P) > 0 > \lambda_{\min}(M + 1.1\varepsilon P)$, and by bisection on zero-side matrices in the check (agreement $6\cdot10^{-5}$ to $1.8\,\%$).

**Weight of the prime 2** ($\ln 2 \to (1 + \varepsilon)\ln 2$ on all powers of 2). The change of $c$ is $\varepsilon\,q_2(v)$, $q_2(v) = e^{-v/2}\ln 2\sum_{2^k \le e^v}(e^v/2^k - 1) \to \ln 2\,e^{v/2}$: it grows, so both signs fail. Prediction registered before the run (two-vector law): on the span of $a_i = e^{v_i/2}$ and $b_i = e^{-v_i/2}$, $\varepsilon^W_\pm \approx \pm(m_a \mp m_{ab})/(\sigma\lvert a\rvert\lvert b\rvert)$ with $m_a = a^{T}Ma/\lvert a\rvert^2$, $\sigma = \ln p/(p-1)$, $\lvert a\rvert\lvert b\rvert \approx e^{V/2}/(1 - e^{-h})$; a rigorous outer bound (Rayleigh–Ritz).

| $h$ | $N$ | $Y = e^{(N-1)h}$ | $\varepsilon_+$ | $\varepsilon_-$ | exact / two-vector |
|---|---|---|---|---|---|
| 0.05 | 185 | $9.9\cdot10^3$ | $7.70\cdot10^{-6}$ | $-4.79\cdot10^{-6}$ | 0.68, 0.75 |
| 0.05 | 277 | $9.9\cdot10^5$ | $6.96\cdot10^{-7}$ | $-3.95\cdot10^{-7}$ | 0.63, 0.67 |
| 0.05 | 369 | $9.8\cdot10^7$ | $4.80\cdot10^{-8}$ | $-4.33\cdot10^{-8}$ | 0.69, 0.44 |
| 0.1 | 93 | $9.9\cdot10^3$ | $1.30\cdot10^{-5}$ | $-1.39\cdot10^{-5}$ | 0.57, 0.83 |
| 0.1 | 139 | $9.9\cdot10^5$ | $1.52\cdot10^{-6}$ | $-1.02\cdot10^{-6}$ | 0.73, 0.58 |
| 0.1 | 185 | $9.8\cdot10^7$ | $1.31\cdot10^{-7}$ | $-1.07\cdot10^{-7}$ | 0.63, 0.61 |
| 0.2 | 47 | $9.9\cdot10^3$ | $5.30\cdot10^{-5}$ | $-5.34\cdot10^{-5}$ | 0.79, 0.60 |
| 0.2 | 70 | $9.9\cdot10^5$ | $4.36\cdot10^{-6}$ | $-2.92\cdot10^{-6}$ | 0.74, 0.31 |
| 0.2 | 93 | $9.8\cdot10^7$ | $3.44\cdot10^{-7}$ | $-3.32\cdot10^{-7}$ | 0.39, 0.50 |
| $\tfrac14\ln2$ | 54 | $9.7\cdot10^3$ | $5.35\cdot10^{-5}$ | $-1.72\cdot10^{-5}$ | 0.71, 0.72 |
| $\tfrac14\ln2$ | 81 | $1.05\cdot10^6$ | $2.98\cdot10^{-6}$ | $-1.00\cdot10^{-6}$ | 0.62, 0.25 |
| $\tfrac14\ln2$ | 107 | $9.5\cdot10^7$ | $1.17\cdot10^{-7}$ | $-1.67\cdot10^{-7}$ | 0.24, 0.38 |

- Scaling: for $h = 0.05$ and $V = 4, 5, \ldots, 18$ (15 points) $\ln\varepsilon_+$ and $\ln\lvert\varepsilon_-\rvert$ have slopes $-0.544$ and $-0.574$ in $V$ (predicted $-\tfrac12$: $\varepsilon \propto Y^{-1/2}$); the excess over $\tfrac12$ is the slow fall of the effective eigenvalue. From $2.4\cdot10^{-4}$ at $Y = 55$ to $6.4\cdot10^{-8}$ at $Y = 6.6\cdot10^7$.
- Finer grids pin better; the continuum value of the two-vector law is $\sum_\rho\lvert\rho\rvert^{-4}(p-1)/(\ln p\sqrt Y) = 1.07\cdot10^{-8}$ for $p = 2$, $Y = 10^8$; $h = 0.05$ reaches $4.5$ times that.
- Other primes (exploratory, prime 3): the same table multiplied by $(\ln 2)/(\tfrac12\ln 3) = 1.262$ to three digits: far out, a wrong weight of $p$ is a wrong $B$ by $\varepsilon\ln p/(p-1)$ and nothing else.
- **Against round 203**: there the weight of 2 is pinned to $(-5.3\cdot10^{-19}, +1.9\cdot10^{-21})$ at support $X = 6$, using the primes up to 6. Here, with the primes up to $10^8$: $(-4.3\cdot10^{-8}, +4.8\cdot10^{-8})$. Different in nature: Weil's form with free test functions has exponentially small eigenvalues; the matrices of $c$ detect a wrong weight only through its secular growth $\varepsilon\sigma\sqrt y$ against a noise floor of order $10^{-2}$, i.e. as a refined decay test.

**The prime 7 removed** (all powers; a finite change). First failing $N$ on the fixed grids: $41, 21, 11, 13$ as predicted (the first grid point with $y \ge 7.39$, resp. $8$; at $h = 0.05$ the point $y = 7.029$ is still positive), and non-PSD for every larger $N$. With $N$ points on $[0, V]$, first failure at $Y^{\ast} = e^{V}$:

| $N$ | 2 | 5 | 10 | 20 | 40 | 80 | 160 |
|---|---|---|---|---|---|---|---|
| prime 7 removed | 7.388 | 7.374 | 7.344 | 7.344 | 7.257 | 7.170 | 7.141 |
| 2 moved to 2.1 | 4.698 | 4.052 | 2.264 | 2.141 | 2.111 | 2.103 | 2.094 |

(scan step $0.002$ in $V$.) Round 203: $7.024$ and $2.1036$. A missing prime is detected 2 to 5 % beyond itself, against 0.3 %; the prime 2 moved to 2.1 (powers $2.1^k$, weights $\ln 2.1$) is detected just at $2.1$ for $N \ge 40$, as in round 203, although the $2\times2$ criterion needs $4.70$. On the fixed grids the moved prime fails first at $N = 17, 10, 8, 8$.

## 5. The constants $A$, $B$ and the term $T$

- **$B$: pinned from both sides** (**proved** that both thresholds are finite; **computed** values). $B \to B + \beta$ adds $\beta e^{\lvert v\rvert/2}$.

| $h$ | $Y \approx 10^4$ | $Y \approx 10^6$ | $Y \approx 10^8$ |
|---|---|---|---|
| 0.05 | $(-3.15, +5.52)\cdot10^{-6}$ | $(-2.72, +4.84)\cdot10^{-7}$ | $(-3.00, +3.33)\cdot10^{-8}$ |
| 0.1 | $(-8.94, +9.35)\cdot10^{-6}$ | $(-7.03, +10.6)\cdot10^{-7}$ | $(-7.41, +9.07)\cdot10^{-8}$ |
| 0.2 | $(-3.31, +3.78)\cdot10^{-5}$ | $(-2.00, +3.03)\cdot10^{-6}$ | $(-2.30, +2.39)\cdot10^{-7}$ |
| $\tfrac14\ln 2$ | $(-1.10, +3.82)\cdot10^{-5}$ | $(-0.68, +2.07)\cdot10^{-6}$ | $(-1.16, +0.81)\cdot10^{-7}$ |

  Exact over two-vector: 0.24 to 0.80. $\beta_\pm = \varepsilon_\pm(2)\ln 2$ to $0.3\,\%$. Round 213's decay test (the $2\times2$ matrices) gave a width $2.2\cdot10^{-5}$ at $10^7$ and would give $2c_1/\sqrt Y = 9.2\cdot10^{-6}$ at $10^8$: the matrices are 150 to 300 times sharper, because the vector $a$ averages $c$ over the top of the range.
- **$A$: pinned from below only** (**proved**). $A \to A + \alpha$ adds $\alpha e^{-\lvert v\rvert/2}$, which is of positive type (density $\alpha/(\tfrac14 + t^2)$): every $\alpha > 0$ keeps all matrices positive (checked at $\alpha = 0.01, 0.1, 1$). For $\alpha < 0$ a continuous negative density is added to an atomic measure and positivity fails on a fine enough grid. Thresholds $\alpha_-$ at $N = 8, 16, 32, 64, N_{\max}$:

| $h$ | 8 | 16 | 32 | 64 | $N_{\max}$ |
|---|---|---|---|---|---|
| 0.05 | $-2.58\cdot10^{-3}$ | $-1.16\cdot10^{-3}$ | $-5.34\cdot10^{-4}$ | $-2.19\cdot10^{-4}$ | $-5.72\cdot10^{-5}$ |
| 0.1 | $-3.52\cdot10^{-3}$ | $-1.47\cdot10^{-3}$ | $-4.59\cdot10^{-4}$ | $-2.62\cdot10^{-4}$ | $-1.91\cdot10^{-4}$ |
| 0.2 | $-7.01\cdot10^{-3}$ | $-2.79\cdot10^{-3}$ | $-1.03\cdot10^{-3}$ | $-4.46\cdot10^{-4}$ | $-3.25\cdot10^{-4}$ |
| $\tfrac14\ln 2$ | $-4.28\cdot10^{-3}$ | $-2.06\cdot10^{-3}$ | $-7.52\cdot10^{-4}$ | $-2.34\cdot10^{-4}$ | $-7.70\cdot10^{-5}$ |

  So $A \in [-\ln 2\pi - 5.7\cdot10^{-5}, \infty)$ at best here. Positivity does better than decay (which sees nothing of $A$) but only on one side; the upper side needs the value $c_1$, the sieve constant of round 213, or the sum rule of section 7.
- **$T$: pinned from below only** (**proved**). $T \to (1 + \tau)T$ adds $\tau\sum_j e^{-(2j+1/2)\lvert v\rvert}/(2j(2j+1))$, of positive type. $\tau_- = -1.17\cdot10^{-3}, -2.76\cdot10^{-3}, -6.57\cdot10^{-3}, -1.58\cdot10^{-3}$ at $N_{\max}$; $\tau_-/\alpha_- = 20.4, 14.4, 20.2, 20.5$ against the density ratio $23.5$ at frequency 0. This is the statement "$b \ge 1$, the truth on the boundary" of round 213 in matrix form: the archimedean term is fixed to $0.1\,\%$ from below and not at all from above.

## 6. Control and rule outcomes

**Cramér control** ($\Lambda(n) \to 1$ for $n \ge 2$). C1, constants kept: $g_C - g = (2\gamma - 1)y + \tfrac32 - \ln 2\pi + o(1)$; fails first at $N = 18, 10, 6, 6$ (bound registered: $23, 12, 7, 8$) and for all larger $N$. C3, constants refitted so that the growth is removed and $c_C(0) = c_1$: fails at $N = 2$ on every grid, because $c_C'(0+) = 1 - \gamma - c_1/2 > 0$ and a function of positive type cannot rise from $0$. Positivity of these matrices is a property of the arithmetic weights, not of the smooth frame.

| rule | outcome |
|---|---|
| R1 PSD for all $N$, four grids | passed (smallest $\lambda_{\min}$ $1.64\cdot10^{-3}$) |
| R2 zero side, difference $= $ tail mass | passed (ratios $0.97, 0.99, 0.99, 0.67$) |
| R3 weight of 2: two-sided, outer bound, ratio in $[0.1, 1]$, nonlinear check, slope, size | passed (ratios $0.24$–$0.83$; slopes $-0.544, -0.574$; $4.8\cdot10^{-8}$ in $[1.07\cdot10^{-8}, 3\cdot10^{-7}]$) |
| R4 prime 7 removed: $N^{\ast}$ and $Y^{\ast}$ | passed ($41, 21, 11, 13$; $Y^{\ast}_{40} = 7.257$, $Y^{\ast}_2 = 7.388$) |
| R5 2 moved to 2.1 | passed ($Y^{\ast}_2 = 4.698$, $Y^{\ast}_{40} = 2.111$) |
| R6 $A$: no upper pin, monotone lower pin, size within $[0.1, 3]$ of $a_{\rm pred}(h)$ | **failed** in (c) at $h = \tfrac14\ln 2$ (ratio $0.053$; others $0.31, 0.32, 0.18$); (a), (b) passed |
| R7 $B$: as R3; $\beta_\pm = \varepsilon_\pm\ln 2$; ten times sharper than decay | passed |
| R8 $T$: no upper pin, monotone, $\tau_-/\alpha_- \in [3, 40]$ | passed |
| R9 Cramér control | passed |
| R10 division sum rule and its two controls | passed |

R6(c): the heuristic size assumed a flat floor of folded zeros at frequency 0; on the grid $h = \tfrac14\ln 2$ the floor near 0 is five times lower than that average (few zeros near multiples of $2\pi/h = 36.26$; the same grid has the lowest $\lambda_{\min}$). The size law is not established.

**Registration slips.**
1. R2 was registered after its statistic had been seen at 16 values of $N$ (stated in the registration); it is a code check.
2. The validation text says "D(y) with exact rational harmonic sums at $y \le 1000$"; the check uses exact rationals for $H_n$ and 30-digit mpmath for the other sums.
3. The check's own tolerance for $\lambda_{\min}$(primes) against $\lambda_{\min}$(zeros + tail on the diagonal) was set to $2\cdot10^{-5}$ and raised to $5\cdot10^{-5}$ after the grid $h = \tfrac14\ln 2$ gave $3.0\cdot10^{-5}$ (the tail is not an exact multiple of the identity). Not a registered rule.
4. The registration gives the differences prime side minus zero side at five $y$ as "5.0e-9, 4.7e-6, 3.8e-9, 9.0e-10, 9.2e-9"; these are the values of the base run.
5. R9: the Cramér matrices were checked up to $y = 9\cdot10^4$ ($N = 228, 114, 57, 65$), not to $N_{\max}$; failure at larger $N$ follows from nesting.
6. Section 2 of this note (the sentence on standard deviations) is not registered.

## 7. The sum rules without zeros

**Theorem 2 (division rule; proved, zero-free).** For $y \ge 1$, with $I_0 = 3 + \gamma + \gamma^2 + 2\gamma_1 - \ln 4\pi - \pi^2/8 = 3.71\cdot10^{-5}$,
$$D(y) := \sum_{n \le y} g(y/n) = I_0\,y - c_1\bigl(\{y\} - \tfrac12\bigr) + O\!\left(\frac{\ln y}{y}\right).$$
Every term $g(y/n)$ fluctuates at size $\sqrt{y/n}$; the sum does not fluctuate at all.

Proof. Write $g = L + s$, $s(u) = -u\ln u + Bu + A + T(u)$, $n = \lfloor y\rfloor$, $f = \{y\}$, $b = f - \tfrac12$.

1. (Chebyshev.) $\sum_{k \le y} L(y/k) = \sum_k\sum_{d}\Lambda(d)(y/(kd) - 1)_+ = \sum_{m \le y}\bigl(\sum_{d \mid m}\Lambda(d)\bigr)(y/m - 1) = y\sum_{m \le y}\frac{\ln m}{m} - \ln n!$.
2. $\sum_{k \le y} s(y/k) = -y\ln y\,H_n + y\sum_{m \le y}\frac{\ln m}{m} + ByH_n + An + \sum_{k \le y}T(y/k)$.
3. (Euler–Maclaurin, each with error $O(\ln y/y^2)$ or better.) $H_n = \ln y + \gamma - b/y + O(y^{-2})$; $\sum_{m \le y}\ln m/m = \tfrac12\ln^2y + \gamma_1 - b\ln y/y + O(\ln y/y^2)$; $\ln n! = y\ln y - y + \tfrac12\ln 2\pi - b\ln y + O(1/y)$ (Stirling); $\sum_{k \le y}(k/y)^{2j} = y/(2j+1) - b + O(j/y)$, so $\sum_{k \le y}T(y/k) = \tau_1y - b\,T(1) + O(\ln y/y)$ with $\tau_1 = \sum_j 1/(2j(2j+1)^2) = 2 - \ln 2 - \pi^2/8$ (the error sum over $j$ is cut at $j \sim y$, where $(k/y)^{2j}$ is negligible except at $k = n$; this is the source of the $\ln y$).
4. Collect. $y\ln^2y$: $1 - 1 = 0$. $y\ln y$: $-\gamma + B - 1 = 0$. $\ln y$: $-2b + b + b = 0$. $y$: $2\gamma_1 + B\gamma + 1 + A + \tau_1 = I_0$. Constant: $-Bb - \tfrac12\ln 2\pi - Af - bT(1) = -b(B + A + T(1)) - \tfrac12(\ln 2\pi + A) = -b\,c_1$. $\blacksquare$

Computed (R10): the residual is $4.9\cdot10^{-3}, 1.8\cdot10^{-4}, 1.1\cdot10^{-4}, -6.7\cdot10^{-5}, 8.8\cdot10^{-7}, 2.4\cdot10^{-6}$ at $y = 10.5, 100.3, 1000.7, 5000, 10000.25, 99999.5$, against the registered bound $(\ln y + 5)/y$; the check reproduces the first three to $10^{-9}$ through step 1.

**What the division rule pins (proved, from step 4 with free constants).** Let $\tilde g = L - a\,y\ln y + \tilde By + \tilde A + \tau T$. Then $\tilde D(y) = \kappa y - \tilde g(1)(\{y\} - \tfrac12) + o(1)$ for some $\kappa$ if and only if $a = 1$ (no $y\ln^2 y$), $\tilde B = 1 + \gamma$ (no $y\ln y$) and $\tilde A = -\ln 2\pi$ (the constant $-\tfrac12(\ln 2\pi + \tilde A)$ vanishes: twice Stirling's constant). $\tau$ is free: the rule does not see $T$, because $\sum_{k \le y}k^{2j}$ has no constant term ($\zeta(-2j) = 0$). Measured: $A + 0.1$ shifts the residual by $-0.0500$ (derived $-\alpha/2$); $T \to 1.5\,T$ shifts it by less than $1.6\cdot10^{-3}$ at $y = 10.5$ and $1.1\cdot10^{-6}$ at $10^5$. So **the constants $A$ and $B$ and the coefficient of the pole are fixed by Chebyshev's identity and Stirling alone**: this part of "the background is fixed by the rigidity of the integers" is a theorem.

**The rule of round 213 needs more.** $Z(N, y) = \sum_{n \le N}g(ny)/n - g(Ny)/(2N) - \int_0^{Ny}g\,du/u$, with $g(u) = u\,g(1/u)$ on $(0,1)$. From (E), with no hypothesis (**proved**; the interchange by the convexity bound $\zeta(1 - \rho) \ll \lvert\gamma\rvert^{1/2+\epsilon}$, **literature**):
$$\lim_{N\to\infty}Z(N, y) = \sum_\rho\frac{\zeta(1-\rho)}{\rho(1-\rho)}\,y^\rho - \sum_\rho\frac{2\rho - 1}{\rho^2(1-\rho)^2},$$
since $\sum_{n \le N}n^{\rho-1} = \zeta(1-\rho) + N^\rho/\rho + \tfrac12N^{\rho-1} + O(\lvert\rho\rvert N^{\beta-2})$. Both sums vanish exactly because the zero set is invariant under $\rho \to 1 - \rho$. The rule is the division rule continued to $n > y$: $g(ny)/n = y\,g_{\rm refl}(1/(ny))$, and on that side $g$ is the reflected function, not a divisor sum: $\sum_n (1/n)L(ny) = \sum_n\bigl[y\sum_{k \le ny}\Lambda(k)/k - \psi(ny)/n\bigr]$ has no Chebyshev identity. In Mellin terms the division rule is $\zeta(s)\cdot(-\zeta'/\zeta)(s) = -\zeta'(s)$ (Chebyshev), the multiplication rule is $\zeta(1-s)\cdot(-\zeta'/\zeta)(s)$, which is free of the zeros only through $\zeta(1 - s) = \chi(1-s)\zeta(s)$. **So: the zero-free derivation of $Z \to 0$ needs Chebyshev's identity plus the functional equation (Poisson summation, e.g. the Fourier series of $\{t\} - \tfrac12$ in the Euler–Maclaurin remainder); Stirling is not enough.** A direct proof along that line is not written out here. What the reflection adds is exactly the term the division rule cannot see: $T$ (round 213: $Z$ shifts by $1.92$ without the $1/m$ term).

## 8. Classical and ours

- Classical: the explicit formula (E); Landau's lemma; Bochner; the constant $c_1$; the bound $\lvert g\rvert \le c_1\sqrt y$ under RH and window converses far stronger than ours; positivity criteria of Weil type and Suzuki's screw function; Chebyshev's identity and Stirling.
- Ours in this round, prior art not excluded (three searches, abstracts only): the statement of Theorem 1 with its one-sided form and the dichotomy; the sup table; the spectra of the matrices of $c$ and their explanation by folded zeros; the thresholds for the weight of a prime, for $A$, $B$, $T$, with the two-vector law; the one-sidedness of the pins of $A$ and $T$; Theorem 2 and the statement of what it pins; the reduction of round 213's rule to the reflection symmetry.

## 9. Lesson

- A positivity criterion is as sharp as its test functions. Translates of one kernel with transform $1/\lvert\rho\rvert$ give eigenvalues of order $10^{-3}$ and a pin of $10^{-8}$; free test functions on a short support give $10^{-23}$ and a pin of $10^{-21}$.
- Before writing a "zero-free proof", ask which symmetry of the zeros the statement encodes: $\zeta(\rho) = 0$ is Chebyshev, $\zeta(1 - \rho) = 0$ is the functional equation.
- A heuristic size based on an average floor of folded zeros (R6) fails on a grid whose period avoids the zeros; register such sizes per grid or not at all.
- The converse of a boundedness criterion did not need an oscillation theorem: the Mellin integral of a bounded function is analytic.

## 10. Validation

`python3 writeup/code/study/r215_check.py` (exit code 0, 70 checks: $c$ on the four grids from 40,000 zeros to $5\cdot10^{-6}$, the 16 record values, all thresholds at $N_{\max}$ by bisection on zero-side matrices, $N^{\ast}$ and $Y^{\ast}$ of the counterfactuals with $g$ from a 128-bit direct sum, the Cramér control, the division rule through Chebyshev's identity). Tables: `r215.py base` then `r215.py rules`.
