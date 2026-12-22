# Positivity place by place (round 203, 22 December 2026)

**In short.** Weil's quadratic form on test functions supported in an interval of length $L$ (in $u = \ln x$) is the sum of an archimedean term, a pole term and one term per prime power $n \le e^L$. On the minimiser we computed each term separately. (1) In the even sector the pole is the only positive place and the archimedean place and every prime are negative; in the odd sector the pole and the archimedean place are negative and the primes carry all of the positivity. (2) The smallest eigenvalue is non-increasing in $L$ and has no jump at $L = \ln n$; in a polynomial basis its slope jumps by $-2\Lambda(n)n^{-1/2}\,\sigma f(a)^2$. (3) The weight and position of a prime are pinned to first order by $\lambda_s/c_s(p)$: eigenvalue over the per-place quotient, the even ground state for "heavier / moved down", the odd one for "lighter / moved up".

Pre-registration: [round203.txt](../../../data/study/preregister/round203.txt). Code: [r203.py](../r203.py), check: [r203_check.py](../r203_check.py), data: [r203.json](../../../data/study/r203.json). Earlier work in this folder: [bootstrap.md](bootstrap.md) (sections 3.2 pins, 5b price of an edit), [degree1.md](degree1.md) (table of the smallest eigenvalue).

## 1. Literature (status: not searched in this round)

The helper agent for the literature gate was stopped by a safeguard and no web search was made in this round. What the repo already holds ([bootstrap.md](bootstrap.md) section 1, read on 26 November 2026):

- Connes and Consani, *Weil positivity and trace formula, the archimedean place* (Selecta 2021, arXiv 2006.13771): positivity for support $[2^{-1/2}, 2^{1/2}]$, i.e. $L \le \ln 2$, where no prime enters (literature, as cited in [degree1.md](degree1.md); statement not re-read now).
- Connes and Consani, *Spectral triples and $\zeta$-cycles* (arXiv 2106.01715), sections 2.2, 2.3: the smallest eigenvalue at support $\ln 3$ is below $6\cdot 10^{-8}$, at $\ln 11$ it is $2.389\cdot 10^{-48}$; the archimedean-and-pole part alone loses positivity just past $\ln 2$; with the prime 2 moved to 1.9999 or 2.0005 positivity fails at support $\ln 3$ (literature; reproduced in [cc_check_out.txt](cc_check_out.txt)).
- Johns (Zenodo, October 2026, doi 10.5281/zenodo.23197915 and 23238100): the convex problem over all positive measure pairs (literature; see [bootstrap.md](bootstrap.md) 5f).

Not checked: Yoshida 1992, Bombieri 2000, Burnol 2000, Connes–Consani–Moscovici (arXiv 2112.05500), the role of prolate functions, and whether sections 3 to 6 below are in print. **Nothing below may be called new until that gate has run.**

## 2. The form and its places

$f$ real on $[-a, a]$, $L = 2a$, $X = e^L$, $g(w) = \int f(x) f(x - w)\,dx$.

$$Q_L(f) = \underbrace{2\int g(w)\cosh\tfrac w2\,dw}_{\text{pole}} + \underbrace{\Big(\psi(\tfrac14) - \ln\pi\Big) g(0) - \int_0^\infty k(u)\,[2g(u) - 2g(0)]\,du}_{\text{arch}} - \sum_{n \le X} \underbrace{\frac{\Lambda(n)}{\sqrt n}\, 2 g(\ln n)}_{C_n}, \qquad k(u) = \frac{e^{-u/2}}{1 - e^{-2u}}.$$

- (literature) This is the Guinand–Weil explicit formula: for the true primes $Q_L(f) = \sum_\gamma \lvert\hat f(\gamma)\rvert^2$ over the zeros $\tfrac12 + i\gamma$ (those on the line; all of the first 40,000 are). Derivation of the archimedean term from Gauss's formula for $\psi$: [bootstrap.md](bootstrap.md) section 2.
- (proved) pole $= 2\alpha\beta$, $\alpha = \int f e^{x/2}$, $\beta = \int f e^{-x/2}$. For even $f$, $\beta = \alpha$: pole $= 2\alpha^2 \ge 0$. For odd $f$, $\beta = -\alpha$: pole $= -2\alpha^2 \le 0$.
- (proved) The form commutes with $x \to -x$, so the even and the odd sector are separate problems.
- (computed) Basis: orthonormal Legendre polynomials of degree $< N$ on $[-a, a]$; entries in ball arithmetic (python-flint), the $u$-integral by Gauss–Legendre with $N + 70$ nodes (the integrand is analytic, nearest poles at $\pm i\pi$), eigenvalues by mpmath. Every eigenvalue is a Rayleigh–Ritz value, an upper bound for the true lowest eigenvalue. No interval certificate. RH is not used.
- (computed, [r203_check.py](../r203_check.py)) For $f = (a^2 - x^2)^2$ and $x(a^2 - x^2)^2$ at $X = 3, 6$: every place by direct quadrature equals the Legendre matrix value to $5\cdot 10^{-30}$, and the sum of the places equals the zero side over 40,000 zeros to 12 digits (e.g. $X = 6$, even: $1.8761039\cdot 10^{-5}$ on both sides; tail $\le 2\cdot 10^{-18}$).

## 3. The smallest eigenvalue

$\lambda_s(L)$: lowest eigenvalue of sector $s$. "Room" is $\lambda_{\text{even}}/\lvert R_{\text{arch}}\rvert$ with $R_{\text{arch}}$ the archimedean Rayleigh quotient on the minimiser.

| $X = e^L$ | $\lambda_{\text{even}}$, $N = 32$ | $N = 64$ | $N = 96$ | $\lambda_{\text{odd}}$, $N = 64$ | room |
|---|---|---|---|---|---|
| 1.9 | $3.3565\cdot10^{-3}$ | $3.3562\cdot10^{-3}$ | | $0.1530$ | $3.1\cdot10^{-3}$ |
| 2 | $1.3294\cdot10^{-3}$ | $1.3293\cdot10^{-3}$ | | $0.07311$ | $1.2\cdot10^{-3}$ |
| 2.5 | $1.031\cdot10^{-5}$ | $1.028\cdot10^{-5}$ | | $1.692\cdot10^{-3}$ | $8.4\cdot10^{-6}$ |
| 3 | $5.634\cdot10^{-8}$ | $5.549\cdot10^{-8}$ | | $1.497\cdot10^{-5}$ | $4.3\cdot10^{-8}$ |
| 3.5 | $2.543\cdot10^{-10}$ | $2.483\cdot10^{-10}$ | | $9.30\cdot10^{-8}$ | $1.9\cdot10^{-10}$ |
| 4 | $8.36\cdot10^{-13}$ | $7.680\cdot10^{-13}$ | $7.604\cdot10^{-13}$ | $4.794\cdot10^{-10}$ | $5.7\cdot10^{-13}$ |
| 4.5 | $4.7\cdot10^{-15}$ | $2.961\cdot10^{-15}$ | | $2.81\cdot10^{-12}$ | $2.2\cdot10^{-15}$ |
| 5 | $6.0\cdot10^{-16}$ | $9.500\cdot10^{-18}$ | $9.345\cdot10^{-18}$ | $1.006\cdot10^{-14}$ | $6.9\cdot10^{-18}$ |
| 6 | $2.9\cdot10^{-18}$ | $8.77\cdot10^{-23}$ | $7.50\cdot10^{-23}$ | $1.53\cdot10^{-19}$ | $6.3\cdot10^{-23}$ |
| 8 | $9.7\cdot10^{-22}$ | $1.2\cdot10^{-30}$ | $5.2\cdot10^{-33}$ | $1.3\cdot10^{-27}$ | not converged |

- (computed) Basis convergence: a few per cent up to $X = 5$, 15 % at $X = 6$ between $N = 64$ and $96$; **not converged from $X = 7$ on** ($N = 64$ gives $4.7\cdot10^{-36}$ at $X = 11$ against Connes–Consani's $2.389\cdot10^{-48}$; a run with $N = 128$ did not finish in the time limit). The Fourier basis of [weil.py](weil.py) with 49 functions gives $6.27\cdot10^{-8}$, $1.02\cdot10^{-12}$, $1.34\cdot10^{-22}$ at $X = 3, 4, 6$: same order, higher.
- (heuristic) Why the last digits converge slowly. Write $2g(0) - 2g(u) = \int_{\mathbb R}(f(x) - f(x-u))^2dx$ with $f$ continued by zero. The pairs with one point outside the interval give $\int f(x)^2\, W(x)\,dx$ with $W(x) = \int_{a - x}^\infty k + \int_{a + x}^\infty k \approx \tfrac12\ln\frac{1}{a - \lvert x\rvert}$ near the edge. A potential that grows without bound forces the eigenfunction to vanish at the edge like $C/\ln\frac{1}{a - \lvert x\rvert}$. Polynomials of degree $N$ resolve the edge to distance $a/N^2$, so $f_N(a) \sim C/(2\ln N)$: at $X = 3$ the edge value of the even ground state is $7.0, 5.3, 4.7, 4.7, 4.3\cdot10^{-4}$ for $N = 16, 24, 32, 48, 64$.
- (proved) **Monotone.** The functions supported in $[-a, a]$ form a growing family of spaces, and $Q$ restricted to such a function does not see prime powers beyond $e^L$. So the true $\lambda_{\min}(L)$ is non-increasing in $L$, for the primes and for any other system. (Truncated values at different $L$ are not nested and need not be monotone: at $N = 32$ the value at $X = 9$, $1.07\cdot10^{-20}$, exceeds the one at $X = 8$, $9.7\cdot10^{-22}$.)

## 4. Place by place on the minimiser

Rayleigh quotient of each place on the unit ground state of each sector ($N = 64$; they add up to $\lambda_s$).

| $X$ | sector | arch | pole | 2 | 3 | 4 | 5 | 7 | sum $= \lambda_s$ |
|---|---|---|---|---|---|---|---|---|---|
| 3 | even | $-1.28652$ | $+1.30438$ | $-1.785\cdot10^{-2}$ | | | | | $5.5\cdot10^{-8}$ |
| 3 | odd | $-0.16378$ | $-0.02235$ | $+0.18615$ | | | | | $1.5\cdot10^{-5}$ |
| 6 | even | $-1.40074$ | $+1.44618$ | $-4.527\cdot10^{-2}$ | $-1.67\cdot10^{-4}$ | $-3.5\cdot10^{-8}$ | $-1.3\cdot10^{-12}$ | | $8.8\cdot10^{-23}$ |
| 6 | odd | $-0.26050$ | $-0.03063$ | $+0.28586$ | $+5.26\cdot10^{-3}$ | $+3.3\cdot10^{-6}$ | $+3.6\cdot10^{-10}$ | | $1.5\cdot10^{-19}$ |
| 11 (not converged) | even | $-1.4783$ | $+1.5495$ | $-7.03\cdot10^{-2}$ | $-9.3\cdot10^{-4}$ | $-2.5\cdot10^{-6}$ | $-1.6\cdot10^{-8}$ | $-3.2\cdot10^{-14}$ | $4.7\cdot10^{-36}$ |
| 11 (not converged) | odd | $-0.3206$ | $-0.0371$ | $+0.3398$ | $+1.79\cdot10^{-2}$ | $+1.1\cdot10^{-4}$ | $+1.2\cdot10^{-6}$ | $+5.6\cdot10^{-12}$ | $4.4\cdot10^{-33}$ |

(At $X = 11$ also $8$: $-5.1\cdot10^{-18}$, $+1.3\cdot10^{-15}$ and $9$: $-1.0\cdot10^{-21}$, $+3.6\cdot10^{-19}$.)

- (computed) **Sign rule.** Even ground state: arch $< 0$, pole $> 0$, every prime power $\le 0$. Odd ground state: arch $< 0$ (from $X = 2.5$), pole $< 0$, every prime power $\ge 0$. Seen at $X = 2.5, 3, 4, 6, 8, 11, 16$ and, as registered test H2, at the fresh supports $X = 5.5$ and $7.5$.
- (computed) So the two sectors show two different balances. Even: the pole against the archimedean place, each of size 1.3 to 1.5, with the prime 2 as a correction of 1 to 7 % and all cancelling to $10^{-8} \ldots 10^{-36}$. Odd: the pole and the archimedean place are both negative, and the primes, almost only the prime 2, hold the form up.
- (computed) The ground state avoids the primes near the edge: the place of the newest prime is far below the eigenvalue scale of the older ones (5 at $X = 6$: $10^{-12}$; 7 at $X = 7.5$: $10^{-21}$ even, $7\cdot10^{-19}$ odd). The autocorrelation $g$ of the ground state is concentrated at small lags.
- The pole signs are proved (section 2). The prime signs are an observation on the ground states only; excited states have places of both signs ([r203.json](../../../data/study/r203.json), key `ladder`).

## 5. What happens when $L$ crosses $\ln n$

- (proved) **No jump.** For $\ln n = L - \epsilon$, $g(\ln n) = \int_{-a}^{-a+\epsilon} f(s + \ln n) f(s)\,ds \to 0$: the new place switches on continuously.
- (proved for the truncated problem) **Corner (Hellmann–Feynman).** Put $f(x) = \varphi(x/a)$; then the matrix of $Q_L$ in the basis is a smooth function of $a$ away from $L = \ln n$, and for a polynomial $f$, $g(L - \epsilon) = \epsilon f(a) f(-a) + O(\epsilon^2)$. With $f(-a) = \sigma f(a)$, $\sigma = +1$ (even), $-1$ (odd):

$$\frac{d\lambda_s}{dL}\Big|_{\ln n + 0} - \frac{d\lambda_s}{dL}\Big|_{\ln n - 0} = -\frac{2\Lambda(n)}{\sqrt n}\,\sigma\, f_s(a)^2 .$$

  The even eigenvalue bends down, the odd one bends up (it falls more slowly after the new prime). This is the analogue of the corners of $\mathfrak D(\delta)$ at $\delta = n - 1$ in facts 2050 and 2071, where the slope jump is $-2\Lambda(n)/(n(n-1))$.
- (computed, $N = 48$) One-sided slopes from three-point formulas.

| $n$ | sector | slope before | jump, $h = 10^{-3}$ (registered) | jump, $h = 10^{-5}$ (post hoc) | formula | ratio ($h = 10^{-3}$) | ratio ($h = 10^{-5}$) |
|---|---|---|---|---|---|---|---|
| 2 | even | $-1.651\cdot10^{-2}$ | $-2.660\cdot10^{-3}$ | $-2.3119\cdot10^{-3}$ | $-2.3118\cdot10^{-3}$ | 1.151 | 1.00007 |
| 2 | odd | $-1.5057$ | $+0.2179$ | $+0.21212$ | $+0.21214$ | 1.027 | 0.99992 |
| 3 | even | $-1.355\cdot10^{-6}$ | $-3.047\cdot10^{-7}$ | | $-2.784\cdot10^{-7}$ | 1.094 | |
| 3 | odd | $-5.802\cdot10^{-4}$ | $+1.078\cdot10^{-4}$ | | $+1.138\cdot10^{-4}$ | 0.948 | |
| 4 | even | $-2.956\cdot10^{-11}$ | $-3.365\cdot10^{-12}$ | | $-3.274\cdot10^{-12}$ | 1.028 | |
| 4 | odd | $-2.562\cdot10^{-8}$ | $+2.597\cdot10^{-9}$ | | $+2.679\cdot10^{-9}$ | 0.969 | |
| 5 | even | $-4.386\cdot10^{-16}$ | $-9.917\cdot10^{-17}$ | $-9.7618\cdot10^{-17}$ | $-9.7618\cdot10^{-17}$ | 1.016 | 1.000004 |
| 5 | odd | $-7.738\cdot10^{-13}$ | $+1.704\cdot10^{-13}$ | $+2.02594\cdot10^{-13}$ | $+2.02603\cdot10^{-13}$ | 0.841 | 0.99996 |

  The slope after the corner is negative in all eight cases, as monotonicity demands. In this basis the corner changes the slope by 14 to 26 %.
- (heuristic) **The true corner is softer.** By section 3 the true eigenfunction vanishes at the edge like $C/\ln(1/d)$, so $f_N(a) \to 0$ and the slope jump of the truncated problem tends to 0 like $1/\ln^2 N$. The limiting eigenvalue should be $C^1$ at $\ln n$ with a correction of order $\epsilon/\ln^2(1/\epsilon)$. Not proved, and not resolved numerically (the edge value falls by only 40 % from $N = 16$ to $64$).

## 6. How tightly positivity pins each prime

Let $C_p = \sum_k C_{p^k}$ as a matrix, $c_s(p) = v_s^{T} C_p v_s$ (minus the per-place quotient of section 4, all powers of $p$), and $d_s(p) = v_s^{T}\,\partial_x C_x\big|_{x=p}\, v_s$.

- (proved, in the basis) **First-order thresholds.** Changing the weight $\ln p$ to $(1 + \varepsilon)\ln p$ gives $Q - \varepsilon C_p$; on the trial vector $v_s$ its value is $\lambda_s - \varepsilon c_s$. Moving $p$ to $p + \delta$ gives $Q - \delta\,\partial_x C + O(\delta^2)$. So positivity fails at the latest at

$$\varepsilon_1 = \frac{\lambda_s}{c_s(p)}, \qquad \delta_1 = \frac{\lambda_s}{d_s(p)},$$

  on the side given by the sign. The exact threshold (in the basis, linearised for $\delta$) is $1/\mu$ with $\mu$ the extreme generalised eigenvalue of $(C, Q)$; it lies between 0 and the first-order value.
- (computed) Signs on the ground states: $c_{\text{even}} > 0 > c_{\text{odd}}$ and $d_{\text{even}} < 0 < d_{\text{odd}}$ for every prime tested. **A prime that is too heavy or too far left is caught by the even ground state; one that is too light or too far right by the odd ground state.** The odd eigenvalue is 270 to 1700 times the even one ($X = 3$ to $6$), which is the asymmetry of the pins table of [bootstrap.md](bootstrap.md) 3.2.
- (computed, $N = 64$; registered H3) Exact thresholds, with the ratio exact / first order in brackets.

| $X$ | $p$ | $\varepsilon_+$ (even) | $\varepsilon_-$ (odd) | $\delta_-$ (even) | $\delta_+$ (odd) |
|---|---|---|---|---|---|
| 3 | 2 | $3.100\cdot10^{-6}$ (0.9974) | $-8.033\cdot10^{-5}$ (0.9991) | $-4.787\cdot10^{-7}$ (0.9990) | $2.164\cdot10^{-5}$ (1.0000) |
| 4 | 2 | $2.476\cdot10^{-11}$ (0.9998) | $-1.973\cdot10^{-9}$ (0.9999) | $-4.806\cdot10^{-12}$ (0.9999) | $7.339\cdot10^{-10}$ (1.0000) |
| 4 | 3 | $3.416\cdot10^{-8}$ (0.9923) | $-4.006\cdot10^{-7}$ (0.9951) | $-3.543\cdot10^{-9}$ (0.9948) | $5.052\cdot10^{-8}$ (0.9971) |
| 6 | 2 | $1.937\cdot10^{-21}$ (1.0000) | $-5.338\cdot10^{-19}$ (1.0000) | $-4.438\cdot10^{-22}$ (1.0000) | $2.560\cdot10^{-19}$ (1.0000) |
| 6 | 3 | $5.242\cdot10^{-19}$ (0.9996) | $-2.899\cdot10^{-17}$ (0.9998) | $-7.846\cdot10^{-20}$ (0.9998) | $5.328\cdot10^{-18}$ (0.9999) |
| 6 | 5 | $6.496\cdot10^{-11}$ (0.9755) | $-4.161\cdot10^{-10}$ (0.9775) | $-4.842\cdot10^{-12}$ (0.9793) | $3.386\cdot10^{-11}$ (0.9814) |

  In every case the other sector's threshold of the same sign is 20 to $10^8$ times further out. Nonlinear confirmation at $(X, p) = (3, 2)$ and $(4, 3)$: with the prime at $p + 0.5\delta$ the matrix is positive, at $p + 1.5\delta$ negative, for both signs (8 of 8). Connes–Consani's $1.9999$ and $2.0005$ at support $\ln 3$ are $200$ and $23$ times our thresholds $-4.8\cdot10^{-7}$ and $+2.2\cdot10^{-5}$.
- Reading: at support $\ln 6$ the weight of the prime 2 is fixed to $2\cdot10^{-21}$ (relative) from above and $5\cdot10^{-19}$ from below, the prime 5, which has only just entered, to $10^{-10}$. The pinning of a prime is the eigenvalue divided by how much the ground state uses that prime; the ground state uses the newest prime least.
- (computed; registered H4) **Finite changes: the support $X^{\ast}$ at which positivity fails** (bisection to $10^{-3}$; $N = 40$, drop 7: $N = 48$).

| change | predicted | found | sector |
|---|---|---|---|
| no primes at all | $[2.05, 2.09]$, even | $2.1027$ | odd |
| prime 2 moved to 2.1 (post hoc) | | $2.1036$ | odd |
| weight of 2 times 1.01 | $[2.30, 2.37]$ (first order 2.35), even | $2.3447$ | even |
| weight of 2 times 0.99 | $[2.48, 2.55]$ (first order 2.53), odd | $2.5271$ | odd |
| prime 3 dropped | $[3.040, 3.067]$ (secular 3.056), odd | $3.049$ | odd |
| prime 7 dropped | $[7.015, 7.043]$ (secular 7.029), odd | $7.024$ | odd |

  - The first row failed: the prediction looked at the even sector only and used a secant. Without primes the even eigenvalue is still $+1.06\cdot10^{-3}$ at $X = 2.1027$ and $+8.4\cdot10^{-4}$ at $X = 2.2$; it is the odd eigenvalue ($0.0731$ at $X = 2$, slope $-1.506$ in $L$) that reaches 0 first. So **the first thing the prime 2 does is to keep the odd sector positive**, 5 % beyond its own logarithm.
  - (derived) Dropping a prime $n$ just past $L = \ln n$ adds a term that is, to leading order in $L - \ln n$, of rank one in each sector (the product of the two edge values). The secular equation of a rank-one change, $\sum_k \lvert c_k\rvert/\lambda_k = 1$ over the ladder of small eigenvalues, places the threshold before the single-state value; with three ladder states it gave 3.056 and 7.029 against 3.049 and 7.024 found.

## 7. Outcome of the registered rules

| rule | outcome |
|---|---|
| H1 corner law, ratio in $[0.9, 1.1]$, 8 tests | **failed as registered** (2 of 8 outside: 1.151 at $n = 2$ even, 0.841 at $n = 5$ odd); signs 8 of 8, slope after the corner $\le 0$ 8 of 8. Post hoc with $h = 10^{-5}$: ratios $1 \pm 8\cdot10^{-5}$ in the 4 cases rerun |
| H2 signs at $X = 5.5, 7.5$ | passed |
| H3 pinning, 24 ratios in $[0.5, 1]$, binding sector, 8 nonlinear signs | passed (ratios 0.9755 to 1.0000) |
| H4 supports | 4 of 5 rows passed; "no primes" failed (2.1027, odd, against $[2.05, 2.09]$, even) |
| controls | (i) wrong-sector quotients have the wrong sign in all 24 cases; (ii) $\sigma = +1$ in the odd sector gives the wrong sign 4 of 4; (iii) form check: all 16 checks pass |

Registration slips.
1. H1: the step $h = 10^{-3}$ is larger than the edge layer of a degree-48 polynomial ($a/N^2 \approx 2\cdot10^{-4}$), so the three-point slopes were not in the asymptotic range. The registered rule stands as failed; the rerun with $h = 10^{-5}$ is post hoc.
2. H4, first row: the odd sector was not considered, and the identity "no primes = prime 2 at 2.1 up to $X = 2.1$" then no longer gave the second counterfactual; it was run separately, post hoc.
3. The literature gate did not run (safeguard); see section 1.

## 8. Classical and ours

- Classical / in print: the explicit formula and the form; positivity for $L \le \ln 2$; the size of the smallest eigenvalue at $\ln 3$ and $\ln 11$; the single-prime experiment at support $\ln 3$ (Connes–Consani). In the repo before this round: the eigenvalue table, the pins table by decades, the price of an edit at $L = \infty$.
- Ours in this round, **novelty unverified** (no literature search): the per-place table and the sign rule of the two sectors; the corner law with the sign $\sigma$; the first-order pinning law $\lambda_s/c_s(p)$ with its sector rule, tested against exact thresholds; the rank-one secular estimate for a dropped prime; the observation that without primes the odd sector fails first.
- Open: a basis that resolves the $1/\ln$ edge layer (needed for $X \ge 7$ and for the true corner); a proof of the sign rule; the same table for Dirichlet characters, where there is no pole and the even balance must be different.

## 9. Lesson

- Split a quadratic form by sector before predicting which state fails: the one registered miss came from looking at the even sector only.
- A finite-difference step must be compared with the smallest length the basis resolves, not with the scale of the answer.
- When an eigenvalue is tiny, the per-term Rayleigh quotients are the useful numbers: they are of order one, converge fast, and their ratios to the eigenvalue are the sensitivities.

## 10. Validation

`python3 writeup/code/study/r203_check.py` (exit code 0; 16 checks: zero file, norms, every place against direct quadrature, totals against the zero side, lowest eigenvalues against the Fourier basis). The tables are reproduced by `r203.py base X N prec`, `pred`, `cf`, `corner n N prec [h]`, `lstar system lo hi N prec`, `lam system X N prec`; all outputs are stored in [r203.json](../../../data/study/r203.json).
