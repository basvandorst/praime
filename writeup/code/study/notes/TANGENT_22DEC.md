# The tangent space of the zeros: deforming the primes and the integers (round 211, 22 December 2026)

Registration: [round211.txt](../../../data/study/preregister/round211.txt) (committed before computing).
Code: [r211.py](../r211.py), independent check [r211_check.py](../r211_check.py).
Data: [r211.json](../../../data/study/r211.json), [r211_check.json](../../../data/study/r211_check.json).

Tags: **proved** (argument given here), **literature** (read in the source named), **computed**, **heuristic**,
**not verified** (source not read).

## 1. What is in print

| Source | What it says | Read |
|---|---|---|
| Grosswald–Schnitzer, Pacific J. Math. 74 (1978) 357–362 | Theorem 1: for $p_n \le q_n \le p_{n+1}$, $\zeta^{\ast}(s) = \prod (1 - q_n^{-s})^{-1}$ has no zero in $\sigma > 1$, is meromorphic in $\sigma > 0$ with one pole at $s = 1$ (residue in $[1/2, 1]$) and has there the same zeros with the same multiplicities as $\zeta$. Remark: $p_n \le q_n$ for large $n$ and $p_n/q_n \to 1$ is enough. Theorem 2: the same for $L(s,\chi)$ with integers $q_n \equiv p_n \bmod k$, $p_n \le q_n \le p_n + K$. Section 5: $\sigma = 0$ can be a natural boundary; no functional equation in general. | full text |
| Frisk–de Gosson, arXiv math-ph/0102007 | eq. (3): $dz/d\alpha = z\,\zeta(z+1,\alpha)/\zeta'(z,\alpha)$ for a zero of the Hurwitz zeta function; trajectories computed numerically. | full text |
| Diamond–Montgomery–Vorhauer, Math. Ann. 334 (2006) | A Beurling system with $N(x) = cx + O(x^\theta)$, $1/2 < \theta < 1$, whose zeta function has infinitely many zeros on $\sigma = 1 - a/\ln t$ and none to the right. | abstract |
| Garunkštis–Steuding, Math. Comp. 76 (2007) | Trajectories of the zeros of $\zeta(s,\alpha)$ for $\alpha$ from 1 to 1/2; "stable" zeros; sums of $\zeta(\rho,\alpha)$ over the zeros. | abstract |
| Bochner–Chandrasekharan 1956, Chandrasekharan–Mandelbrojt 1957, Zhang 2007, Broucke–Debruyne–Vindas 2020, Hilberdink–Lapidus 2006, Müller 2001 | Functional equation with general frequencies; random approximation of prime measures with square-root error. | **not verified** |

So: the invariance of the zeros under moving each prime inside its gap is Grosswald–Schnitzer; the equation of motion
in the Hurwitz case is Frisk–de Gosson. A web search for $\sum (n + \varepsilon_n)^{-s}$ with general
$\varepsilon_n$ found no treatment of the zeros (closest: arXiv 2601.05896 on meromorphic continuation under
perturbed bases). What we add: the exponent form of the Grosswald–Schnitzer statement with the coherent/incoherent
split and a planted zero (section 2), the general first-order formula with its null space (section 3), and the
sign law of section 3.3.

## 2. Deformation (P): the primes, Euler product kept

Let $p' = p + \delta_p$ and $F(s) = \prod_p (1 - p^{-s})/(1 - p'^{-s})$, so that the Beurling zeta function of the
moved primes is $\zeta F$. With $p'^{-s} = p^{-s}(1 - s\delta_p/p + s(s+1)\delta_p^2/(2p^2) - \dots)$,

$$\ln F(s) = -s\sum_p \delta_p\,p^{-s-1} + \frac{s(s+1)}{2}\sum_p \delta_p^2\,p^{-s-2} + \dots$$

**(a) Absolute bound (proved; Grosswald–Schnitzer for $\theta = 0^+$).** If $|\delta_p| \le p^\theta$, $\theta < 1$,
the series converges absolutely for $\sigma > \theta$: $F$ is analytic and nonzero there, and $\zeta F$ has exactly
the zeros of $\zeta$ in $\sigma > \theta$. Displacements below $p^{1/2 - \epsilon}$ cannot touch the line.

**(b) Coherent displacement plants a zero (proved up to the standard continuation of the prime zeta function).**
Take $\delta_p = p^\theta\,\mathrm{Re}(a\,p^{i\gamma_0})$. Then the first-order term is
$-\tfrac s2\,[a\,P(s + 1 - \theta - i\gamma_0) + \bar a\,P(s + 1 - \theta + i\gamma_0)]$ with
$P(w) = \sum_p p^{-w} = \ln\frac1{w-1} + (\text{analytic near } w = 1)$. Near $s_0 = \theta + i\gamma_0$

$$F(s) = (s - s_0)^{a s/2}\,G(s), \qquad G \text{ analytic and nonzero near } s_0 .$$

With $a = 2m/s_0$: $F(s) = (s - s_0)^m\,(s - s_0)^{m(s - s_0)/s_0}\,G(s)$, a zero of order $m$ (a pole for $m < 0$)
times a branch factor that tends to 1. The amplitude needed is $|a| = 2m/|s_0|$: high zeros are cheap. The other
singularities of the first-order term sit at real part $\theta - 1/2$ (images of the zeros of $\zeta$), those of the
second-order term at $2\theta - 1$ and $2\theta - 1 \pm 2i\gamma_0$: for $\theta \le 3/4$ nothing else appears in
$\sigma > 1/2$. This is the mechanism behind constructions of Beurling systems with prescribed zeros
(Diamond–Montgomery–Vorhauer build theirs from a continuous prime measure; their construction was not read).

**(c) Incoherent displacement gains a square root (proved in outline).** For $\delta_p = \pm A p^\theta$ with
independent signs the odd orders are sums of independent centred terms with variance
$\sum_p p^{2\theta - 2\sigma - 2}$: almost sure convergence for $\sigma > \theta - 1/2$. The even orders are
deterministic, $\tfrac{s(s+1)}2 A^2 P(s + 2 - 2\theta) + \dots$, singular only at the real point $2\theta - 1$ and
for $\sigma \le 2\theta - 3/2$. So for every $\theta < 1$ no non-real zero in $\sigma \ge 1/2$ moves and none is
created; a real branch point appears at $2\theta - 1$.

**Resolution law.** The zeros in $\sigma \ge 1/2$ see the primes at coherent resolution $\sqrt p$ and at incoherent
resolution $p$: a displacement field matters only if it is at least of size $p^{1/2}$ and oscillates like
$p^{i\gamma}$; then it plants a singularity at real part equal to its exponent.

**Computed** (primes below $2\cdot10^7$, $\theta = 0.75$, $\gamma_0 = 17$, $a = 2/s_0$, $|a| = 0.1175$; tail beyond the
cut by $\sum_{p > P} p^{-w} = E_1((w-1)\ln P)$):

| $\eta$ | $\ln\lvert F\rvert$, raw product | with tail | $F(s_0 + \eta)/\eta$ | random signs, $\ln\lvert F\rvert$ |
|---|---|---|---|---|
| 0.1 | $-1.656$ | $-1.733$ | $1.710 + 0.446i$ | $-0.630$ |
| 0.04 | $-2.125$ | $-2.519$ | $1.942 + 0.531i$ | $-0.591$ |
| 0.01 | $-2.466$ | $-3.833$ | $2.084 + 0.580i$ | $-0.565$ |
| 0.005 | $-2.533$ | $-4.514$ | $2.110 + 0.589i$ | $-0.561$ |
| $0.01i$ | $-2.594$ | $-3.808$ | $2.151 + 0.544i$ | $-0.554$ |

$F/\eta$ tends to $2.136 + 0.597i$ (modulus $2.218$; from the imaginary direction $2.219$), $\zeta(s_0) = 1.769 + 0.711i$:
$\zeta F$ has a simple zero at $0.75 + 17i$ with derivative of modulus $4.23$. The raw partial product has slope
$0.196$ instead of 1: no finite product shows the zero, the tail carries it. With the cut at $5\cdot10^6$ the values
agree to $5\cdot10^{-5}$. On $\sigma = 0.6$ the coherent partial sums at $t = 17$ run away
($-3.62, -4.64, -5.88, -6.28, -7.82$ at $P = 10^4, 10^5, 10^6, 2\cdot10^6, 2\cdot10^7$) while random signs of the
same size are stationary ($-0.334, -0.321, -0.321, -0.324, -0.324$).

## 3. Deformation (I): the integers themselves

$D_\varepsilon(s) = \sum_n (n + \varepsilon_n)^{-s}$, $E(w) = \sum_n \varepsilon_n n^{-w}$.

### 3.1 First-order formula (proved; Hurwitz case in Frisk–de Gosson)

$D_\varepsilon - \zeta = -s\,E(s+1) + O(\varepsilon^2)$, so a simple zero moves by

$$d\rho = \frac{\rho\,E(\rho + 1)}{\zeta'(\rho)} .$$

Exact cases (**computed**, first 20 zeros):

| Deformation | $E(w)$ | Exact answer | Formula |
|---|---|---|---|
| scaling, $\varepsilon_n = cn$ | $c\,\zeta(w-1)$ | $(1+c)^{-s}\zeta$: no motion | $\lvert d\rho\rvert < 5\cdot10^{-28}$ |
| power, $\lambda_n = n^{1+c}$ | $-c\,\zeta'(w-1)$ | $\zeta((1+c)s)$: $d\rho = -c\rho$ | relative error $4\cdot10^{-32}$; root-finding at $c = 10^{-6}$: $1.4\cdot10^{-5}$ (second order) |
| dilation of the even integers, $\varepsilon_n = \tfrac c2 n\,[2 \mid n]$ | $c\,2^{-w}\zeta(w-1)$ | $\zeta(s)(1 - 2^{-s} + (2+c)^{-s})$: no motion | $< 2\cdot10^{-28}$; roots at $c = 0.1$ equal $\rho_j$ to $6\cdot10^{-30}$ |
| Hurwitz, $\varepsilon_n = c$ | $c\,\zeta(w)$ | $\zeta(s, 1+c)$ | below |
| random $\varepsilon$ on $n \le 10$, size $10^{-6}$ | Dirichlet polynomial | root-finding | relative error $1.3\cdot10^{-6}$ |

Hurwitz: $d\rho/dc = \rho\,\zeta(\rho+1)/\zeta'(\rho)$ against root-finding of $\zeta(s, 1 \pm c)$: symmetric difference
at $c = 10^{-4}$ within $1.3\cdot10^{-6}$ (relative), one-sided at $c = 10^{-3}$ within $0.73\,\%$, all 20 zeros; a second
implementation (binomial series) gives the same roots to $6\cdot10^{-15}$.

| $j$ | $\gamma_j$ | $d\rho/dc$ | $S(\gamma_j)$ | | $j$ | $\gamma_j$ | $d\rho/dc$ | $S(\gamma_j)$ |
|---|---|---|---|---|---|---|---|---|
| 1 | 14.13 | $+0.98 + 9.66i$ | $+0.050$ | | 11 | 52.97 | $+2.16 + 21.40i$ | $+0.083$ |
| 2 | 21.02 | $-0.44 + 12.28i$ | $-0.070$ | | 12 | 56.45 | $-2.66 + 22.41i$ | $-0.114$ |
| 3 | 25.01 | $+1.86 + 13.45i$ | $+0.106$ | | 13 | 59.35 | $-7.78 + 25.46i$ | $-0.140$ |
| 4 | 30.42 | $-3.15 + 15.46i$ | $-0.171$ | | 14 | 60.83 | $+13.54 + 22.75i$ | $+0.327$ |
| 5 | 32.94 | $+4.24 + 16.00i$ | $+0.183$ | | 15 | 65.11 | $-8.56 + 24.17i$ | $-0.243$ |
| 6 | 37.59 | $-1.50 + 17.30i$ | $-0.094$ | | 16 | 67.08 | $+2.34 + 27.04i$ | $+0.020$ |
| 7 | 40.92 | $-1.81 + 19.05i$ | $-0.065$ | | 17 | 69.55 | $+2.56 + 26.57i$ | $+0.083$ |
| 8 | 43.33 | $+5.43 + 18.70i$ | $+0.206$ | | 18 | 72.07 | $+4.34 + 25.88i$ | $+0.112$ |
| 9 | 48.01 | $-8.42 + 20.24i$ | $-0.271$ | | 19 | 75.70 | $-15.18 + 26.77i$ | $-0.315$ |
| 10 | 49.77 | $+6.48 + 21.80i$ | $+0.152$ | | 20 | 77.14 | $+8.00 + 31.44i$ | $+0.112$ |

Every zero leaves the line at first order in $c$ (the least: zero 2, $\lvert\mathrm{Re}\rvert/\lvert d\rho\rvert = 0.036$).

### 3.2 The null space is the convolution space, not scaling alone (proved)

$d\rho = 0$ for all $\rho$ iff $E(\rho + 1) = 0$ for all $\rho$. Every $E(w) = \zeta(w - 1)H(w)$,
$H(w) = \sum_k h_k k^{-w}$, qualifies: $\varepsilon_n = n\sum_{k \mid n} g_k$, "dilate the multiples of $k$ by
$1 + g_k$". These are exact, not only first-order: the deformed series is $\zeta(s)$ times a Dirichlet series (for
$k = 2$: $1 - 2^{-s} + (2 + c)^{-s}$). The factor brings new zeros of its own in from height about $2\pi/c$, so the
zero set changes at infinity while no zero of $\zeta$ moves. Scaling is the direction $k = 1$. The expectation
"exactly one null direction $\varepsilon_n = n$" (H-B of the registration) is therefore false; it also fails on a
finite support for a second reason: $\sum_{n \le N} n^{-\rho} = N^{1-\rho}/(1-\rho) + \dots \ne 0$, the null vectors
need their tails.

About a functional equation (**heuristic**, sources not verified): a deformation that keeps a functional equation of
the same type keeps the zeros symmetric about the line; the dilations above keep the zeros of $\zeta$ and have no
functional equation unless the factor is symmetric (e.g. $k^{s - 1/2} + k^{1/2 - s}$, frequencies $nk$ and $n/k$,
not near the integers). We did not establish the statement "the only first-order deformation preserving the
functional equation is scaling"; it needs the Bochner–Chandrasekharan theorem, which was not read.

### 3.3 A sign law for the Hurwitz direction (derived; **computed** 20 of 20; exploratory, not registered as a rule)

With $\zeta(1/2 + it) = e^{-i\vartheta(t)}Z(t)$: $\zeta'(\rho) = -i e^{-i\vartheta(\gamma)}Z'(\gamma)$ and

$$\mathrm{Re}\,\frac{d\rho}{dc} = \frac{\mathrm{Re}\,[\,i\rho\,\zeta(\rho+1)\,e^{i\vartheta(\gamma)}\,]}{Z'(\gamma)}
\approx \frac{\gamma\,\sin(\pi S(\gamma))}{\lvert Z'(\gamma)\rvert}\quad(\zeta(\rho+1) \to 1),$$

$S(\gamma_j) = j - 3/2 - \vartheta(\gamma_j)/\pi$ the mid-value of $S(t)$ at the zero. So under the uniform shift
$n \to n + c$, $c > 0$, a zero that comes late ($S > 0$) goes right and one that comes early goes left. The sign
agrees for all 20 zeros; the leading term is too large by a factor between 1.0 and 9.2 (median 2.7; zero 2: 9.2, zero 16: 1.0), because
$\zeta(\rho + 1)$ is not close to 1 ($\lvert\zeta(3/2 + 14.13i)\rvert \approx 0.54$). A search of the two Hurwitz
sources found the equation of motion but not this relation; Garunkštis–Steuding was read in abstract only, so
"ours" is unverified.

### 3.4 The rigidity experiment (computed)

$N = 30$, $w_j = \rho_j/\zeta'(\rho_j)$, relative coordinates $\eta_n = \varepsilon_n/n$:
$B_{jn} = \mathrm{Re}(w_j n^{-\rho_j})$; completed matrix $B^c$ = $B$ plus the tail columns
$\mathrm{Re}(w_j k^{-\rho_j}\zeta(\rho_j, \lfloor N/k\rfloor + 1))$, $k = 1, 2, 3$. Singular values $s_1 \le s_2 \le \dots$,
all divided by the largest.

| $M$ | $\gamma_M$ | $s_1(B)$ | $s_1/s_2 (B)$ | angle of bottom vector to constant | $s_3(B^c)$ | $s_4(B^c)$ | generic control, median $s_1$ (range) | shifted $\rho + 0.1$, $s_1$ | shifted $\rho + 0.1i$ (post hoc) |
|---|---|---|---|---|---|---|---|---|---|
| 60 | 163.0 | $1.7\cdot10^{-3}$ | 0.197 | 0.67 | $3\cdot10^{-15}$ | $2.5\cdot10^{-3}$ | 0.051 (0.031–0.069) | $1.6\cdot10^{-5}$ | $8.5\cdot10^{-3}$ |
| 100 | 236.5 | $3.6\cdot10^{-3}$ | 0.051 | 0.67 | $3\cdot10^{-15}$ | $5.0\cdot10^{-3}$ | 0.079 (0.069–0.093) | $9.9\cdot10^{-5}$ | $9.5\cdot10^{-3}$ |
| 150 | 318.9 | $1.1\cdot10^{-2}$ | 0.105 | 0.59 | $4\cdot10^{-16}$ | $1.5\cdot10^{-2}$ | 0.100 (0.083–0.116) | $9.4\cdot10^{-5}$ | $1.1\cdot10^{-2}$ |
| 200 | 396.4 | $1.8\cdot10^{-2}$ | 0.200 | 0.53 | $2\cdot10^{-16}$ | $2.7\cdot10^{-2}$ | 0.113 (0.094–0.126) | $7.6\cdot10^{-5}$ | $1.4\cdot10^{-2}$ |

- On the finite support there is no null direction and the constant vector is not the bottom vector (H-B fails, as
  predicted).
- With the tails, exactly the three registered null directions appear, at machine precision, and they are the
  completed dilations of the multiples of 1, 2, 3 (principal angle $\le 2\cdot10^{-8}$).
- Above the null space the spectrum is not generic: $s_4(B^c)$ is 4 (at $M = 200$) to 20 (at $M = 60$) times below
  the generic control. Post hoc, completing all 30 dilations leaves one isolated low direction at $0.027$–$0.030$
  ($M = 200$; the next one at $0.08$–$0.14$). Part of it is the power direction $\eta_n = \ln n$ (overlap $0.63$
  with its truncation): completed with its tail it has residual exactly $\mathrm{Re}(-\rho) = -1/2$ at every zero
  (computed: $-0.500000$), singular value $5\cdot10^{-4}$, because $n \to n^{1+c}$ moves the zeros along the line by
  $c\gamma$ and off it only by $c/2$. After that a direction at $0.016$ remains, which we have not identified.
- The registered shifted control failed its threshold (below).

### 3.5 Sensitivity spectrum (computed, $M = 200$, absolute coordinates $A_{jn} = \mathrm{Re}(w_j n^{-\rho_j - 1})$)

$\sum_j A_{jn}^2 \propto n^{-2.978}$ (prediction $n^{-3}$; $n^3\sum_j A_{jn}^2$ stays between $7.4\cdot10^5$ and
$1.14\cdot10^6$ for $n \le 30$). $96.0\,\%$ of the total sensitivity over $n \le 30$ is in $n \le 3$. The top singular vectors are
almost the coordinate vectors: $(-0.96, 0.25, 0.10, \dots)$, $(0.23, 0.92, -0.16, -0.26, \dots)$,
$(0.11, 0.07, 0.92, \dots)$, singular values $896, 295, 158, 101, 70, 51$: the fastest way to push zeros off the
line is to move the frequency 1, then 2, then 3. In relative coordinates the top vectors spread out and change
sign irregularly, no single $\cos(\gamma\ln n)$.

## 4. Rules

| Rule | Outcome |
|---|---|
| R1 three exact cases, nonlinear dilation | passed ($5\cdot10^{-28}$, $4\cdot10^{-32}$, $2\cdot10^{-28}$, $6\cdot10^{-30}$) |
| R2 Hurwitz (a) $\le 10^{-3}$, (b) $\le 0.25$, (c) $\ge 18$ of 20 | passed ($1.3\cdot10^{-6}$; $0.0073$; 20 of 20) |
| R3(a) H-B: one near-null direction, the constant vector | failed for every $M$, as predicted by H-D |
| R3(b) three exact null directions of $B^c$ | passed |
| R3(c) $s_4(B^c) \ge \tfrac15$ generic median at $M = 200$ | passed narrowly ($0.0269$ against $0.0226$); the low direction is real (section 3.4) |
| R3(d) shifted control $s_1 > 10^{-4}$ | **failed** ($1.6\cdot10^{-5}$ to $9.9\cdot10^{-5}$) |
| R4 slope in $[-3.3, -2.7]$; top weight on $n \le 3 \ge 0.9$ | passed ($-2.978$; $0.9956$) |
| R5 planted zero: slope in $[0.9, 1.1]$; two directions within 5 % and 0.1 rad | passed ($0.9595$; $1.026$, $-0.024$ rad); raw slope $0.196$ |
| R6 coherent $> 0.5$, random $< 0.05$ on $\sigma = 0.6$ | passed ($1.54$; $0.0015, 0.0057, 0.0026$) |
| C1 random shifts, no singularity at $s_0$ | passed ($0.031$) |
| C2 cut at $5\cdot10^6$ within 1 % | passed ($4\cdot10^{-5}$) |

Registration slips.
1. R3(d): the control was badly designed. At $\rho + 0.1$ the completed scaling vector has residual
   $\mathrm{Re}(w\,\zeta(\rho + 0.1)) = 0.1\,\mathrm{Re}\rho + \dots$, between $-5.1$ and $5.9$ against a largest
   singular value above 3000: the real shift nearly preserves the null direction because $w\zeta' = \rho$ is almost
   imaginary. The null level still rises from $10^{-15}$ to $10^{-5}$–$10^{-4}$; a shift along the line (post hoc)
   gives $10^{-2}$.
2. R3(c) was registered as "no further near-null direction"; the power direction (an exact case of our own R1) was
   overlooked as a near-null direction of the real-part conditions.
3. R6: the first-order estimate of the coherent difference was $0.9$, measured $1.54$ (rule unaffected).

## 5. What is classical and what is ours

- Classical: zeros invariant under bounded movement of the primes (Grosswald–Schnitzer); Beurling systems with zeros
  off the line (Diamond–Montgomery–Vorhauer and successors); the equation of motion of Hurwitz zeros
  (Frisk–de Gosson); the instability of the line for Hurwitz zeta functions (Davenport–Heilbronn, Cassels: not
  re-read).
- Ours, as far as the search went: the resolution law in exponent form with the explicit planted zero
  $a = 2m/s_0$ and its branch factor; the formula $d\rho = \rho E(\rho+1)/\zeta'(\rho)$ for general
  $\varepsilon$ with the convolution null space; the sign law $\mathrm{sgn}\,\mathrm{Re}\,d\rho/dc = \mathrm{sgn}\,S(\gamma)$
  (20 of 20, leading-order derivation only); the $n^{-3}$ sensitivity. All are short consequences of standard tools;
  none is deep.

## 6. Lesson

The brief's picture "the integers are rigid up to scaling" is wrong at first order: every dilation of a
sub-progression of multiples is free, because it keeps $\zeta$ as a factor. A null-space prediction must be tested
against the exact families one already knows (here: products $\zeta \cdot H$) before it is registered, and a control
by shifting the points must shift in a direction the conditions can see (here along the line, since the conditions
are real parts of quantities proportional to $\rho$).
