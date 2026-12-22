# Round 206: a fragility law for the critical line (22 Dec 2026)

**In short.** Two axioms are believed to force zeros onto the line: an Euler product and a functional
equation. We slide from $L(s,\chi)$ (both) to the Davenport-Heilbronn function (functional equation only)
along $F_\theta = \cos\theta\,\omega^{-1}L(s,\chi) + \sin\theta\,\omega L(s,\bar\chi)$, $\chi$ mod 5.
1. Every $F_\theta$ has the same functional equation; only $\theta = 0, \pi/2$ have an Euler product (proved).
2. Registered heuristic: off-line pairs up to $T$ number $c\,\varepsilon^{3/2}N(T)$, $\varepsilon=\tan\theta$ (GUE small gaps).
3. Measured to $T = 8000$: exponent $1.39 \pm 0.02$ (generic control $1.49 \pm 0.06$); zeros leave at every
   $\varepsilon$ tried, the first at zero number $\approx 0.4/(c\,\varepsilon^{3/2})$.
4. Not predicted: $\theta \to -\theta$ is no symmetry. The sign opposite to Davenport-Heilbronn loses 5 times
   more zeros, because $E[Z_1Z_2] = 2\cos(2\alpha)L(1,(\cdot/5)) = 0.732 \ne 0$.
5. Contrast: a finite change of Euler factors moves no zero in $\mathrm{Re}\,s>0$.

Registration: [round206.txt](../../../data/study/preregister/round206.txt) (commit 8c92cbe3, before the scan).
Code: [r206.py](../r206.py) (scan, numpy), [r206_check.py](../r206_check.py) (mpmath, rules),
[r206_sign.py](../r206_sign.py) (post hoc). Data: [r206.json](../../../data/study/r206.json),
[r206_sign.json](../../../data/study/r206_sign.json).

## 1. Prior art (what was read)

| Source | Read | What it gives |
|---|---|---|
| Davenport, Heilbronn 1936; Titchmarsh 10.25 | not read (cited through the sources below) | the function, zeros in $\sigma>1$ |
| Spira 1994; Balanzario, Sanchez-Ortiz 2007 | not read; values as quoted in search summaries of arXiv:1503.05129 and arXiv:1502.06003 | off-line zeros $0.808517+85.699348i$, $0.650830+114.163343i$, $0.574356+166.479306i$, $0.724258+176.702461i$ |
| Franca, LeClair, arXiv:1502.06003 | text of the PDF, the passage on DH | first off-line zero $\sigma\approx0.8085$, $t\approx85.6993$ |
| Bombieri, Hejhal 1995; Hejhal 2000, 2004 | not read; statements as quoted in the introduction of Lamzouri-Lee | under GRH and a spacing hypothesis 100% of the zeros of $\sum b_jL_j$ are on the line; conjecture: off-line zeros up to $T$ are of order $T\ln T/\sqrt{\ln\ln T}$; Hejhal: for $\cos\alpha L_1+\sin\alpha L_2$ and almost all $\alpha$, $N_F(1/2+1/G,T)\asymp TG/\sqrt{\ln\ln T}$, conjectured constant $\sqrt{\xi_1+\xi_2}/(8\pi^{3/2})$ (as we read the PDF text), independent of $\alpha$ |
| Lamzouri, Lee, arXiv:2010.10490 | abstract and introduction (PDF text) | $N_F(1/2+1/G,T) = K_0TG/\sqrt{\ln G}$ for $\ln\ln T\le G\le(\ln T)^\nu$; $K_0$ does not depend on the coefficients $b_j$ |
| Lamzouri, arXiv:2610.26841 | abstract | at least 31% of the zeros of a combination of two Dirichlet $L$-functions (same conductor and parity) on the line, unconditionally |
| Garunkstis, arXiv:1904.03123 (and Garunkstis-Simenas 2015, not read) | sections 1-2 of the PDF text | family $(1-\tau)(1+\sqrt5/5^s)\zeta(s)+\tau L(s,\psi)$: 1452 zero trajectories below 1500, 286 leave the line, the exits are double zeros on the line (theorem 2.2 ties the exit to a zero of the derivative crossing the line) |
| LeClair, arXiv:2307.01254; Jerby, arXiv:2610.21952 | abstracts | DH as counterexample; a collision parameter for one pair in a different deformation (from a search summary; not in the abstract) |
| Bombieri, Ghosh 2011; Vaughan 2015; Bombieri-Mueller; Selberg | not found in a readable form | - |
| Zenodo, arXiv 2020-2026 searches ("deformation", "Davenport-Heilbronn", "first off-line zero", "mixing angle") | search summaries | no height-of-first-exit law found |

Verdict. Tracking zeros along a one-parameter family that ends in a function without Euler product is in
print (Garunkstis-Simenas, Balanzario-Sanchez-Ortiz), and so is the asymptotic count for fixed
coefficients (Bombieri-Hejhal, Hejhal, Lamzouri-Lee). We found no statement on $T_1$ as a function of the
defect, none on the small-defect count $\varepsilon^{3/2}N(T)$, and none on the sign asymmetry of section 5.
"Not found" covers what is listed above, no more; Bombieri-Ghosh and Hejhal 2000 were not read and are
the places where such a statement would most likely be.

## 2. The family and the two axioms

$\chi$ mod 5, $\chi(2)=i$ (odd, primitive). **Literature:**
$\Lambda(s,\chi)=(5/\pi)^{(s+1)/2}\Gamma((s+1)/2)L(s,\chi)=W\Lambda(1-s,\bar\chi)$, $W=\tau(\chi)/(i\sqrt5)$.
**Computed** (25 digits): $W=\omega^2$, $\omega=e^{i\alpha}$, $\alpha=\arctan\kappa=0.276787$.

**Proved.** Since $\Lambda(1-\bar s,\chi)=\overline{\Lambda(1-s,\bar\chi)}$, the function
$\Xi_1=\omega^{-1}\Lambda(s,\chi)$ satisfies $\Xi_1(s)=\overline{\Xi_1(1-\bar s)}$, and so does
$\Xi_2=\omega\Lambda(s,\bar\chi)$. The condition is real-linear, so every real combination
$\Lambda_\theta=\cos\theta\,\Xi_1+\sin\theta\,\Xi_2$ satisfies it: the phase is $a=-\alpha$ for every $\theta$.
Consequences: $\Lambda_\theta$ is real on the line; zeros are symmetric about it; a zero can leave only
when two real zeros collide. On the line $\Xi_2(\tfrac12+it)=\Xi_1(\tfrac12-it)$, so with
$Z_1(t)=\omega^{-1}e^{i\vartheta(t)}L(\tfrac12+it,\chi)$, $\vartheta(t)=\tfrac t2\ln\tfrac5\pi+\mathrm{Im}\ln\Gamma(\tfrac34+\tfrac{it}2)$:

$$Z_\theta(t)=\cos\theta\,Z_1(t)+\sin\theta\,Z_1(-t).$$

The perturbation of $L(s,\chi)$ is its own mirror image. $\theta=\pi/4$ is $1.3604$ times the
Davenport-Heilbronn function (computed; $(1+i\kappa)/(1-i\kappa)=\omega^2$), an even function of $t$;
$\theta=-\pi/4$ is odd.

**Proved: the Euler products are isolated.** The coefficients are
$a(n)=\cos\theta\,\omega^{-1}\chi(n)+\sin\theta\,\omega\bar\chi(n)$, with $a(6)=a(1)$, $a(3)=-a(2)$, and
$a(2)a(3)-a(6)a(1)=(c\omega^{-1}-s\omega)^2-(c\omega^{-1}+s\omega)^2=-2\sin2\theta$. So $a(n)/a(1)$ is
multiplicative only at $\theta\in\{0,\pi/2\}$: in the two-dimensional real space of solutions of the
functional equation, exactly two lines carry an Euler product.

**Why not two real characters.** A real combination needs two $L$-functions with the same conductor,
parity and gamma factor. Two real primitive characters never share a conductor and a parity with
$q=5$; mod 8 the two real primitive characters have opposite parity. A conjugate pair $\chi,\bar\chi$
always works, and mod 5 it is the only choice. (Mod 13 the six odd primitive characters give a six-dimensional real space of this kind; not done here.)

**The other axiom (contrast; proved, trivial).** Keep the Euler product and break the functional equation
by a finite change: $G(s)=\zeta(s)\,(1-2^{-s})/(1-(1+\epsilon)2^{-s})$ or
$\zeta(s)(1-2^{-s})/(1-(2+\epsilon)^{-s})$. The factor has no zero in $\mathrm{Re}\,s>0$
($|2^{-s}|<1$), so every zero of $\zeta$ stays where it is. What changes: poles on
$\mathrm{Re}\,s=\log_2(1+\epsilon)$ (inside the strip for $\epsilon>0$; they are poles, not zeros; checked at
$\epsilon=0.1$: $\mathrm{Re}=0.1375$) or on $\mathrm{Re}\,s=0$, new zeros on $\mathrm{Re}\,s=0$, and no
reflection symmetry. A change of size $\epsilon$ at every prime, $\prod_p(1-(1+\epsilon)p^{-s})^{-1}$, is
$\zeta^{1+\epsilon}$ times a function regular and non-zero in $\sigma>1/2$: again no zero moves, the
zeros become branch points.

So the asymmetry is exact: the functional equation is a linear condition, its solutions form a vector
space and can be deformed continuously, and the deformation moves zeros off the line at once
(section 4). The Euler product is a multiplicative condition; inside the solution space of the
functional equation it holds at isolated points, and outside that space it pins the zeros in
$\sigma>1/2$ to those of the prime sums. One cannot break the Euler product "a little" without giving
it up entirely, and one cannot break the functional equation of an Euler product in a way that moves a zero
in $\sigma > 1/2$ without changing infinitely many primes.

## 3. The heuristic (ours, registered before the scan)

Near a close pair $a<b$ of zeros of $Z_1$ with gap $g$: $Z_1=(t-a)(t-b)G$, extremum $v=-Gg^2/4$.
$Z_1+\varepsilon Z_2$ loses the pair when $\varepsilon Z_2$ has the lifting sign and
$\varepsilon|Z_2|>|v|$. With $s=g\rho$, $\rho=\tfrac1{2\pi}\ln\tfrac{5t}{2\pi}$, the sine normalisation
$|G|=4\rho^2A$ and the GUE small-gap law $P(s<x)=\tfrac{\pi^2}9x^3$ (literature):

$$N_{\rm off}(T,\varepsilon)=c\,\varepsilon^{3/2}N(T),\qquad c=\tfrac{\pi^2}{18}M,\quad M=E[u^{3/2}],\ u=|Z_2|/A,$$

and the first exit of one replica at zero number $N_1\approx\ln2/(c\,\varepsilon^{3/2})$, i.e.
$T_1\approx2\pi N_1/\ln(5T_1/2\pi e)$: $T_1$ grows like $\varepsilon^{-3/2}/\ln(1/\varepsilon)$. $M$ was not
derived (band $c\in[0.5,5]$, guess 1.6). Poisson gaps would give $\varepsilon^{1/2}$. The law is for
$\varepsilon u\ll1$; for fixed $\varepsilon$ and $T\to\infty$ the log-normal spread of $u$ grows and the
count must cross over to the Bombieri-Hejhal order $N(T)/\sqrt{\ln\ln T}$, whose constant does not depend
on $\theta$ (Hejhal, Lamzouri-Lee). The power law in $\varepsilon$ is a finite-height law.

## 4. Measured (computed; $T_{\max}=8000$, step 0.025, 9878 zeros of each of $L(\chi)$, $L(\bar\chi)$)

Method. $L$ by a direct sum to $n<5M$, $M=\lceil2.5t/2\pi\rceil$, plus 12 Euler-Maclaurin terms per
residue class (agreement with mpmath $3\times10^{-13}$ at $t\le400$; imaginary part of $Z$ below
$7\times10^{-12}$ on the whole grid). Zeros on the line are counted between consecutive critical points
of the completed function (zeros of $D=Z'+gZ$, $g=-\tfrac12\mathrm{Im}\,\psi(\tfrac34+\tfrac{it}2)$): one zero
iff the two values have opposite sign. A bad extremum (positive minimum, negative maximum) marks a pair
that left. $N_{\rm off}$ = (reference count $-$ line count)/2. Reference: 9878 line zeros for both
characters, $\vartheta(T)/\pi=9878.88$, no bad extremum (GRH for $\chi$ holds below 8000, computed).
Replicas: A $=+\theta$, B $=-\theta$ on $t>0$; C, D the same on $t<0$. $T_1$: complex zero found by Newton
from the first bad extremum; where pairs were already missing below it, a Newton box search
($t<400$) found the lower zeros (these sit at $\sigma>1$, rows 17-19 B, D).

| $\theta$ | $\varepsilon$ | $N_{\rm off}$ A | B | C | D | $\hat c$ (sum) | $T_1$ A | B | C | D |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00200 | 0.00200 | 0 | 4 | 1 | 4 | 2.55 | $>8000$ | 687.1 | 7804.3 | 3029.6 |
| 0.00274 | 0.00274 | 1 | 5 | 1 | 4 | 1.94 | 5000.1 | 687.1 | 7804.3 | 3029.6 |
| 0.00375 | 0.00375 | 1 | 7 | 2 | 5 | 1.65 | 5000.1 | 687.1 | 4778.7 | 3029.6 |
| 0.00514 | 0.00514 | 1 | 11 | 3 | 6 | 1.44 | 5000.1 | 687.1 | 3230.2 | 3029.6 |
| 0.00703 | 0.00703 | 4 | 13 | 6 | 10 | 1.42 | 2562.7 | 687.1 | 3230.2 | 2818.9 |
| 0.00963 | 0.00963 | 6 | 22 | 6 | 17 | 1.37 | 2562.7 | 687.1 | 3230.2 | 1234.1 |
| 0.01319 | 0.01319 | 6 | 30 | 7 | 35 | 1.30 | 2562.7 | 687.1 | 3230.2 | 255.9 |
| 0.01806 | 0.01806 | 10 | 47 | 9 | 57 | 1.28 | 2562.7 | 441.8 | 3230.2 | 255.9 |
| 0.02473 | 0.02474 | 16 | 93 | 16 | 88 | 1.39 | 921.7 | 441.8 | 2904.7 | 255.9 |
| 0.03387 | 0.03388 | 24 | 147 | 30 | 136 | 1.37 | 921.6 | 179.2 | 501.9 | 255.9 |
| 0.04638 | 0.04641 | 41 | 214 | 47 | 216 | 1.31 | 531.7 | 179.2 | 501.9 | 55.8 |
| 0.06351 | 0.06360 | 68 | 314 | 69 | 317 | 1.21 | 531.7 | 179.3 | 320.5 | 55.8 |
| 0.08697 | 0.08719 | 105 | 459 | 112 | 446 | 1.10 | 240.9 | 70.4 | 320.5 | 55.8 |
| 0.11910 | 0.11967 | 145 | 626 | 154 | 611 | 0.94 | 240.8 | 25.0 | 85.3 | 55.8 |
| 0.16310 | 0.16456 | 202 | 805 | 199 | 809 | 0.76 | 240.8 | 25.1 | 85.3 | 38.3 |
| 0.22334 | 0.22713 | 262 | 970 | 255.5 | 978 | 0.58 | 176.9 | 25.1 | 85.3 | 20.3 |
| 0.30585 | 0.31575 | 318 | 1159 | 318.5 | 1147 | 0.42 | 176.9 | 7.6 | 85.4 | 10.2 |
| 0.41882 | 0.44516 | 366 | 1312 | 367.5 | 1323 | 0.29 | 85.9 | 7.8 | 85.5 | 10.0 |
| 0.57354 | 0.64597 | 398.5 | 1434 | 408.5 | 1446 | 0.18 | 85.8 | 8.1 | 85.6 | 9.7 |
| 0.78540 | 1.00000 | 424.5 | 1500 | 424.5 | 1500 | 0.10 | 85.7 | 8.9 | 85.7 | 8.9 |

$\hat c=\sum N_{\rm off}/(4N\varepsilon^{3/2})$. Half-integers are the $O(1)$ error of the count. At
$\theta=\pi/4$ (Davenport-Heilbronn) 849 of 9878 zeros below 8000 are off the line (8.6%); at
$\theta=-\pi/4$, 3000 (30%), the lowest at $2.3086+8.9184i$.

Rules (from [r206_check.py](../r206_check.py)):

| Rule | Prediction | Result | Outcome |
|---|---|---|---|
| R1 slope of $\ln N_{\rm off}$ on $\ln\varepsilon$, $\varepsilon\le0.1$ | 1.5, pass in [1.3, 1.7] | $1.391\pm0.021$ (12 points) | pass |
| R2 $\hat c\in[0.5,5]$, $\varepsilon\le0.03$ | guess 1.6 | 1.28 to 1.94 | pass (see section 5: the two signs are 0.4 and 2.3) |
| R3 slope of $\ln N(T_{1,\min})$ | $-1.5$, pass in $[-1.9,-1.1]$ | $-0.98\pm0.13$ (13 points) | **fail** |
| R3 median of $4cN(T_{1,\min})\varepsilon^{3/2}$, $c=1.6$ | $\ln2$ within a factor 4 | 2.19 | pass |
| R4 the four replicas agree | within $3\sqrt{\text{mean}}$ | 12 of 12 grid values fail | **fail** |
| R5 fraction rises with height | more than half | 4 of 4 | pass |
| R6 bad extrema = deficit, $\varepsilon\le0.1$ | within $0.1N+3$ | all rows | pass |
| K1 DH zeros below 180 | the four literature values | found, and only these | pass |
| C1 shifted copy: slope | [1.3, 1.7] | $1.489\pm0.057$ (6 points) | pass |
| C1 constant within a factor 2 of the family | - | 0.37 against 1.40 | **fail** |
| C2 derivative: no exit | 0 for all 40 runs | 0 bad extrema, $\lvert N_{\rm off}\rvert\le0.5$ | pass |

R3 fails as a test: 13 points hold only 5 distinct pairs (zero 580 serves six values of $\varepsilon$), so
the slope has almost no information; the rule was badly designed. The staircase of section 5 is the
better object. R4 and the C1 constant fail for one and the same reason, which is the finding of section 5.

C2 is the sharpest line in the table: the perturbation $\varepsilon\,\Xi_1'$ is as large as the others
and removes no zero at any $\varepsilon\le1$ (theorem, Laguerre-Polya, given all zeros of $L(s,\chi)$ on
the line), while $\varepsilon\,\Xi_2$ and the shifted copy remove zeros at every $\varepsilon$ tried.

## 5. Not predicted: the sign of the defect (post hoc, computed)

A and C agree, B and D agree ($t\to-t$ holds), but B, D lose 4 to 6 times more pairs than A, C.
The registration assumed $Z_2$ independent of $Z_1$. It is not.

**Derived (heuristic step: mean values of the approximate functional equation), checked.** With
$Z_1\approx2\mathrm{Re}\,\omega^{-1}e^{i\vartheta}\sum\chi(n)n^{-1/2-it}$ and
$Z_2\approx2\mathrm{Re}\,\omega e^{i\vartheta}\sum\bar\chi(n)n^{-1/2-it}$ the diagonal of the product is
$2\mathrm{Re}\,\omega^{-2}\sum\chi(n)^2/n$, and $\chi^2=(\cdot/5)$:

$$E[Z_1Z_2]=2\cos(2\alpha)\,L(1,(\cdot/5))=2\cdot0.85065\cdot\frac{2\ln\frac{1+\sqrt5}2}{\sqrt5}=0.7323 .$$

Measured on the grid: $0.7318\pm0.0042$ (8 blocks). $E[Z_1^2]=7.78$, so the correlation is $0.094$,
and it decays like $1/\ln T$. The $n=1$ terms $2\cos(\vartheta-\alpha)$ and $2\cos(\vartheta+\alpha)$ are the
same carrier shifted by $2\alpha=31.7^\circ$. The carrier has the highest frequency, so it dominates the
curvature: $\mathrm{corr}(Z_1'',Z_2)=-0.212$. At an extremum of $Z_1$ the mirror function $Z_2$ has the
same sign in 72.1% of the cases (shifted control: 49.0%). Subtracting $\varepsilon Z_2$ therefore pushes
the extremum towards zero, adding it pushes away.

First-order check: for every extremum $v$ of $Z_1$ put $\varepsilon_c=|v/Z_2|$; the pair dies for
$+\theta$ if $vZ_2<0$, for $-\theta$ if $vZ_2>0$. The count of $\varepsilon_c<\varepsilon$ reproduces the
scan exactly up to $\varepsilon=0.01$ (B: 4, 5, 7, 11, 13, 22 predicted and measured) and within 20% up to
$\varepsilon=0.06$.

| | $+\theta$ (towards DH) | $-\theta$ | shifted control C1 |
|---|---|---|---|
| $\hat c$ at $0.018\le\varepsilon\le0.09$ | 0.40 to 0.45 | 1.8 to 2.35 | 0.33 to 0.40 |
| slope, $\varepsilon\le0.1$, $N\ge10$ | $1.30\pm0.08$ | $1.44\pm0.03$ | $1.49\pm0.06$ |
| tail exponent of $\varepsilon_c$ (Hill, $x_0=0.03$) | $1.41\pm0.31$ (21) | $1.56\pm0.14$ (129) | $2.08\pm0.34$ (38) |
| tail exponent ($x_0=0.1$) | $1.44\pm0.12$ (143) | $1.29\pm0.05$ (585) | $1.65\pm0.11$ (236) |
| pairs per zero at $\varepsilon=0.087$, windows to 1000, 2000, 4000, 8000 | 0.0055, 0.0089, 0.0113, 0.0122 | 0.042, 0.047, 0.045, 0.047 | - |

The generic constant is $c\approx0.37$, i.e. $M\approx0.7$: below the registered band; the family's sum
passed R2 only because the minus sign is 5 times richer. The ratio minus/plus falls with height
(7.5, 5.3, 3.9, 3.8 in the four windows at $\varepsilon=0.087$), as a $1/\ln T$ correlation should.
Davenport-Heilbronn sits on the robust side: its mirror $\theta=-\pi/4$ has 3.5 times more off-line zeros.

The staircase $T_1(\varepsilon)$ at first order (record-low $\varepsilon_c$ along the height; for
$\varepsilon$ below $0.03$ this is the measured $T_1$ of replicas A and B, and it extends below the grid):

| $+\theta$: height | zero no. | $\varepsilon_c$ | $-\theta$: height | zero no. | $\varepsilon_c$ |
|---|---|---|---|---|---|
| 240.91 | 162 | 0.06276 | 24.85 | 7 | 0.10058 |
| 531.74 | 426 | 0.03365 | 179.20 | 112 | 0.02641 |
| 921.68 | 820 | 0.02392 | 441.77 | 341 | 0.01561 |
| 2562.68 | 2699 | 0.00556 | 687.07 | 579 | 0.00109 |
| 5000.07 | 5799 | 0.00247 | 2844.19 | 3043 | 0.00069 |

With $c_+=0.42$ the prediction $N_1=\ln2/(c\varepsilon^{3/2})$ gives zero numbers 105, 267, 446, 3980, 13400
for the five $+\theta$ records (measured 162, 426, 820, 2699, 5799): right order, one-sample scatter. The
pair at height 687.07 ($\varepsilon_c=0.0011$) is a 1-in-20 outlier for $c_-=2.3$.

## 6. What is classical and what is ours

Classical: the Davenport-Heilbronn function and its off-line zeros; the functional equation of real
combinations; zero trajectories leaving the line through double zeros (Balanzario-Sanchez-Ortiz,
Garunkstis-Simenas); 100% on the line and the $T\ln T/\sqrt{\ln\ln T}$ order (Bombieri-Hejhal, Hejhal,
Lamzouri-Lee); the Laguerre-Polya theorem; GUE small gaps.
Ours (heuristic and computed, no theorem): the small-defect count $c\,\varepsilon^{3/2}N(T)$ and the first
exit at zero number $\ln 2/(c\varepsilon^{3/2})$; the measurement to 8000; the sign asymmetry and its source
$E[Z_1Z_2]=2\cos(2\alpha)L(1,\chi^2)$; the remark that the two Euler products are isolated points of the
solution space (elementary).

## 7. Lesson: statistics of zeros cannot certify the line

At $\theta=-0.002$ the function $F_\theta$ has the functional equation, coefficients within 0.2% of an
Euler product, and its first 578 zeros on the line with spacings that no test could tell from those of
$L(s,\chi)$ (each zero has moved by a fraction $\sim\varepsilon$ of a spacing). Zero number 579-580 is
off the line. At $\varepsilon=0.0007$ the first exit is near zero 3043, and by the $3/2$ law at
$\varepsilon=10^{-6}$ near zero $10^9$. For every finite height $T$ there is an open set of functions with
the same functional equation, all zeros below $T$ on the line and local statistics equal to those of a true
$L$-function within any tolerance, which nevertheless fail above $T$. A verified height, or GUE statistics
up to it, separates $L(s,\chi)$ from none of them. What does separate them is exact and arithmetic
(multiplicativity, $\sin2\theta=0$), not statistical; and the one perturbation that never breaks the
line (C2) is singled out by a structure theorem, not by its size.

## 8. Registration slips

- The registration wrote $g$ with a trailing "+ ..." and the competing exponents as "eps^3 ... eps^1"; the
  code uses $g=-\tfrac12\mathrm{Im}\,\psi(\tfrac34+\tfrac{it}2)$, and the only competing exponent with a
  derivation is the Poisson $1/2$.
- R5 was registered on "fractions"; the check compares pairs per zero in the two halves, with the number of
  zeros below $T/2$ taken as $\vartheta(T/2)/\pi$.
- The box search for lower zeros runs only when the count deficit below the candidate is at least 1, and
  only below 400. The registered criterion was $|N_{\rm off}|\le1/2$.
- K1's literature values were taken from a search summary of arXiv:1503.05129, not from the paper.
- The check re-solves the 48 exits with $T_1\le600$ by mpmath; the 31 higher ones are checked by residual
  ($|F(z)|<10^{-6}|F(z+10^{-3})|$) only.
- R2 was meant for a sign-symmetric family; it passes on the sum of two constants that differ by 5.
- Section 5 and [r206_sign.py](../r206_sign.py) are post hoc.
- CPU: about 9 minutes in all, of which 2.7 on a first test run to 300 with a too costly box search.

## 9. Open points

- No proof of anything in sections 3-5; the exponent 3/2 is measured as 1.39 to 1.49, and the plus sign's
  1.30 is 2.4 SE below.
- $c$ is not derived. A derivation needs the joint law of $Z_2$ and the curvature of $Z_1$ at close pairs,
  including the correlation of section 5; the sine normalisation overestimates $M$ (0.7 measured against
  $\ge1$ assumed).
- "Nothing lower than $T_1$" rests on the count deficit and, below 400, on a Newton box search; there is no
  argument-principle certificate.
- The crossover to the $\theta$-independent Bombieri-Hejhal regime is not visible at 8000 (pairs per zero
  still rise with $\varepsilon$ at $\varepsilon=1$).
