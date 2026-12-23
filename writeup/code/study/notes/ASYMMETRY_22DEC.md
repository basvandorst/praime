# Round 214: the sign asymmetry derived, and the boundary time as a function of the defect (22-23 Dec 2026)

**In short.** Round 206 measured that $F_\theta=\cos\theta\,\omega^{-1}L(s,\chi)+\sin\theta\,\omega L(s,\bar\chi)$
($\chi$ mod 5, $\varepsilon=\tan\theta$) loses $c\,\varepsilon^{3/2}N(T)$ pairs of zeros, 5 times more for
$\varepsilon<0$; round 208 left open the heat time $\Lambda(\theta;T)$ that repairs the line.
1. The covariance of $(Z_1,Z_1',Z_1'',Z_2,Z_2')$ is derived in closed form (Laurent coefficients of
   $\zeta(1+s)(1-5^{-1-s})$ and Taylor coefficients of $L(1+s,(\cdot/5))$); it fits the grid to 0.05 %.
2. Given a close pair, $Z_2$ and the curvature have correlation $r\approx-1.02/\ell$, $\ell=\tfrac12\ln\tfrac{5t}{2\pi}$;
   a Gaussian model weighted by $c^4$ gives the ratio $c_-/c_+$ = 4.4, 3.7, 3.3, 3.0 in four height bands;
   measured 4.8, 3.1, 3.0, 2.9. The constants themselves fail by factors 1.6 and 2.6.
3. Each pair has a return time $t_k(\varepsilon)=2y^2$ from a local quadratic; $\Lambda$ is their upper envelope.
   Checked on 33 pairs (3 %), 14 of 16 envelope rows, three exact flow times.

Registration: [round214.txt](../../../data/study/preregister/round214.txt) (commit ce676f8f, before any
comparison with data). Code: [r214.py](../r214.py), independent check [r214_check.py](../r214_check.py).
Data: [r214_theory.json](../../../data/study/r214_theory.json), [r214_cov.json](../../../data/study/r214_cov.json),
[r214_asym.json](../../../data/study/r214_asym.json), [r214_lam.json](../../../data/study/r214_lam.json),
[r214_heat.json](../../../data/study/r214_heat.json), [r214_curve.json](../../../data/study/r214_curve.json),
[r214_posthoc.json](../../../data/study/r214_posthoc.json), [r214_check.json](../../../data/study/r214_check.json).
Earlier: [FRAGILITY_22DEC.md](FRAGILITY_22DEC.md) (round 206), [CRITICALITY_22DEC.md](CRITICALITY_22DEC.md) (round 208).
No literature search was made in this round.

## 1. Conventions

$Z_1(t)=\omega^{-1}e^{i\vartheta(t)}L(\tfrac12+it,\chi)$, $\chi(2)=i$, $\omega=e^{i\alpha}$, $\alpha=0.276787$;
$Z_2(t)=Z_1(-t)=\omega e^{i\vartheta(t)}L(\tfrac12+it,\bar\chi)$;
$\vartheta(t)=\tfrac t2\ln\tfrac5\pi+\mathrm{Im}\ln\Gamma(\tfrac34+\tfrac{it}2)$, $\ell=\vartheta'(t)$, zero density $\ell/\pi$.
Extrema are those of the completed function (zeros of $Z'+gZ$, $g=-\tfrac12\mathrm{Im}\,\psi(\tfrac34+\tfrac{it}2)$):
value $v$, curvature $c=Z_1''-g^2v$; of the perturbation there: value $z$, completed slope $z'$, completed curvature $c_2$.
Heat time: de Bruijn-Newman time of Polymath 15 ($\Lambda\le0.2$ for $\zeta$); in $\gamma=\mathrm{Im}\,s$:
$\partial_t\Xi=-\tfrac14\partial_\gamma^2\Xi$; a lone pair at $y=\sigma-\tfrac12$ returns at $2y^2$.
Plus: $\varepsilon>0$ (towards Davenport-Heilbronn). $t\to-t$ swaps $Z_1,Z_2$ and is a symmetry of the family
(round 206, proved), so the replicas "base $Z_1$" and "base $Z_2$" are pooled; $\theta\to-\theta$ is not a symmetry.

## 2. The covariance matrix (heuristic step: diagonal of the approximate functional equation; computed check)

$Z_1=\sum_{n\le N}n^{-1/2}[\chi(n)e^{-i\alpha}e^{i\varphi_n}+\mathrm{c.c.}]$, $\varphi_n=\vartheta(t)-t\ln n$,
$\varphi_n'=\ell-\ln n=:\lambda_n\in[0,\ell]$, $N=e^\ell$; $Z_2$ the same with $\bar\chi$ and $e^{+i\alpha}$.
A derivative multiplies the $n$-th term by $i\lambda_n$. Keeping the terms with equal $n$ and opposite phase:

$$E[Z_1^{(a)}Z_1^{(b)}]=\mathrm{Re}[i^a(-i)^b]\,M_{a+b},\qquad E[Z_1^{(a)}Z_2^{(b)}]=2\,\mathrm{Re}[i^a(-i)^be^{-2i\alpha}]\,m_{a+b},$$

$$M_k=2\sum_{n\le N,\,5\nmid n}\frac{\lambda_n^k}{n}=2\,k!\sum_{j=-1}^{k}c_j\frac{\ell^{k-j}}{(k-j)!},\qquad m_k=\sum_n\Big(\frac n5\Big)\frac{\lambda_n^k}{n}=k!\sum_{j=0}^{k}d_j\frac{\ell^{k-j}}{(k-j)!}.$$

Proved (residue of $F(s)e^{s\ell}s^{-k-1}$ at 0; checked against direct sums to $10^6$, 9 digits):
$c_j$ are the Laurent coefficients of $\zeta(1+s)(1-5^{-1-s})$, $d_j$ the Taylor coefficients of $L(1+s,(\cdot/5))$
(because $\chi(n)\overline{\bar\chi(n)}=\chi(n)^2=(n/5)$):

| $j$ | $-1$ | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|
| $c_j$ | 0.8 | 0.783660 | $-0.014978$ | 0.009010 | 0.003604 | $-0.002935$ |
| $d_j$ | | 0.430409 | 0.356241 | $-0.084533$ | $-0.000717$ | 0.006786 |

So $M_0=\tfrac45(\ln\tfrac{5t}{2\pi}+2\gamma+\tfrac12\ln5)$ and, with $2\cos2\alpha=1.701302$, $2\sin2\alpha=1.051462$:

$$E[Z_1Z_2]=2\cos2\alpha\,d_0=0.732255,\quad E[Z_1'Z_2]=-E[Z_1Z_2']=2\sin2\alpha\,m_1,\quad E[Z_1''Z_2]=-E[Z_1'Z_2']=-2\cos2\alpha\,m_2 .$$

Measured on the grid of round 206 ($[14,8000]$, step 0.025; formula = band mean of the polynomials):

| moment | measured | formula | | moment | measured | formula |
|---|---|---|---|---|---|---|
| $E Z_1^2$ | 7.7858 | 7.7828 | | $E Z_1Z_2$ | 0.7321 | 0.7323 |
| $E Z_1'^2$ | 56.440 | 56.431 | | $E Z_1'Z_2$ | 2.1299 | 2.1326 |
| $E Z_1''^2$ | 701.89 | 701.76 | | $E Z_1''Z_2$ | $-15.649$ | $-15.642$ |
| $E Z_1'Z_2'$ | 15.651 | 15.642 | | $E Z_1Z_2'$ | $-2.1306$ | $-2.1326$ |

All differences are below 0.0005 of $\sqrt{\mathrm{var}_a\mathrm{var}_b}$ (RA1 pass); the four bands agree to 0.9 %.
$\mathrm{corr}(Z_1'',Z_2)=-15.642/\sqrt{701.76\cdot7.7828}=-0.2117$ (round 206 measured $-0.2117$).
The term $E[Z_1'Z_2]\ne0$ is new: the mirror function is correlated with the slope.

**Conditional correlation.** Given $Z_1=Z_1'=0$ (a small extremum), $(Z_1'',Z_2)$ has
$\mathrm{cov}=2\cos2\alpha\,(m_0M_2/M_0-m_2)$, $\mathrm{var}\,Z_1''=M_4-M_2^2/M_0$; leading order
$r=-\tfrac{2\cos2\alpha\,d_0\sqrt5}{1.6}\cdot\tfrac1\ell\cdot\tfrac{2/3}{\sqrt{4/9}}=-1.02/\ell$. With all terms: $r=-0.2869,-0.2575,-0.2347,-0.2157$
in the bands to 1000, 2000, 4000, 8000 and $-0.154,-0.094,-0.049,-0.020$ at $\ell=6,10,20,50$.
Measured partial correlation in 10 height bands from 50 to 8000 ($\ell$ from 1.98 to 4.26, $r$ from $-0.52$ to $-0.215$):
$\hat r=a+b\,r_{\rm pred}$ with $b=0.991\pm0.062$, $a=-0.002\pm0.014$ (RA2 pass). The correlation decays like $1/\ln T$: computed.

## 3. The model for the asymmetry (heuristic) and the test

A pair with gap $g$ and curvature $c$ has $|v|=|c|g^2/8$; it leaves iff $\varepsilon zc>0$ and $\varepsilon|z|>|v|$ (first order).
Gap law $P(g\ell/\pi<x)=\pi^2x^3/9$. Law of $(c,z)$ at a close pair: the Gaussian law given $Z_1=Z_1'=0$, weighted by
$|c|^k$; a Vandermonde factor $g^\beta G^{2\beta}$ suggests $k=2\beta=4$ (registered primary), a Gaussian process
itself gives $k=2$. With $(x,y)$ standard normal of correlation $r$:

$$c_\pm=\frac{\pi^2}{9}\Big(\frac\ell\pi\Big)^3 8^{3/2}\Big(\frac{s_2}{s_c}\Big)^{3/2}\frac{E[|x|^{k-3/2}|y|^{3/2}\mathbf 1\{\pm xy>0\}]}{E|x|^k}.$$

Ratio $c_-/c_+$, first-order counts $\#\{|v|<\varepsilon|z|,\ \mathrm{sign}(zc)=\pm\}$, both replicas (19748 extrema), bootstrap error as a factor:

| band | $\ell$ | Palm-4 | Palm-2 | measured, $\varepsilon=0.2$ ($N_+$, $N_-$) | verdict Palm-4 / Palm-2 |
|---|---|---|---|---|---|
| $[14,1000]$ | 2.87 | 4.38 | 2.43 | 4.80 $\times/$ 1.18 (44, 211) | pass / fail |
| $[1000,2000]$ | 3.53 | 3.73 | 2.20 | 3.14 $\times/$ 1.14 (78, 245) | pass / fail |
| $[2000,4000]$ | 3.88 | 3.31 | 2.05 | 3.03 $\times/$ 1.09 (184, 557) | pass / fail |
| $[4000,8000]$ | 4.23 | 2.99 | 1.93 | 2.91 $\times/$ 1.06 (416, 1209) | pass / fail |

At $\varepsilon=0.1$ (bands merged to reach 30 pairs): 4.43, 3.49, 3.41 against 3.78, 3.31, 2.99 (pass). RA3 pass, RA4 pass
(4.80 > 2.91). **But the ratio depends on $\varepsilon$**: all heights, 3.08 at $\varepsilon=0.2$, 3.58 at 0.1, 4.17 at 0.05
(not registered), 4.9 at $\varepsilon\le0.046$ ($c_-/c_+=2.27/0.47$); the model has no such dependence and gives 3.04. In the
limit of small defect the model is 40 to 60 % low. The registered rule passes at the registered $\varepsilon$; it would not at 0.05.

Other rules:

| rule | prediction | measured | outcome |
|---|---|---|---|
| RA5 $c_+$ (median over 5 values of $\varepsilon$) | 0.291 | 0.467 | **fail** (factor 1.6) |
| RA5 $c_-$ | 0.883 | 2.275 | **fail** (factor 2.6; expected) |
| RA5 shifted control, per sign | 0.538 | 0.339 | **fail** (factor 0.63) |
| RA6 fraction sign $z$ = sign $v$, 5 % closest pairs (988) | 0.681 (Palm-2: 0.638) | $0.660\pm0.015$; control 0.476 | pass (does not separate the two) |
| D1 $E c^2/s_c^2$ at those pairs | 5 (Palm-2: 3) | 2.32 | neither; nearer $k=2$ |
| D2 $E\lvert z\rvert^{3/2}$ at those pairs / grid mean | 1.14 | 1.71; control 0.71 | off by 1.5; control should be 1 |
| D2 share of $\sum\lvert z\rvert^{3/2}$ with sign $z$ = sign $v$ | 0.795 | 0.798 | agrees |
| small-gap law $P(s<0.2)$ | 0.0088 (GUE) | 0.0044 | half of GUE at this height |

**Reading.** Second-order theory gets: the sign (which side is fragile), the size and $1/\ln T$ decay of the correlation,
the sign fraction and the sign share at close pairs, and the count ratio within 25 % for $\varepsilon\ge0.1$. It does not get
the constants: $|Z_2|$ at a close pair of $Z_1$ is 1.5 times larger than Gaussian for both signs, and 0.7 times in the
shifted control, which was supposed to be independent.

**Post hoc (not registered; computed): the constants are an amplitude effect.** $\ln|L(\tfrac12+it,\chi)|$ and the log of
the perturbation have covariance $\kappa=\tfrac12\sum_{p,k}\mathrm{Re}(\cdot)/(k^2p^k)$: for the family
$\kappa=\tfrac12\sum_{p,k}(p/5)^k/(k^2p^k)=-0.459$ (the two amplitudes are anticorrelated: $\chi(2),\chi(3)=\pm i$), for a copy
shifted by $\Delta$, $\kappa(\Delta)=\tfrac12\sum_{p\ne5,k}\cos(k\Delta\ln p)/(k^2p^k)$ (137.5 gives $+0.22$: not independent).
Over 14 shifts from 37.5 to 290.3 ($\kappa$ from $-0.42$ to $+0.37$) the sign-averaged constant follows

$$c(\kappa)=0.529\,e^{-2.24\,\kappa}\qquad(\text{correlation of }\ln c\text{ with }\kappa: -0.976),$$

against $e^{-(9/4)\kappa}$ for $E[(|z|/|c|)^{3/2}]$ with log-normal amplitudes. The intercept 0.529 is the Palm-4 value for
an independent perturbation (0.538), and at the family's $\kappa$ the line gives 1.480 against the measured
$(c_++c_-)/2=1.477$. So (heuristic, post hoc): $\tfrac12(c_++c_-)\approx0.538\,e^{-(9/4)\kappa}$, the split between the signs
comes from $r$. The factor $e^{-(9/4)\kappa}=2.8$ does not decay with height.

**Does the ratio tend to 1?** In the model yes, like $1+O(1/\ln T)$, slowly (2.2 at $\ell=6$, 1.6 at $\ell=10$, i.e.
$T\approx6\cdot10^8$). The measured ratio at fixed $\varepsilon=0.2$ falls as predicted over $\ell=2.9$ to 4.2. Not settled: the
excess at small $\varepsilon$ (4.9 against 3.0) may hold a part that does not decay; the range of $\ell$ here cannot tell.

## 4. The boundary time

**Local law (derived; first order in the neighbourhood, exact for a quadratic).** Near an extremum of the base function,
$Z_1+\varepsilon Z_2\approx v+\varepsilon z+\varepsilon z'x+\tfrac12(c+\varepsilon c_2)x^2$, roots $x_0\pm iy$,

$$y^2=\frac{2(v+\varepsilon z)(c+\varepsilon c_2)-\varepsilon^2z'^2}{(c+\varepsilon c_2)^2}\quad(y^2<0:\ \text{real pair, gap}^2=-4y^2),\qquad t_k(\varepsilon)=2y^2\ \ (\text{L2}).$$

Under $\partial_t\Xi=-\tfrac14\Xi''$ a quadratic loses $\tfrac t4(c+\varepsilon c_2)$ of its constant term, so it becomes double
at exactly $2y^2$: the two-body law of round 208 and the local law are one statement. First order (L1):
$t_k=4(v+\varepsilon z)/c=-\tau_k+\kappa_k\varepsilon$, $\tau_k=g_k^2/2$, $\kappa_k=4z/c$ (signed).
$\Lambda(\theta;T)=\max_kt_k(\varepsilon)$: an upper envelope of lines, convex and piecewise linear, **not one line**:
$\Lambda=-t_L(T)+\kappa_L\varepsilon$ near 0 with the slope of the closest pair only, so $\Lambda$ falls for one sign of
$\varepsilon$ until the next line takes over.

**Round 208's pair curve (known data).** Pair of $L(s,\bar\chi)$ at 84.83, 85.40, exact flow against the local law:

| $\varepsilon$ | 0 | 0.098 | 0.199 | 0.303 | 0.414 | 0.535 | 0.668 | 0.821 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| flow (round 208) | $-0.1773$ | 0.0134 | 0.1114 | 0.1659 | 0.1951 | 0.2074 | 0.2072 | 0.1966 | 0.1765 |
| L2 | $-0.1554$ | 0.0129 | 0.0971 | 0.1398 | 0.1597 | 0.1662 | 0.1642 | 0.1563 | 0.1440 |
| L1 | $-0.1554$ | 0.0522 | 0.2638 | 0.4839 | 0.7176 | 0.9712 | 1.2529 | 1.5743 | 1.9523 |

L2 has the shape (maximum near 0.53 to 0.6, then falling) and is 12 to 20 % low, which is the two-body error at
$\varepsilon=0$ carried along; L1 is useless beyond $\varepsilon\approx0.05$ for this pair.

**Measured $\Lambda_{2b}(\varepsilon;1000)$** = max of $2(\sigma-\tfrac12)^2$ over off-line zeros below 1000 (Newton on
$F_\theta$ from bad extrema, completed by local boxes until the count deficit is matched), or $-\min g^2/2$ of the real
zeros if none is off the line; 904 zeros:

| $\lvert\varepsilon\rvert$ | plus: pairs | $\Lambda_{2b}$ | L2 envelope | minus: pairs | $\Lambda_{2b}$ | L2 envelope |
|---|---|---|---|---|---|---|
| 0.0020 | 0 | $-0.0096$ | $-0.0096$ | 1 | 0.0028 | 0.0028 |
| 0.0035 | 0 | $-0.0143$ | $-0.0143$ | 1 | 0.0076 | 0.0075 |
| 0.0062 | 0 | $-0.0194$ | $-0.0192$ | 1 | 0.0160 | 0.0158 |
| 0.0109 | 0 | $-0.0161$ | $-0.0160$ | 2 | 0.0308 | 0.0303 |
| 0.0192 | 0 | $-0.0099$ | $-0.0104$ | 5 | 0.0572 | 0.0557 |
| 0.0337 | 1 | 0.0157 | 0.0179 | 7 | 0.1046 | 0.1001 |
| 0.0593 | 3 | 0.0532 | 0.0684 | 18 | 0.2058 | 0.2323 |
| 0.1044 | 6 | 0.1021 | 0.1587 (fail) | 44 | 0.4229 | 0.5652 (fail) |
| 0.1836 | 16 | 0.1541 | 0.3096 | 80 | 0.8695 | 0.8436 |
| 0.3231 | 21 | 0.2274 | 0.5842 | 115 | 2.0099 | 1.3278 |
| 0.5684 | 26 | 0.2858 | 0.2959 | 127 of 147 | $\ge4.29$ | 1.63 |
| 1.0000 | 28 | 0.2731 | 0.0991 | 113 of 153 | $\ge6.82$ | 0.23 |

| rule | outcome |
|---|---|
| K1, K2, K3 (0.732255; $0.8085171825+85.6993484854i$; return time 0.176505) | pass (before the run; K2 also by mpmath) |
| RB1 pairs with $y\le0.15$, $\varepsilon\le0.11$ (33 pairs): median $\lvert y^2_{L2}/y^2-1\rvert\le0.15$ | pass: 0.028 (L1: 0.114) |
| RB2 envelope within $0.25\lvert\Lambda\rvert+0.005$, 16 rows with $\varepsilon\le0.11$ | pass: 14 of 16 (both failures at 0.1044, L2 too high by 34 and 55 %) |
| RB3 exact flow / $2y^2$ in $[0.85,1.12]$, three pairs | pass: 0.927 (DH pair, 0.176505), 0.928 ($\varepsilon=+0.323$, mirror pair near 85.4: 0.172825 against 0.186191), 0.945 ($\varepsilon=-0.323$, pair $0.79014+63.9216i$: 0.159061 against 0.168363; L2 0.164211) |
| RB4 slope of $-g^2/2$ of the closest pair, 8 points, within 10 % of $\kappa_L$ | $T=1000$ (pair at 687.07, $t_L=0.003395$): slope $-3.1068$ against $-3.1057$, pass. $T=8000$ (pair at 5618.34, $t_L=0.001853$): $+0.028$ against $-0.028$, **fail**: $z\approx0$ there, the line is flat and the rule compares two numbers near zero |
| RB5 slope of $\ln\Lambda_{2b}$ on $\ln\varepsilon$, rows with at least 10 pairs (10 points) in $[1.2,1.7]$ | **fail**: $1.07\pm0.15$; the Palm-4 tail law ($\varepsilon^{10/7}N^{2/7}$) is rejected, also its sign symmetry (minus is 4 to 9 times plus) |

**The law, with numbers.**
- Below the first exit the law is exactly the registered line. $T=1000$: $\Lambda=-0.00339-3.106\,\varepsilon$ on the minus side
  until the next pair takes over (measured 0.0028, 0.0076, 0.0160 at $\varepsilon=-0.002,-0.0035,-0.0062$; line: 0.0028, 0.0075, 0.0158);
  on the plus side the same line goes down ($-0.0096$ at $+0.002$, line $-0.0096$), other pairs take over ($-0.019$ at 0.006) and
  $\Lambda$ crosses zero at the first exit $\varepsilon_1\approx0.024$ (the pair at 921.7).
- Above it, $\Lambda$ is close to linear in $\lvert\varepsilon\rvert$ (fitted exponent $1.07\pm0.15$): at $T=1000$
  $\Lambda\approx(2.8\ \text{to}\ 4.1)\lvert\varepsilon\rvert$ for $-0.18\le\varepsilon\le-0.01$ and $\approx(0.5\ \text{to}\ 1.0)\,\varepsilon$ for $0.03\le\varepsilon\le0.1$.
  The envelope slope is the largest $\kappa_k=4z/c$ among the pairs that have left: a ratio of $Z_2$ to the curvature, of order 1 to 5.
- Plus side saturates: 0.23 to 0.29 for $\varepsilon\ge0.32$ (Davenport-Heilbronn: 0.273 below 1000, from the zero $0.8695+240.40i$;
  the pair at 85.7 gives 0.190). Minus side does not: zeros move beyond $\sigma=1$ ($1.4507+70.66i$ at $\varepsilon=-0.323$; $2.3467+471.54i$ at $-1$),
  two-body values 2.0 to 6.8, where neither the local law nor the two-body law is tested.
- $t_L(T)$ (grid): 0.2119, 0.0756, 0.0364, 0.0034, 0.0027, 0.0026, 0.0019 at $T=125,250,\dots,8000$.
- Growth with $T$ at $\varepsilon=\pm0.1044$ (above 1000 from bad-extremum seeds only; plus complete, 129 of 129; minus 491 of 548, so a lower bound):
  plus 0.055 (250), 0.102 (1000), 0.138 (4000), 0.145 (8000); minus 0.216 (125), 0.348 (250), 0.417 (500), 0.423 (1000), 0.475 (4000), $\ge0.483$ (8000).
  From 250 to 8000 ($N$ times 66) a factor 2.6 and 1.4: far below $N^{2/7}=3.3$ per that range for the minus side; compatible with a power of $\ln T$. No law is claimed.
- L2 envelope on the full grid ($T=8000$), extrapolation: $+0.0147$, $+0.0688$, $+0.273$ at $\varepsilon=+0.0109,+0.0337,+0.1044$ and $0.0398$, $0.1845$, $0.806$ on the
  minus side; at $\pm0.1044$ the measured values are 0.145 and $\ge0.483$, so the envelope is 1.7 to 1.9 times too high there: its maximum picks the pairs where the quadratic is worst.

**What is what.** Derived: the local law and its identity with the two-body law; the envelope structure. Measured: zero
positions below 1000 (24 rows, three incomplete at $\lvert\varepsilon\rvert\ge0.57$), three exact flow times. Two-body:
every $\Lambda_{2b}$ is $2y^2$, 5 to 7 % above the true time in the three cases checked, and untested for $y>0.31$.
Extrapolation: everything above 1000 for the minus side, every statement on growth with $T$.

## 5. Independent check ([r214_check.py](../r214_check.py))

- $M_k,m_k$ polynomials against direct sums to $10^6$: 9 digits. $d_0=2\ln\tfrac{1+\sqrt5}2/\sqrt5$.
- $L$ by mpmath on $[300,420]$, 3001 points: the grid of round 206 agrees to $2.2\cdot10^{-12}$ on the 601 common points; window moments by 4th-order differences
  agree with the formulas within the window's own fluctuation (6.46 against 6.09 for $EZ_1^2$; 0.780 against 0.732 for $EZ_1Z_2$; a window of 120 holds about 110 zeros).
- Own extrema and first-order counts on the window: identical to r214.py (replica A: 107 extrema, (0, 6) and (1, 13) at $\varepsilon=0.1,0.2$; replica C: 108, (1, 5), (4, 9)).
- Gaussian integrals by Monte Carlo ($4\cdot10^6$): ratio 3.026 and 4.382 against 3.038 and 4.376; Palm-2 1.944 and 2.428; sign fraction 0.6806, 0.7339.
- The 13 off-line zeros below 300 at $\varepsilon=\pm0.1044$ re-solved by mpmath: differences below $3\cdot10^{-13}$.

## 6. Registration slips

- RB4 first run: the code picked the wrong zeros (a filter on the upper zero); slopes $-569$ and $-8.4$ were nonsense. Fixed, rerun alone (`r214.py rb4`); the first output is kept in the JSON.
- RB3: replica A has no off-line pair below 120 at $\varepsilon=+0.3231$ (and the Fourier code of round 208 aliases above 125). The mirror replica's pair near 85.4 was used.
- The seeds-only run to 8000 and the completeness boxes are capped (80 boxes per row): three rows of $T=1000$ and the minus row of 8000 are incomplete and marked.
- RA3 was also run at $\varepsilon=0.05$ (not registered); it is the row that shows the dependence on $\varepsilon$.
- The block error of RA1 (16 blocks) contains the trend of the moments with height and is far too large; the test was decided by the 3 % clause, which the data meet by a factor 60.
- RB4 at $T=8000$ was badly posed: a relative tolerance on a slope that can be zero. A rule on $\kappa$ needs an absolute scale.
- The shifted control (137.5) was registered as "independent". It is not ($\kappa=+0.22$).
- D1's "all extrema" entry in the JSON uses a mixed normalisation and is not quoted.
- The model was known to be low before the run (stated in the registration); the pass of RA3 at $\varepsilon=0.2$ was not expected.
- CPU: about 14 minutes (lam 5, check 6 in two runs, heat 1).

## 7. Classical and ours

Classical: mean values from the approximate functional equation, Kac-Rice, GUE small gaps, the zero dynamics of the heat flow.
Ours (heuristic and computed, no theorem; no search made in this round): the closed covariance matrix of $(Z_1,Z_2)$ and their derivatives; the conditional
correlation $-1.02/\ell$ as the source of the sign asymmetry; the local return-time law and the envelope picture of $\Lambda(\theta;T)$;
post hoc, the amplitude law $c\propto e^{-(9/4)\kappa}$.

## 8. Lesson and next step

- Second moments were right to 0.05 % and still missed the constants by a factor 2.6: for counts of rare events of an $L$-function the
  amplitude is log-normal and its covariance $\kappa$ (a prime sum of order 1 that does not decay) multiplies the count. Register the log-amplitude covariance next to the Gaussian one.
- A "control" by shifting is correlated through the small primes; choose the shift with $\kappa(\Delta)=0$ (61.3 or 151.9 here) or average over shifts.
- Obstacle for a law of $\Lambda$ in $T$: the envelope is carried by pairs where the quadratic model fails (third zero nearby, or $\sigma>1$). Its assumption: one extremum, two zeros.
  To break next: a three-zero (cubic) local model for the tail, and a registered test of $c_\pm=c^{\rm Palm}_\pm e^{-(9/4)\kappa}$ on a second family (mod 13) where $\kappa$ and $r$ differ.
