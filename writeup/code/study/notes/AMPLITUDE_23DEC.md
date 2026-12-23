# Round 217: the amplitude law for lost pairs of zeros, tested on fresh objects (23 Dec 2026)

**In short.** Round 214 found post hoc that a function $Z_b$ perturbed by $\varepsilon Z_p$ loses
$c\,\varepsilon^{3/2}N$ pairs of zeros with $c\approx0.53\,e^{-2.24\kappa}$, $\kappa=\mathrm{cov}(\ln|L_b|,\ln|L_p|)$ (14 shifted copies mod 5).
1. In a factorised amplitude model the exponent is exactly $-(3/2)^2=-\tfrac94$; the prefactor is not fixed by the model and is
   taken from the Gaussian model of round 214 ($c_{\rm gen}$ = 0.546, 0.554, 0.577 for $q$ = 5, 7, 13).
2. $\kappa=\tfrac12\mathrm{Re}\,[\ln L(1-iD,\psi)-\ldots]$, $\psi=\chi_b\bar\chi_p$, in closed form; it reproduces the 15 values of round 214.
3. Registered test on 31 fresh objects (7 conjugate families mod 13 and mod 7, 24 shifted copies mod 5, 7, 13), $\kappa$ from $-0.56$ to $+0.56$,
   $c$ from 0.13 to 2.2: slope $-2.39\pm0.08$, intercept $-0.01\pm0.02$, all 31 within a factor 1.5 (largest 1.37). All rules pass.

Registration: [round217.txt](../../../data/study/preregister/round217.txt) (commit 032af812, before any grid for $q=7,13$ and any count).
Code: [r217.py](../r217.py), independent check [r217_check.py](../r217_check.py).
Data: [r217_theory.json](../../../data/study/r217_theory.json), [r217_validate.json](../../../data/study/r217_validate.json),
[r217_run.json](../../../data/study/r217_run.json), [r217_check.json](../../../data/study/r217_check.json).
Earlier: [ASYMMETRY_22DEC.md](ASYMMETRY_22DEC.md) (round 214), [FRAGILITY_22DEC.md](FRAGILITY_22DEC.md) (round 206).
No literature search was made in this round.

## 1. Conventions

$\chi_k$ mod $q$ ($q$ prime): $\chi_k(g^j)=e^{2\pi ijk/(q-1)}$, $g=2$ for $q=5,13$, $g=3$ for $q=7$; $\bar\chi_k=\chi_{q-1-k}$; parity $a=k\bmod2$.
$W=\tau(\chi)/(i^a\sqrt q)$, $\omega=\sqrt W$; $\vartheta(t)=\tfrac t2\ln\tfrac q\pi+\mathrm{Im}\ln\Gamma(\tfrac14+\tfrac a2+\tfrac{it}2)$, $\ell=\vartheta'$;
$Z_k(t)=\omega_k^{-1}e^{i\vartheta(t)}L(\tfrac12+it,\chi_k)$ is real and $Z_k(-t)=Z_{q-1-k}(t)$.
Object: base $Z_b$, perturbation $Z_p(\cdot+D)$. Extrema of the completed base (zeros of $Z_b'+gZ_b$, $g=-\tfrac12\mathrm{Im}\,\psi(\tfrac14+\tfrac a2+\tfrac{it}2)$)
with $14\le t_c$; $v=Z_b(t_c)$, $z=Z_p(t_c+D)$. A pair is lost at $\varepsilon$ (first order) iff $|v|<|\varepsilon z|$ and $\varepsilon zv<0$.
$N$ = extrema of the base over all replicas; $k(e)$ = lost pairs at $|\varepsilon|=e$, both signs; $c(e)=k(e)/(2Ne^{3/2})$ (per sign), $c_\pm(e)=k_\pm(e)/(Ne^{3/2})$.
Estimator: median over the $e\in\{0.0132,0.0181,0.0247,0.0339,0.0464\}$ with $k(e)\ge30$ (at least three), else pooled over the five. Error: Poisson bootstrap, as a factor.
Replicas (related by $t\to-t$, derived from $Z_k(-t)=Z_{\bar k}(t)$): family $(Z_k,Z_{\bar k})$, $(Z_{\bar k},Z_k)$; shift $(Z_k,\pm D)$, $(Z_{\bar k},\pm D)$;
cross-modulus $(Z^5_1,Z^7_k(\cdot+D))$, $(Z^5_3,Z^7_{\bar k}(\cdot-D))$. $\varepsilon\to-\varepsilon$ is not a symmetry.
Heights: $q=5$ to 8000 (grid of round 206, 9879 zeros), $q=7$ to 5000 (6068 zeros), $q=13$ to 4700 (6121 zeros); step 0.025,
mean zero spacing at the top 0.717, 0.728, 0.684; derivative stencil 0.075.

## 2. Derivation (heuristic)

**Step 1 (rounds 206, 214).** Between two zeros at distance $g$ the extremum is $|v|=|C|g^2/8$ ($C$ the curvature). With the small-gap law
$P(g\ell/\pi<x)=Ax^3$:

$$P(\text{lost})=A\Big(\frac\ell\pi\Big)^38^{3/2}|\varepsilon|^{3/2}\,E\big[(|z|/|C|)^{3/2}\big].$$

**Step 2 (factorised amplitudes).** $\ln L(s,\chi)=\sum_p\sum_k\chi(p)^kp^{-ks}/k$; the terms of small primes vary on the scale $1/\ln p$, slow against the
zero spacing $\pi/\ell$. Model: $Z_b=e^Xw_b$, $Z_p=e^Yw_p$ locally, $(X,Y)$ jointly Gaussian, the zeros of $Z_b$ those of $w_b$ and independent of $X$.
Then $C=e^XC_w$, $z=e^Yz_w$ and

$$E\big[(|z|/|C|)^{3/2}\big]=E\big[e^{\frac32(Y-X)}\big]\cdot(\text{fast factor})=e^{\frac32(\mu_Y-\mu_X)+\frac98(\sigma_X^2+\sigma_Y^2)}\;e^{-\frac94\,\mathrm{cov}(X,Y)}\cdot(\ldots).$$

The exponent is $-2\cdot\tfrac98=-(\tfrac32)^2=-\tfrac94$. Inside a class with equal marginal laws of $X$, $Y$: $c(\kappa)/c(0)=e^{-\frac94\kappa}$.

**Step 3 (prefactor: not derived).** The split slow/fast is a convention, so $c(0)$ is not fixed by step 2. Registered: the constant of round 214's Gaussian
model for an independent perturbation of equal variance with the curvature weighted by its fourth power,

$$c_{\rm gen}=\frac{\pi^2}9\Big(\frac\ell\pi\Big)^38^{3/2}\Big(\frac{M_0}{M_4-M_2^2/M_0}\Big)^{3/4}\frac{E|x|^{5/2}E|y|^{3/2}}{2E|x|^4},\qquad M_k=2\,k!\sum_{j=-1}^kc_j\frac{\ell^{k-j}}{(k-j)!},$$

$c_j$ the Laurent coefficients of $\zeta(1+s)(1-q^{-1-s})$, moments averaged over the band. Values: 0.5461 ($q=5$, $[14,8000]$), 0.5540 ($q=7$, $[14,5000]$),
0.5772 ($q=13$, $[14,4700]$). Round 214's "0.538" used the family's conditional variance of $Z_2$ instead of $M_0$.

**Step 4 ($\kappa$; derived in the random-phase model).** With $U_p=p^{-it}$ independent and uniform, $\mathrm{cov}(\mathrm{Re}\,aU^k,\mathrm{Re}\,bU^k)=\tfrac12\mathrm{Re}\,a\bar b$, so for
$\psi=\chi_b\bar\chi_p$:

$$\kappa=\mathrm{cov}\big(\ln|L(\tfrac12+it,\chi_b)|,\ln|L(\tfrac12+i(t+D),\chi_p)|\big)=\frac12\mathrm{Re}\sum_p\sum_{k\ge1}\frac{(\psi(p)p^{iD})^k}{k^2p^k}
=\frac12\mathrm{Re}\Big[\ln L(1-iD,\psi)-\sum_p\sum_{k\ge2}\Big(\frac1k-\frac1{k^2}\Big)\frac{(\psi(p)p^{iD})^k}{p^k}\Big].$$

Family: $\psi=\chi^2$, $D=0$. Shifted copy: $L=\zeta(s)(1-q^{-s})$. Cross-modulus: $\psi$ mod 35. The correction is absolutely convergent (primes to $10^5$, tail below $2\cdot10^{-7}$).

Checks (computed): the truncated sum of round 214 ($p\le10^5$, $k\le4$) reproduces its 15 values to $4\cdot10^{-16}$ (family $-0.459147$, shift 137.5: $+0.220040$);
the closed form gives $-0.459798$ and $+0.220761$, at most $1.0\cdot10^{-3}$ from the old values (the truncation error of the conditionally convergent sum);
an independent sum over $p\le10^6$, $k\le8$ agrees with the closed form to $2.7\cdot10^{-4}$ on all replicas of the 38 objects.

**Step 5 (second-order candidate H2, heuristic).** Zero density $\rho=\tfrac1\pi(\ell-\mathrm{Re}\sum\ln p\,\chi_b(p)^kp^{-k/2-ikt})$. Close pairs per length $\propto\rho^4g^3$, curvature
$\propto\rho^2e^X$, so lost pairs per length $\propto\rho\,e^{\frac32(Y-X)}$ and

$$\text{H2}:\quad c=c_{\rm gen}\,e^{-\frac94\kappa-\frac32\kappa_1/\ell},\qquad\kappa_1=\frac12\mathrm{Re}\sum_{p,k}\ln p\,\frac{(\psi(p)p^{iD})^k}{k\,p^k}.$$

On round 214's old data the same picture predicts $\ln(\text{boost})=-(6/\ell)\kappa_1=-1.55\,\kappa_1$; the 14 old shifts give $-1.22\pm0.11$ (known before registration).

## 3. Result (computed; rules as registered)

Primary set, 31 objects; $c_{\rm pred}=c_{\rm gen}e^{-\frac94\kappa}$; error = bootstrap factor.

| object | $\kappa$ | $c_{\rm pred}$ | $c$ measured | $\times/$ | measured / predicted | lost pairs at 0.0464 |
|---|---|---|---|---|---|---|
| family $q=13$, $k=1$ (order 12) | $-0.0529$ | 0.650 | 0.890 | 1.10 | 1.37 | 211 |
| family $q=13$, $k=5$ (order 12) | $-0.0529$ | 0.650 | 0.710 | 1.10 | 1.09 | 194 |
| family $q=13$, $k=2$ (order 6) | $-0.2125$ | 0.931 | 1.180 | 1.09 | 1.27 | 268 |
| family $q=13$, $k=3$ (order 4) | $-0.2563$ | 1.028 | 1.251 | 1.08 | 1.22 | 286 |
| family $q=13$, $k=4$ (order 3) | $-0.2125$ | 0.931 | 0.971 | 1.08 | 1.04 | 250 |
| family $q=7$, $k=1$ (order 6) | $-0.2905$ | 1.065 | 0.945 | 1.09 | 0.89 | 270 |
| family $q=7$, $k=2$ (order 3) | $-0.2905$ | 1.065 | 1.101 | 1.09 | 1.03 | 279 |
| shift $q=5$, 53.2 | $-0.0003$ | 0.546 | 0.612 | 1.06 | 1.12 | 481 |
| shift $q=5$, 55.7 | $+0.1866$ | 0.359 | 0.321 | 1.09 | 0.90 | 266 |
| shift $q=5$, 65.0 | $-0.0718$ | 0.642 | 0.706 | 1.06 | 1.10 | 550 |
| shift $q=5$, 105.2 | $-0.4155$ | 1.390 | 1.349 | 1.04 | 0.97 | 1054 |
| shift $q=5$, 112.1 | $-0.3304$ | 1.148 | 1.081 | 1.05 | 0.94 | 850 |
| shift $q=5$, 120.0 | $+0.2732$ | 0.295 | 0.251 | 1.12 | 0.85 | 196 |
| shift $q=5$, 158.2 | $-0.2442$ | 0.945 | 0.848 | 1.06 | 0.90 | 657 |
| shift $q=5$, 231.4 | $-0.5031$ | 1.692 | 1.552 | 1.04 | 0.92 | 1196 |
| shift $q=5$, 233.9 | $+0.0148$ | 0.527 | 0.619 | 1.07 | 1.17 | 477 |
| shift $q=5$, 245.4 | $+0.4446$ | 0.201 | 0.157 | 1.14 | 0.78 | 131 |
| shift $q=5$, 267.8 | $-0.1582$ | 0.778 | 0.744 | 1.06 | 0.96 | 567 |
| shift $q=5$, 273.4 | $+0.0007$ | 0.544 | 0.647 | 1.07 | 1.19 | 510 |
| shift $q=5$, 292.7 | $-0.0013$ | 0.547 | 0.496 | 1.07 | 0.91 | 383 |
| shift $q=5$, 326.1 | $+0.5321$ | 0.165 | 0.128 | 1.14 | 0.78 | 104 |
| shift $q=5$, 337.9 | $+0.0993$ | 0.436 | 0.396 | 1.09 | 0.91 | 301 |
| shift $q=5$, 343.7 | $+0.3574$ | 0.244 | 0.215 | 1.11 | 0.88 | 180 |
| shift $q=7$, 149.3 | $-0.0000$ | 0.553 | 0.479 | 1.09 | 0.87 | 232 |
| shift $q=7$, 179.6 | $+0.0018$ | 0.551 | 0.548 | 1.10 | 0.99 | 280 |
| shift $q=7$, 217.8 (pooled eps) | $+0.5221$ | 0.171 | 0.158 | 1.16 | 0.93 | 67 |
| shift $q=7$, 231.8 | $-0.5423$ | 1.873 | 1.790 | 1.05 | 0.96 | 801 |
| shift $q=13$, 151.8 | $-0.0006$ | 0.577 | 0.671 | 1.09 | 1.16 | 290 |
| shift $q=13$, 177.3 | $+0.0016$ | 0.574 | 0.517 | 1.11 | 0.90 | 287 |
| shift $q=13$, 185.5 | $-0.5645$ | 2.052 | 2.232 | 1.05 | 1.09 | 964 |
| shift $q=13$, 280.7 | $+0.5595$ | 0.164 | 0.177 | 1.13 | 1.08 | 82 |

Secondary set and control (base $Z^5_1$ on $[14,5000]$, perturbation $Z^7_k$ normalised to equal variance):

| object | $\kappa$ | $c_{\rm pred}$ | $c$ measured | $\times/$ | measured / predicted |
|---|---|---|---|---|---|
| cross, $k=1$, $D=0$ | $+0.0593$ | 0.468 | 0.444 | 1.13 | 0.95 |
| cross, $k=5$, $D=0$ | $-0.1077$ | 0.682 | 0.650 | 1.10 | 0.95 |
| cross, $k=2$, $D=0$ | $-0.3189$ | 1.097 | 0.915 | 1.09 | 0.83 |
| cross, $k=4$, $D=0$ (pooled eps) | $+0.3453$ | 0.246 | 0.176 | 1.21 | 0.71 |
| control, $k=1$, $D=29.9$ | $+0.0009$ | 0.534 | 0.558 | 1.11 | 1.04 |
| control, $k=1$, $D=120.0$ | $-0.0003$ | 0.535 | 0.465 | 1.12 | 0.87 |
| control, $k=1$, $D=284.0$ | $-0.0000$ | 0.534 | 0.504 | 1.12 | 0.94 |

A perturbation of another modulus is not independent of the base (same phases $p^{-it}$; $\kappa$ up to $\pm0.35$ at $D=0$), so the control uses shifts
where the prime sum vanishes. No object was excluded; no base function has an extremum on the wrong side of the axis.

**Fit** of $y=\ln(c/c_{\rm gen})$ on $\kappa$ (unweighted least squares):

| set | points | slope | intercept | residual sd | correlation |
|---|---|---|---|---|---|
| primary | 31 | $-2.386\pm0.081$ | $-0.010\pm0.025$ | 0.136 | $-0.984$ |
| $q=7,13$ only | 15 | $-2.290\pm0.119$ | $+0.045\pm0.038$ | 0.140 | $-0.983$ |
| $q=5$ shifts only | 16 | $-2.432\pm0.104$ | $-0.053\pm0.030$ | 0.121 | $-0.987$ |
| predicted | | $-2.25$ | 0 | | |

Rms of $y$ about the law with no free constant: 0.138; about a constant: 0.733.

| rule | content | outcome |
|---|---|---|
| R1 | slope within $-\tfrac94\pm\max(3\,\mathrm{SE},0.45)$ | pass ($-2.386$, 1.7 SE) |
| R2 | intercept within $\pm\max(3\,\mathrm{SE},0.15)$ | pass ($-0.010$) |
| R3 | three quarters within a factor 1.5 | pass (31 of 31) |
| R4 | correlation $\le-0.8$, rms about the law below 0.6 of rms about a constant | pass ($-0.984$; 0.138 against 0.733) |
| R5 | new moduli alone: slope and intercept | pass |
| R6 | families: 5 of 7 within 1.5, mean $\ln$ ratio within $\max(3\,\mathrm{SE},\ln1.3)$ | pass (7 of 7; $+0.113\pm0.055$) |
| R7 | twins of equal $\kappa$: $\lvert\ln(c/c')\rvert\le\max(3\,\mathrm{SE},\ln1.25)$ | pass ($+0.226$, $+0.195$, $-0.152$; SE 0.137, 0.114, 0.127) |
| R8 | 8 anchors with $\lvert\kappa\rvert<0.02$: mean $y$ within $\max(3\,\mathrm{SE},0.15)$ | pass ($+0.026\pm0.046$) |
| R9 | control: each within 1.5, mean within $\max(3\,\mathrm{SE},0.2)$ | pass ($+0.042$, $-0.141$, $-0.058$; mean $-0.052\pm0.053$) |
| R10 | sign: $c_->c_+$ for the three families with $r\le-0.2$; share gap at least 0.08 | pass (gap 0.80 against 0.55) |
| S1 | cross-modulus: 3 of 4 within 1.5 | pass (4 of 4) |
| S2 | $y=a+b\kappa+d\,\kappa_1/\ell$: $d=-1.79\pm0.59$, $b=-1.87\pm0.19$ | registered verdict "H2 supported"; see below |
| fail criterion | slope outside 3 SE and outside 25 %, or R3 fails | not met |

**Signs (families).** $r$ = model correlation of the curvature with the perturbation; share = $c_-/(c_++c_-)$.

| family | $r$ | $c_+$ | $c_-$ | share measured | share predicted |
|---|---|---|---|---|---|
| $q=13$, $k=1$ | $-0.237$ | 0.544 | 1.258 | 0.698 | 0.770 |
| $q=13$, $k=2$ | $-0.281$ | 0.360 | 1.981 | 0.846 | 0.809 |
| $q=7$, $k=2$ | $-0.245$ | 0.319 | 1.955 | 0.860 | 0.777 |
| $q=13$, $k=5$ | $-0.044$ | 0.843 | 0.612 | 0.421 | 0.554 |
| $q=13$, $k=3$ | $-0.085$ | 1.034 | 1.441 | 0.582 | 0.604 |
| $q=13$, $k=4$ | $+0.016$ | 0.884 | 1.117 | 0.558 | 0.480 |
| $q=7$, $k=1$ | $-0.076$ | 0.701 | 1.348 | 0.658 | 0.594 |

Bootstrap factors of $c_\pm$: 1.09 to 1.20. The shares follow $r$ (which twin is asymmetric is predicted correctly in all three pairs); single shares are off by up to 0.13.

## 4. Reading

- **H1 stands on fresh objects.** Over a factor 17 in $c$ (0.128 to 2.232) one number from the primes predicts the count with rms 14 %, on two new moduli,
  for conjugate families, shifted copies and cross-modulus pairs, with the prefactor of the Gaussian model. Status: heuristic law, computed on 38 objects; no theorem.
- **Scatter.** The residual (0.138) is 1.6 times the bootstrap error (0.087; $\chi^2=87.6$ on 31 points): about 0.11 is not sampling noise.
  The bootstrap ignores that the $\pm D$ replicas share base extrema. Not registered: a fit weighted by the bootstrap errors gives slope $-2.233\pm0.046$, intercept $+0.003\pm0.015$.
- **H2 is not settled.** The registered three-way criterion says "H2 supported" ($d=-1.79\pm0.59$ against $-\tfrac32$), but with $\kappa_1$ in the fit the coefficient of $\kappa$ drops to $-1.87$,
  $\mathrm{corr}(\kappa,\kappa_1/\ell)=0.92$, and H2 with its fixed coefficients has rms 0.149 against 0.138 for H1. The criterion was too loose for two regressors this collinear.
- **Twins (post hoc, not registered).** In all three twin pairs the family with the large $|r|$ has the larger sign-blind constant ($\ln$ ratio $+0.23$, $+0.19$, $+0.15$);
  the Gaussian model's own mean $(c_+^{\rm Palm}+c_-^{\rm Palm})/2c_{\rm gen}$ predicts $+0.12$, $+0.17$, $+0.11$. So $r$ acts on the mean as well as on the split; each pair alone is inside its tolerance.
- **Old object, new estimator (not fresh).** The mod-5 family: 1.406 $\times/$ 1.06 against $0.5461\,e^{\frac94\cdot0.4598}=1.537$.

## 5. Independent check ([r217_check.py](../r217_check.py)), all lines pass

- $\kappa$ by a plain prime sum with its own sieve ($p\le10^6$, $k\le8$): at most $2.7\cdot10^{-4}$ from the closed form, all replicas.
- $L$ by mpmath (Hurwitz zeta) on $[300,330]$, 601 points: the grids agree to $9.6\cdot10^{-11}$ ($q=7$, 4 characters) and $1.2\cdot10^{-10}$ ($q=13$, 10 characters).
- All counts by another extremum finder (cubic spline, bisection on $Z'+gZ$, no finite differences): 38 objects $\times$ 5 $\varepsilon$ $\times$ 3 counts, largest difference 1 pair; 32555 lost pairs in all; constants agree to 0.3 %.
- $c_{\rm gen}$ from its own Laurent coefficients: $9\cdot10^{-5}$. Own fit: slope $-2.385\pm0.081$, intercept $-0.010\pm0.025$; R1, R2, R3 pass.
- Before the run ([r217_validate.json](../../../data/study/r217_validate.json)): generalised code against the stored mod-5 grid $2.8\cdot10^{-12}$; 18 values mod 7, 13 against mpmath $5.4\cdot10^{-12}$;
  $E[Z_1Z_2]=0.732255$; the Davenport-Heilbronn zero $0.8085171825+85.6993484854i$; round 214's $c_+=0.4675$, $c_-=2.2748$, control 0.3393.
- Limits of the check: the mpmath window covers 30 of 5000 in height; counts are first-order counts (extrema below $|\varepsilon z|$), not zeros located off the line.

## 6. Registration slips

- The first theory run was stopped after 5 CPU minutes (the scan of $\kappa(D)$ by mpmath was too slow); the scan now uses the truncated prime sum. No data involved.
- `mpmath.dirichlet` with a double-precision character table leaves a pole at $s=1$ (the table does not sum to zero exactly); replaced by a Hurwitz form with the digamma form at $s=1$ before any registered number.
- Heights for $q=7,13$ were first set to 4000 (4712 and 5107 zeros: a zero-count formula off by a factor 2); raised to 5000 and 4700 before the registration.
- $c_{\rm gen}$ for $q=5$ is 0.546, not the 0.538 quoted in round 214 and in the task (see section 2, step 3). Stated in the registration.
- S2's criterion (tolerance 0.5, two collinear regressors) cannot separate H1 from H2; its verdict is quoted with that caveat.
- The registration budgets the check at 4 CPU minutes; it took 2.2. Total CPU of the round: about 13 minutes.
- In the primary set 7 objects have fewer than 30 pairs at the one or two smallest $\varepsilon$; the median then runs over the qualifying $\varepsilon$ (registered rule). One primary object (shift $q=7$, 217.8) and one secondary object (cross, $k=4$) are pooled over all five. All cross-modulus and control objects have fewer than 30 pairs at the two smallest $\varepsilon$.

## 7. Classical and ours

Classical: the random-phase model of $\ln|L|$ from the Euler product, Selberg's central limit theorem and its joint version for several $L$-functions.
Ours (heuristic and computed, no theorem; no search made in this round): the law $c=c_{\rm gen}e^{-\frac94\kappa}$ for the count of lost pairs, $\kappa$ and $\kappa_1$ in closed form as its inputs, the test on 38 objects.

## 8. Lesson and next step

- A post-hoc line survived a registered test with fresh moduli, fresh shifts and a fail criterion: the selection of objects by the predictor alone (extreme and zero $\kappa$) gave a lever arm of 1.1 in $\kappa$ and a slope error of 0.08.
- "Another modulus" is not a control: the two functions share the primes. A control needs $\kappa=0$ from the prime sum.
- A three-way rule on a second regressor needs the collinearity checked before registration (0.92 here).
- Obstacle for a derivation of the prefactor: the split of $\ln|L|$ into a slow amplitude and a fast factor. Its assumptions: the zeros do not feel $X$; the prime sum runs over all primes.
  To break next: (i) objects chosen to separate $\kappa$ from $\kappa_1$ (shifts with $\kappa=0$ and $\kappa_1/\ell=\pm0.15$) to decide H2; (ii) the sign-blind mean with the factor of $r$ from the Gaussian model (the twin effect), registered;
  (iii) the same test at a second height band to see whether the exponent stays $-\tfrac94$ as $\ell$ grows.
