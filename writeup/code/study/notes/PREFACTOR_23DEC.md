# Round 224: the prefactor of the $\varepsilon^{3/2}$ law for lost pairs of zeros (23 Dec 2026)

**In short.** $Z_b+\varepsilon Z_p$ loses $c_\pm\,\varepsilon^{3/2}N$ pairs of zeros per sign of $\varepsilon$; round 217 had $c=c_{\rm gen}e^{-\frac94\kappa}$ with $c_{\rm gen}$ from a Gaussian model and no law for the two signs.
1. For the circular unitary ensemble the law is exact: two eigenvalues at distance $g$ leave the others tilted by $|\Lambda|^4$, so $P(\text{extremum height}<x)=\tfrac{4}{3\pi N}E_{N-2}|\Lambda|^{5/2}\,x^{3/2}$, with Keating-Snaith moments and no Monte Carlo.
2. Law with no fitted constant: $c_\pm=c_0\,F\,G_\pm$: $c_0$ the independent prefactor, $F$ the exact Euler factor of $E[(|L_p|/|L_b|)^{3/2}]$, $G_\pm$ a Gaussian linear layer at a close pair that carries the sign split.
3. Registered test on 43 fresh objects (moduli 7, 11, 13): with $c_0$ from the base's own extremum heights, measured/predicted $=0.95$, rms 0.108 against 0.186 for round 217's law; share of the minus sign: slope $1.03\pm0.04$, 18 of 18 on the predicted side. The pure random-matrix prefactor is low by a stable factor 1.13.

Registration: [round224.txt](../../../data/study/preregister/round224.txt) (commit cdee87c0, before the $q=11$ grid and any count on the fresh objects).
Code: [r224.py](../r224.py), independent check [r224_check.py](../r224_check.py).
Data: [r224_rmt.json](../../../data/study/r224_rmt.json), [r224_ingredients.json](../../../data/study/r224_ingredients.json), [r224_ingredients11.json](../../../data/study/r224_ingredients11.json),
[r224_precheck.json](../../../data/study/r224_precheck.json), [r224_theory.json](../../../data/study/r224_theory.json), [r224_run.json](../../../data/study/r224_run.json), [r224_check.json](../../../data/study/r224_check.json).
Earlier: [AMPLITUDE_23DEC.md](AMPLITUDE_23DEC.md) (round 217), [ASYMMETRY_22DEC.md](ASYMMETRY_22DEC.md) (round 214), [FRAGILITY_22DEC.md](FRAGILITY_22DEC.md) (round 206), [CROSSZEROS_23DEC.md](CROSSZEROS_23DEC.md) (round 222).
No literature search was made. The Keating-Snaith moment formula and the matching of the pair correlation to a matrix size $N_{\rm eff}$ (Bogomolny and others) are quoted from memory.

## 1. Conventions

As in round 217. $\chi_k$ mod $q$ with generator 2 ($q=5,11,13$) or 3 ($q=7$); $Z_k$ real on the line, $Z_k(-t)=Z_{q-1-k}(t)$; $\ell=\vartheta'(t)$;
$M_0=E Z^2=(1-\tfrac1q)(2\ell+2\gamma+\tfrac{2\ln q}{q-1})$. Object: base $Z_b$, perturbation $Z_p(\cdot+D)$. At an extremum $t_c$ of the completed base
($Z_b'+gZ_b=0$, $t_c\ge14$): $v=Z_b(t_c)$, $z=Z_p(t_c+D)$, $C=Z_b''(t_c)$.

**Which change of the zero count is counted (proved, first order).** A pair of real zeros exists around $t_c$ iff $vC<0$ (negative minimum or positive maximum).
It is lost at $\varepsilon$ iff $v+\varepsilon z$ has the sign of $C$: $|v|<|\varepsilon z|$ and $\varepsilon zv<0$. A new pair would need an extremum with $vC>0$;
the completed functions have none (0 among all extrema of this round), so the law counts lost pairs only.
"$+$" means $\varepsilon>0$: $zv<0$, that is $z$ and $C$ of equal sign.
$N$ = extrema of the base over the replicas; $c(e)=k(e)/(2Ne^{3/2})$, $c_\pm(e)=k_\pm(e)/(Ne^{3/2})$; estimator of round 217 (median over the
$e\in\{0.0132,0.0181,0.0247,0.0339,0.0464\}$ with at least 30 pairs, else pooled); error by Poisson bootstrap, as a factor. Share of the minus sign: $k_-/(k_++k_-)$ at $e=0.0464$.
Grid step 0.025, 6th-order stencil 0.075. Heights: $q=5$ to 8000, $q=7$ to 5000, $q=13$ to 4700, $q=11$ to 4800 (6100 zeros, built after the registration).

## 2. Derivation

**Step 1 (proved, local).** Between two zeros at distance $g\to0$: $|v|=|C|g^2/8$. If pairs of gap $g$ and curvature $C$ have density $A g^2\,dg$ per length times a law $\mu$ of $C$ (the Palm law at a double zero), then

$$\#\{\text{extrema with }|v|<x\}\text{ per length}=\frac{8^{3/2}}{3}\,A\,E_\mu|C|^{-3/2}\,x^{3/2},\qquad \text{lost per sign}=\frac12\cdot\frac{8^{3/2}}{3}\,A\,E_\mu\big[(|z|/|C|)^{3/2}\big]\,\varepsilon^{3/2}.$$

A Gaussian process has $A g$ and weight $C^2$ instead (Kac-Rice: linear in $\varepsilon$); the power $\tfrac32$ is the quadratic repulsion.

**Step 2 (proved for CUE($N$)).** The eigenvalue density is $\propto\prod_{j<k}|e^{i\theta_j}-e^{i\theta_k}|^2$. Fix $\theta_{1,2}=\theta\mp g/2$: the density of ordered pairs is

$$\frac{g^2}{4\pi^2}\,E_{N-2}\big[|\Lambda(\theta_1)|^2|\Lambda(\theta_2)|^2\big]\to\frac{g^2}{4\pi^2}E_{N-2}|\Lambda|^4=\frac{N^2(N^2-1)}{48\pi^2}g^2,$$

and the other $N-2$ eigenvalues are CUE($N-2$) tilted by $|\Lambda(\theta)|^4$, $\Lambda$ their characteristic polynomial. With $|Z(\theta)|=\prod_j|e^{i\theta}-e^{i\theta_j}|$ the curvature is $|C|=2|\Lambda_{N-2}|$ and $|v|=|\Lambda_{N-2}|g^2/4$. So

$$P(|v|<x)=B_N\,x^{3/2},\qquad B_N=\frac{4}{3\pi N}\,E_{N-2}|\Lambda|^{5/2},\qquad E_N|\Lambda|^s=\prod_{j=1}^N\frac{\Gamma(j)\Gamma(j+s)}{\Gamma(j+s/2)^2}.$$

The "fourth power of the curvature" of round 214 is therefore exact; what was wrong there is the Gaussian law of the curvature. For $N=2$: $B_2=\tfrac{4}{6\pi}$, checked by hand ($v=4\sin^2(g/4)$, gap density $\tfrac1\pi\sin^2(g/2)$).
In the same way the mean over eigenvalues of $|Z'|^{-3/2}$ is $J_N=E_{N-1}|\Lambda|^{1/2}/N$ (tilt $|\Lambda|^2$), hence

$$B_N=\frac{4}{3\pi}\,K(N)\,N^{3/2}J_N,\qquad K(N)=\frac{E_{N-2}|\Lambda|^{5/2}}{N^{3/2}E_{N-1}|\Lambda|^{1/2}},\qquad K(2)=0.3278,\ K(4)=0.507,\ K(\infty)=\frac{G(\tfrac94)^2G(\tfrac32)}{G(\tfrac72)G(\tfrac54)^2}=0.6974 .$$

Equivalently the Palm ratio $P=E_{\rm pairs}[(N^2/|C|)^{3/2}]/E_{\rm zeros}[(N/|Z'|)^{3/2}]=4.244\,K(N)/(1-N^{-2})$, from 1.85 ($N=2$) to 2.96 ($N=\infty$).
Monte Carlo (random-matrix constant; CUE(6), 60000 matrices, seed 224): $J$ 0.1945 (exact 0.1962); Palm moment 0.0918 on pairs of gap below 0.2 (limit 0.0938);
$B(x)$ = 0.61 at $x=0.02$, 0.63 at 0.05 (limit 0.696 as $x\to0$; relative error 0.04, 0.02; a second seed gives 0.67 at 0.02): at usable $x$ the count is 5 to 10 % under the limit.

**Step 3 ($c_0$, version A; heuristic).** Hybrid model $Z_b=e^{X}\,\Lambda_N(\theta(t))$, $d\theta/dt=2\ell/N$, with $X$ a prime amplitude independent of the matrix: both $B$ and $J$ carry the same factor $E e^{-\frac32X}$, so

$$c_0^{A}=\frac{2}{3\pi}\,\Big\langle K(N_{\rm eff})\Big(\frac{2\ell\sqrt{M_0}}{|Z_b'(\gamma)|}\Big)^{3/2}\Big\rangle_{\rm zeros}\;E\Big[\Big(\frac{|Z_p|}{\sqrt{M_0}}\Big)^{3/2}\Big].$$

$N$ is not fixed by the model. Registered choice: $N_{\rm eff}=(1-a)^{-1/2}$, $a$ the coefficient of the small-gap law relative to GUE (CUE($N$) has $a=1-N^{-2}$), from the pair correlation with its prime terms,
$R_2=1+\mathrm{Re}[D(1+ir)+e^{-2i\ell r}|\zeta_q(1+ir)|^2A(ir)]/(2\ell^2)$ at $r=0.03$ (code of round 222). $K$ at non-integer $N$ by the Barnes $G$ continuation of the product.
The two moments (over all zeros of the base; over all $t$ for the perturbation) are measured single-function numbers; they contain the arithmetic factor.

**Step 3' ($c_0$, version B; computed from single-function data).** The count that the base's own extremum heights give against an independent draw from the marginal law of $|Z_p|/\sqrt{M_0}$, same $\varepsilon$ and estimator:
$c_0^{B}=\mathrm{median}_e\,\frac{1}{2Ne^{3/2}}\sum_{\rm extrema}P\big(|Z_p|/\sqrt{M_0}>|v|/(e\sqrt{M_0})\big)$. This is step 1 with the measured small-height law; it uses no joint statistic of base and perturbation.

**Step 4 ($F$; derived in the random-phase model).** With independent uniform phases $p^{-it}$ the dependence of the amplitudes is an Euler product,

$$F=\prod_p\frac{I_p(w_p)}{I_p^+I_p^-},\qquad I_p(w)=\Big\langle\big|1-\tfrac{w e^{i\theta}}{\sqrt p}\big|^{-3/2}\big|1-\tfrac{e^{i\theta}}{\sqrt p}\big|^{3/2}\Big\rangle_\theta,\quad w_p=\overline{\psi(p)p^{iD}},\ \psi=\chi_b\bar\chi_p,$$

$I_p^\pm=\langle|1-e^{i\theta}/\sqrt p|^{\pm3/2}\rangle$. To second order $\ln(I_p/I_p^+I_p^-)=-\tfrac94\cdot\tfrac{\mathrm{Re}\,w_p}{2p}$, so $F\to e^{-\frac94\kappa}$ (round 217); primes up to 400 by quadrature, the rest in this limit.
The small primes are far from Gaussian: at $\kappa=0$ $F$ is 0.86 to 0.95, at $\kappa=-0.52$ it is 2.47 against 3.22.

**Step 5 ($G_\pm$; heuristic, Gaussian).** Given $Z_b=Z_b'=0$ the pair $(C,z)$ is taken Gaussian with the tilt of step 2:

$$G_\pm=\Big\langle\Big(\frac{s_2^2}{M_0}\Big)^{3/4}\frac{J_\pm(r)}{J_+(0)}\Big\rangle_\Phi,\qquad J_\pm(r)=E\big[|x|^{5/2}|y|^{3/2};\,xy\gtrless0\big],$$

$s_2^2$ the conditional variance of $z$, $r$ its conditional correlation with $C$. Cross moments from the diagonal of the approximate functional equation (generalising fact 2088):

$$E\big[Z_b^{(i)}(t)Z_p^{(j)}(t+D)\big]=2\,\mathrm{Re}\big[i^i(-i)^j\,e\,e^{-i\Phi}m_{i+j}\big],\quad m_k=k!\sum_{j\le k}d_j\frac{\ell^{k-j}}{(k-j)!},\quad e=\frac{\omega_p}{\omega_b}e^{i(\vartheta_b-\vartheta_p)},$$

$d_j$ the Taylor coefficients of $L(1-iD+z,\psi)$. $D=0$: $\Phi=0$. Shifted copy: $\Phi=\vartheta(t+D)-\vartheta(t)$ sweeps hundreds of turns over the height range and is taken uniform, so $G_+=G_-$; the term from the pole of $\zeta$ at $z=iD$ (size $1/D$) is dropped.
For an independent perturbation $G_\pm=1$ and the split is 1.

**Symmetry (proved; checked).** $t\to-t$ maps $(Z_k,Z_j)$ to $(Z_{q-1-k},Z_{q-1-j})$. For characters of mixed parity $\vartheta_b-\vartheta_p\to\pm\pi/4$ changes sign, so the conjugate pair has other cross moments
(for example $E[Z_bZ_p]=+1.58$ against $-0.85$) and is a separate object. Formula against grid for $E[Z_bZ_p]$ on the 18 pair objects: largest difference 0.010 on values from $-2.46$ to $+2.78$.

**The law.** $c_\pm=c_0\,F\,G_\pm$, sign-blind $c=c_0F\,(G_++G_-)/2$, share of the minus sign $G_-/(G_++G_-)$.

## 3. Ingredients on known data (before the registration; computed)

| | $q=5$ | $q=7$ | $q=13$ | $q=11$ (after) |
|---|---|---|---|---|
| mean $\ell$ over the zeros | 3.945 | 3.880 | 4.155 | 4.08 |
| small-gap coefficient $a$, measured (gaps below 0.3) | 0.632 | 0.613 | 0.705 | 0.661 |
| $a$ from the pair-correlation formula | 0.682 | 0.680 | 0.720 | 0.709 |
| $N_{\rm eff}$, $K(N_{\rm eff})$ | 1.78, 0.285 | 1.78, 0.285 | 1.90, 0.309 | |
| Palm ratio $P$ measured (gaps below 0.35) | 2.28 | 2.34 | 2.37 | 2.40 |
| $P$ of CUE($N_{\rm eff}$); of $N=\infty$ | 1.77; 2.96 | 1.77; 2.96 | 1.83; 2.96 | 1.81; 2.96 |
| $E(\lvert Z\rvert/\sqrt{M_0})^{3/2}$ (Gaussian 0.860) | 0.755 | 0.751 | 0.738 | |
| $c_0^{B}$ | 0.597 | 0.618 | 0.797 | 0.746 (registered transfer 0.732) |
| $c_0^{A}$ | 0.510 | 0.530 | 0.661 | 0.620 (0.617) |
| $c_0^{B}/c_0^{A}$ | 1.17 | 1.17 | 1.20 | 1.19 |
| $c_{\rm gen}$ of round 217 | 0.546 | 0.554 | 0.577 | 0.572 |

Averages over the complex characters of the modulus (2, 4, 10, 8 functions); single functions scatter by 3 to 6 % in $c_0^B$.
Reading: the small-gap coefficient is 0.61 to 0.71 of GUE and the formula is 2 to 11 % above the measurement. Version A is low by a stable factor 1.17 to 1.20; the ingredient is the Palm moment, measured 1.29 times the CUE($N_{\rm eff}$) value, partly offset by $a$.
No single matrix size fits both: $a$ asks for $N\approx1.6$ to 1.8, $P$ for $N\approx4$.

Full law on the 46 known objects (31 of round 217, 14 shifts of round 214, the mod-5 family), $y=\ln(c_{\rm measured}/c_{\rm predicted})$:

| set | law B: mean, rms | law A: mean | round 217's law: mean, rms |
|---|---|---|---|
| all 46 | $-0.031\pm0.018$, 0.124 | $+0.132$ | $-0.018\pm0.019$, 0.127 |
| in scope (43) | $-0.056\pm0.011$, 0.091 | $+0.106$ | $-0.014$, 0.125 |
| families (8) | $-0.013\pm0.018$, 0.049 | $+0.162$ | $+0.088$, 0.168 |
| shifts in scope (35) | $-0.066\pm0.012$, 0.098 | $+0.094$ | $-0.037$, 0.113 |
| out of scope (3) | $+0.331$ | | $-0.082$ |

Bootstrap error (rms) 0.08. Known families: share of the minus sign, measured on predicted: slope $0.976\pm0.205$. Scope: the three known shifts with $\kappa>0.52$ and conditional variance ratio $s_{2,\min}^2=0.28, 0.38, 0.42$
are under-predicted by 1.53, 1.39, 1.27; the registered scope is $s_{2,\min}^2\ge0.45$ (post hoc on known data).

## 4. Registered test (43 fresh objects; computed)

Objects: 21 shifted copies ($q=7$: 8, $q=13$: 8, $q=11$: 5), the 4 conjugate families mod 11, 8 non-conjugate pairs mod 7 (all of mixed parity), 10 pairs mod 13 (6 of equal parity, 4 mixed), chosen by theory only.
Columns: $c$ = sign-blind constant; $\times/$ = bootstrap factor; B = measured over law B; 217 = measured over $c_{\rm gen}e^{-\frac94\kappa}$.

| object | $\kappa$ | $F$ | $G_+$ / $G_-$ | $c$ law B | $c$ measured | $\times/$ | B | 217 | $c_+$ / $c_-$ law B | $c_+$ / $c_-$ measured | share predicted | share measured |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| shift $q=$7 $D=$117.5 | $+0.293$ | 0.490 | 0.877 / 0.877 | 0.267 | 0.221 | 1.12 | 0.83 | 0.77 | 0.267 / 0.267 | 0.211 / 0.236 | 0.500 | 0.543 |
| shift $q=$7 $D=$122.9 | $-0.520$ | 2.473 | 1.057 / 1.057 | 1.624 | 1.685 | 1.06 | 1.04 | 0.94 | 1.624 / 1.624 | 1.786 / 1.517 | 0.500 | 0.476 |
| shift $q=$7 $D=$132.0 | $+0.000$ | 0.869 | 1.009 / 1.009 | 0.545 | 0.500 | 1.10 | 0.92 | 0.90 | 0.545 / 0.545 | 0.521 / 0.452 | 0.500 | 0.489 |
| shift $q=$7 $D=$161.6 | $+0.001$ | 0.939 | 1.104 / 1.104 | 0.644 | 0.625 | 1.09 | 0.97 | 1.13 | 0.644 / 0.644 | 0.557 / 0.713 | 0.500 | 0.529 |
| shift $q=$7 $D=$203.1 | $-0.249$ | 1.406 | 1.035 / 1.035 | 0.904 | 0.842 | 1.08 | 0.93 | 0.87 | 0.904 / 0.904 | 0.862 / 0.872 | 0.500 | 0.504 |
| shift $q=$7 $D=$243.7 | $+0.022$ | 0.871 | 1.081 / 1.081 | 0.585 | 0.556 | 1.09 | 0.95 | 1.06 | 0.585 / 0.585 | 0.574 / 0.538 | 0.500 | 0.508 |
| shift $q=$7 $D=$308.6 | $+0.564$ | 0.290 | 0.456 / 0.456 | 0.082 | 0.139 | 1.18 | 1.68 | 0.89 | 0.082 / 0.082 | 0.154 / 0.123 | 0.500 | 0.474 | out of scope
| shift $q=$7 $D=$318.9 | $+0.000$ | 0.953 | 1.105 / 1.105 | 0.654 | 0.592 | 1.11 | 0.91 | 1.07 | 0.654 / 0.654 | 0.675 / 0.546 | 0.500 | 0.456 |
| shift $q=$13 $D=$58.3 | $+0.002$ | 0.863 | 1.025 / 1.025 | 0.718 | 0.633 | 1.09 | 0.88 | 1.10 | 0.718 / 0.718 | 0.744 / 0.595 | 0.500 | 0.476 |
| shift $q=$13 $D=$86.7 | $+0.001$ | 0.866 | 1.022 / 1.022 | 0.718 | 0.596 | 1.09 | 0.83 | 1.04 | 0.718 / 0.718 | 0.602 / 0.616 | 0.500 | 0.503 |
| shift $q=$13 $D=$145.8 | $-0.000$ | 0.913 | 1.112 / 1.112 | 0.823 | 0.802 | 1.07 | 0.97 | 1.39 | 0.823 / 0.823 | 0.790 / 0.833 | 0.500 | 0.505 |
| shift $q=$13 $D=$199.7 | $+0.536$ | 0.309 | 0.647 / 0.647 | 0.162 | 0.187 | 1.13 | 1.15 | 1.08 | 0.162 / 0.162 | 0.197 / 0.206 | 0.500 | 0.523 |
| shift $q=$13 $D=$295.1 | $-0.533$ | 2.543 | 1.046 / 1.046 | 2.156 | 2.127 | 1.06 | 0.99 | 1.11 | 2.156 / 2.156 | 2.060 / 2.151 | 0.500 | 0.499 |
| shift $q=$13 $D=$310.8 | $-0.267$ | 1.551 | 1.061 / 1.061 | 1.335 | 1.281 | 1.06 | 0.96 | 1.22 | 1.335 / 1.335 | 1.231 / 1.329 | 0.500 | 0.509 |
| shift $q=$13 $D=$324.1 | $+0.000$ | 0.901 | 1.045 / 1.045 | 0.764 | 0.667 | 1.09 | 0.87 | 1.16 | 0.764 / 0.764 | 0.773 / 0.572 | 0.500 | 0.491 |
| shift $q=$13 $D=$344.3 | $+0.269$ | 0.540 | 1.061 / 1.061 | 0.464 | 0.423 | 1.11 | 0.91 | 1.35 | 0.464 / 0.464 | 0.406 / 0.412 | 0.500 | 0.484 |
| shift $q=$11 $D=$113.1 | $-0.001$ | 0.856 | 1.006 / 1.006 | 0.630 | 0.584 | 1.07 | 0.93 | 1.02 | 0.630 / 0.630 | 0.553 / 0.628 | 0.500 | 0.488 |
| shift $q=$11 $D=$171.6 | $+0.546$ | 0.302 | 0.621 / 0.621 | 0.137 | 0.169 | 1.14 | 1.23 | 1.01 | 0.137 / 0.137 | 0.138 / 0.201 | 0.500 | 0.631 | out of scope
| shift $q=$11 $D=$185.5 | $-0.582$ | 2.796 | 1.046 / 1.046 | 2.140 | 2.253 | 1.05 | 1.05 | 1.06 | 2.140 / 2.140 | 2.258 / 2.248 | 0.500 | 0.494 |
| shift $q=$11 $D=$205.7 | $-0.000$ | 0.907 | 1.079 / 1.079 | 0.717 | 0.628 | 1.09 | 0.88 | 1.10 | 0.717 / 0.717 | 0.576 / 0.766 | 0.500 | 0.536 |
| shift $q=$11 $D=$275.0 | $-0.018$ | 0.922 | 1.064 / 1.064 | 0.718 | 0.641 | 1.09 | 0.89 | 1.08 | 0.718 / 0.718 | 0.637 / 0.678 | 0.500 | 0.508 |
| family $q=$11 k=1 | $-0.111$ | 1.153 | 0.324 / 2.101 | 1.023 | 0.973 | 1.10 | 0.95 | 1.33 | 0.273 / 1.774 | 0.186 / 1.746 | 0.867 | 0.903 |
| family $q=$11 k=2 | $-0.237$ | 1.434 | 0.439 / 1.804 | 1.178 | 1.122 | 1.08 | 0.95 | 1.15 | 0.461 / 1.894 | 0.403 / 1.875 | 0.804 | 0.840 |
| family $q=$11 k=3 | $-0.237$ | 1.434 | 1.680 / 0.489 | 1.138 | 1.060 | 1.09 | 0.93 | 1.09 | 1.764 / 0.513 | 1.720 / 0.450 | 0.225 | 0.242 |
| family $q=$11 k=4 | $-0.111$ | 1.153 | 0.591 / 1.403 | 0.842 | 0.929 | 1.08 | 1.10 | 1.27 | 0.499 / 1.184 | 0.471 / 1.359 | 0.704 | 0.760 |
| pair $q=$7 base 1 pert 2 | $-0.034$ | 0.972 | 0.342 / 1.980 | 0.677 | 0.700 | 1.14 | 1.03 | 1.17 | 0.200 / 1.155 | n/a / 1.348 | 0.853 | 0.974 |
| pair $q=$7 base 2 pert 1 | $-0.034$ | 0.972 | 0.342 / 1.980 | 0.655 | 0.710 | 1.14 | 1.08 | 1.19 | 0.193 / 1.118 | n/a / 1.370 | 0.853 | 0.965 |
| pair $q=$7 base 1 pert 4 | $+0.012$ | 0.874 | 0.252 / 2.161 | 0.633 | 0.627 | 1.14 | 0.99 | 1.16 | 0.132 / 1.135 | n/a / 1.165 | 0.896 | 0.935 |
| pair $q=$7 base 4 pert 1 | $+0.012$ | 0.874 | 0.252 / 2.161 | 0.684 | 0.727 | 1.14 | 1.06 | 1.35 | 0.143 / 1.225 | n/a / 1.240 | 0.896 | 0.894 |
| pair $q=$7 base 5 pert 4 | $-0.034$ | 0.972 | 1.166 / 0.714 | 0.586 | 0.555 | 1.16 | 0.95 | 0.93 | 0.727 / 0.445 | 0.624 / 0.487 | 0.380 | 0.455 |
| pair $q=$7 base 4 pert 5 | $-0.034$ | 0.972 | 1.166 / 0.714 | 0.593 | 0.517 | 1.15 | 0.87 | 0.87 | 0.735 / 0.450 | 0.603 / 0.432 | 0.380 | 0.426 |
| pair $q=$7 base 5 pert 2 | $+0.012$ | 0.874 | 0.510 / 1.352 | 0.522 | 0.579 | 1.15 | 1.11 | 1.07 | 0.286 / 0.758 | 0.356 / 0.802 | 0.726 | 0.662 |
| pair $q=$7 base 2 pert 5 | $+0.012$ | 0.874 | 0.510 / 1.352 | 0.473 | 0.504 | 1.16 | 1.06 | 0.93 | 0.259 / 0.687 | 0.301 / 0.706 | 0.726 | 0.727 |
| pair $q=$13 base 1 pert 5 | $-0.213$ | 1.373 | 1.000 / 0.915 | 1.066 | 1.095 | 1.09 | 1.03 | 1.18 | 1.113 / 1.019 | 0.773 / 1.369 | 0.478 | 0.621 |
| pair $q=$13 base 5 pert 1 | $-0.213$ | 1.373 | 1.000 / 0.915 | 0.995 | 1.084 | 1.09 | 1.09 | 1.16 | 1.040 / 0.951 | 0.949 / 1.221 | 0.478 | 0.562 |
| pair $q=$13 base 1 pert 3 | $-0.053$ | 1.031 | 0.297 / 2.174 | 1.032 | 0.916 | 1.10 | 0.89 | 1.41 | 0.248 / 1.817 | 0.180 / 1.643 | 0.880 | 0.894 |
| pair $q=$13 base 3 pert 1 | $-0.053$ | 1.031 | 0.297 / 2.174 | 1.040 | 0.853 | 1.10 | 0.82 | 1.31 | 0.250 / 1.831 | 0.116 / 1.601 | 0.880 | 0.930 |
| pair $q=$13 base 3 pert 5 | $-0.053$ | 1.031 | 0.955 / 0.900 | 0.781 | 0.832 | 1.11 | 1.06 | 1.28 | 0.804 / 0.758 | 0.737 / 0.862 | 0.485 | 0.537 |
| pair $q=$13 base 5 pert 3 | $-0.053$ | 1.031 | 0.955 / 0.900 | 0.724 | 0.769 | 1.10 | 1.06 | 1.18 | 0.745 / 0.703 | 0.695 / 0.852 | 0.485 | 0.556 |
| pair $q=$13 base 4 pert 5 | $+0.168$ | 0.654 | 1.839 / 0.331 | 0.585 | 0.513 | 1.15 | 0.88 | 1.30 | 0.991 / 0.178 | 0.924 / n/a | 0.153 | 0.091 |
| pair $q=$13 base 5 pert 4 | $+0.168$ | 0.654 | 1.839 / 0.331 | 0.577 | 0.462 | 1.15 | 0.80 | 1.17 | 0.977 / 0.176 | 0.849 / n/a | 0.153 | 0.121 |
| pair $q=$13 base 1 pert 2 | $+0.168$ | 0.654 | 0.255 / 2.150 | 0.646 | 0.530 | 1.16 | 0.82 | 1.34 | 0.137 / 1.155 | n/a / 0.965 | 0.894 | 0.940 |
| pair $q=$13 base 2 pert 1 | $+0.168$ | 0.654 | 0.255 / 2.150 | 0.671 | 0.557 | 1.16 | 0.83 | 1.41 | 0.142 / 1.200 | n/a / 1.019 | 0.894 | 0.892 |

"n/a": fewer than 30 pairs in all for that sign. No base extremum on the wrong side of the axis. 10624 lost pairs at $e=0.0464$.

| rule | content | outcome |
|---|---|---|
| R1 | pooled $y_B$ within $\pm\max(3\,\mathrm{SE},0.10)$, 41 objects in scope | pass: $-0.049\pm0.015$ (ratio 0.95) |
| R2 | rms about law B below rms about round 217's law | pass: 0.108 against 0.186 |
| R3 | 80 % within a factor 1.3 of law B | pass: 41 of 41 |
| R4 | law A: mean $y_A$ within $0.106\pm\max(3\,\mathrm{SE},0.10)$ | pass: $+0.122\pm0.014$ |
| R4b | law A with no factor: $\lvert$mean$\rvert\le\max(3\,\mathrm{SE},0.10)$ | fail, as registered (expected to fail) |
| R5 | share measured on predicted, 22 objects with $D=0$: slope within $1\pm\max(3\,\mathrm{SE},0.35)$ | pass: $1.034\pm0.045$, intercept $+0.016$, sd 0.054 |
| R6 | measured share on the predicted side where the prediction is 0.10 from $\tfrac12$ | pass: 18 of 18 |
| R7 | shifts: pooled share within $0.5\pm\max(3\,\mathrm{SE},0.03)$ | pass: $0.4989\pm0.0058$ |
| R8 | per sign: rms about law B below rms about the sign-blind law | pass: 0.210 against 0.719 (36 values) |
| R9 | pattern: objects out of scope above 1.15 of law B | pass: 1.68, 1.23 (round 217's law: 0.89, 1.01) |
| R10 | objects with $D=0$ alone: pooled $y_B$ | pass: $-0.034\pm0.023$ |

By modulus (in scope), mean and rms of $y$: $q=7$ (15): B $-0.024$, 0.086; round 217 $+0.017$, 0.147. $q=11$ (8): B $-0.043$, 0.085; 217 $+0.125$, 0.151. $q=13$ (18): B $-0.072$, 0.131; 217 $+0.205$, 0.226.
Scatter of law B: sd 0.098 against a bootstrap error of 0.105: no scatter beyond sampling is left. Fit of $y_B$ on $\kappa$: intercept $-0.054\pm0.015$, slope $-0.12\pm0.07$.
Per sign (36 values): the strong sign (prediction at least 0.6) has mean $-0.01$, rms 0.15; the weak sign mean $-0.14$, rms 0.31 (for example 0.116 against 0.250, 0.186 against 0.273).
$q=11$: the transferred $c_0^B=0.732$ against 0.746 by the procedure on the new grid.

Not registered (post hoc, same 41 objects): law B with the Gaussian $e^{-\frac94\kappa}$ in place of $F$: mean $-0.163$, rms 0.193; law B without $G$: mean $-0.003$, sd 0.121; $c_0^Be^{-\frac94\kappa}$ alone: mean $-0.117$, rms 0.166.
So $F$ and $G$ together remove 0.07 of scatter, and $G$ lowers the level by 5 %.

## 5. Verdict

- **Formula.** $c_\pm=c_0\,F\,G_\pm$ with no fitted constant holds on 41 fresh objects in scope with ratio $0.95\pm0.015$ and scatter at the sampling level, for $c$ from 0.19 to 2.25, and gives the sign split (shares from 0.09 to 0.97) with slope $1.03\pm0.04$. Status: heuristic law, computed; no theorem.
- **What is first-principles and what is not.** Exact: the first-order rule, the $\tfrac32$ power, the $|\Lambda|^4$ tilt and the constant for CUE($N$). Derived in a model: $F$ (random phases), the cross moments in $G$ (diagonal terms). Measured single-function input: in law B the small-height law of the base's own extrema and the marginal law of the perturbation; in law A two moments.
  Law B is therefore "no fitted constant", not "from the primes alone".
- **The pure random-matrix prefactor (law A) is low by a stable factor**: 1.11 on known objects, 1.13 on fresh ones (R4 passes, R4b fails). The ingredient: the Palm moment of the curvature at close pairs is 1.29 times the CUE($N_{\rm eff}$) value. The assumption to break next: the independence of the prime amplitude from the zeros
  (the local zero density is modulated by the same primes, which tilts $X$ at close pairs; a first estimate gives a factor of the right sign and size, 1.3, but depends on the cut between primes and matrix).
- **Round 217's constant** $c_{\rm gen}$ is right for $q=5,7$ and 25 % low for $q=13$ and $q=11$: the prefactor grows with the conductor faster than the Gaussian model says (0.60, 0.62, 0.75, 0.80 for $q=5,7,11,13$).
- **Known defects.** (i) Shifts sit 6 to 7 % under law B (known: $-0.066\pm0.012$; fresh: $-0.065\pm0.019$); the $D=0$ objects do not ($-0.034\pm0.023$). (ii) The weak sign is over-predicted by 15 % on average. (iii) Out of scope
  ($\kappa>0.5$, strong linear coupling) the Gaussian layer over-corrects by 1.2 to 1.7; round 217's law is better there. (iv) The Gaussian $r$ is about 5 % larger in size than the empirical conditional correlation (check, 6 objects).

## 6. Independent check ([r224_check.py](../r224_check.py)); all lines pass

- Hashes of the prediction file and of r224.py as registered; file times: prediction file, then $q=11$ grid, then run file.
- Counts with another extremum finder (cubic spline, bisection, the perturbation from its spline at $t_c+D$): 43 objects $\times$ 5 $\varepsilon$ $\times$ 3 counts and the numbers of extrema, largest difference 2; constants within 0.6 %.
- $c_0^B$ from its own extrema and the full marginal: 0.02 %. $F$ by its own quadrature (primes to 2000) and prime sum to $10^6$: 0.13 %.
- $G_\pm$ for 6 objects from the empirical covariance of $(Z_b,Z_b',Z_b'',Z_p)$ on the grid and a Monte Carlo of the Gaussian vector (no moment formula): largest difference 0.09 on values 0.25 to 2.2.
- Palm moment and $J$ for $q=7$, $k=1$ with its own zeros: 5.73 against 5.71; 2.5276 against 2.5274.
- CUE(10), 20000 matrices, seed 2240, gamma-function products: $J$ 0.1203 (exact 0.1219); Palm 0.02876 (limit 0.02897); $B(0.02)=0.96\pm0.04$, $B(0.01)=1.03$ (limit 1.014); $K(2)=0.327757$.
- Rules R1, R2, R5, R6 from its own counts: $-0.048\pm0.015$; 0.108 against 0.186; $1.035\pm0.045$; 18 of 18.
- Limits: the grids themselves are those of rounds 206/217 and of r217.py's builder (checked there against mpmath on short windows); $G$ for shifted copies and $N_{\rm eff}$ have one implementation; counts are first-order counts, not zeros located off the line.

## 7. Registration slips

- The scope threshold 0.45 was set on known data; one fresh object sits at 0.451 (ratio 1.15, inside the rules).
- Pairs $(k,j)$ and $(j,k)$ use the same two functions: the 22 objects with $D=0$ hold about 13 distinct pairs of functions, so the errors of R5, R8, R10 are too small by up to $\sqrt2$. The bootstrap ignores shared base extrema (as in round 217).
- The first object list treated conjugate pairs of mixed parity as replicas; the covariance check showed they are not, and the list was corrected before the registration.
- Law B takes $c_0$ from the base's own extrema; part of its gain over round 217 on $q=13$ and $q=11$ is this measured input (see section 5).
- The registration announces $G$ by Monte Carlo for three objects and "own Palm moments"; the check does six objects and one function. Budget: check 12 s (4 min registered); the round used about 15 CPU minutes.
- The ablations of section 4 and the first estimate of the density tilt in section 5 are post hoc.

## 8. Not derived

1. The Palm moment at close pairs with its arithmetic (the factor 1.29 over CUE($N_{\rm eff}$)); with it law A would need no measured small-height law.
2. $E|Z_b'(\gamma)|^{-3/2}$ and $E|Z_p|^{3/2}$ from the primes at these heights (moment conjectures with lower-order terms).
3. A joint treatment of $F$ and $G$ (both come from the same field $\ln L$); it is needed for $\kappa>0.5$ and probably explains the 6 % on shifts.
4. The weak sign and the growth of $c_-/c_+$ as $\varepsilon\to0$ (round 214).

## 9. Classical and ours

Classical (from memory, not searched): the eigenvalue density of CUE, the Keating-Snaith moments, discrete moments of the derivative at zeros, the hybrid Euler-Hadamard model, the matching of lower-order terms of the pair correlation by a matrix size.
Ours, prior art not checked: the small-height law of extrema $B_N$ and $K(N)$, the law $c_\pm=c_0FG_\pm$, the Euler factor $F$ at exponents $\pm\tfrac32$, the cross moments for non-conjugate pairs and shifted copies, the parity statement, all measurements.

## 10. Rerun

```
J=/home/bas/.claude/jobs/984f6317/tmp; P=.venv/bin/python3; S=writeup/code/study
(ulimit -v 900000; timeout 600 nice $P $S/r224.py rmt > rmt.log 2>&1)                                   # 15 s
(ulimit -v 900000; timeout 600 nice $P $S/r224.py ingredients $J/r224 $J/r206 $J/r217 > ing.log 2>&1)   # 40 s
(ulimit -v 900000; timeout 900 nice $P $S/r224.py precheck $J/r224 $J/r206 $J/r217 > pre.log 2>&1)      # 35 s
(ulimit -v 900000; timeout 900 nice $P $S/r224.py theory $J/r224 $J/r206 $J/r217 > th.log 2>&1)         # 45 s
(ulimit -v 900000; timeout 900 nice $P $S/r224.py grid $J/r224 > grid.log 2>&1)                         # 70 s, only if the q = 11 grid is missing
(ulimit -v 900000; timeout 900 nice $P $S/r224.py run $J/r224 $J/r206 $J/r217 > run.log 2>&1)           # 10 s
(ulimit -v 900000; timeout 900 nice $P $S/r224_check.py $J/r224 $J/r206 $J/r217 > check.log 2>&1)       # 12 s, ends in CHECK PASS
```

`theory` rewrites r224_theory.json; the check compares its sha256 with the registered one.

**Correction (round 228, 23 Dec 2026).** The small-gap coefficients quoted in this note as "a from the formula" ($0.682$, $0.680$, $0.720$) were computed with the swap-term coding fault found in round 226 ($\operatorname{Re}(\text{phase})\operatorname{Re}(G)$ for $\operatorname{Re}(\text{phase}\cdot G)$). Corrected values: $a(0) = 0.571, 0.562, 0.623$ for $q = 5, 7, 13$. $N_{\rm eff}$, version A of $c_0$ and the factor $1.29$ (corrected: $1.36$–$1.43$) change with them; law B and the registered rule outcomes do not. See [PALM_23DEC.md](PALM_23DEC.md) and FACTS 2100.
