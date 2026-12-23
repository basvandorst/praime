# Round 226: two local laws of round 222 put right (23 Dec 2026)

**In short.** Round 222 left two local statistics open: the pair correlation of the zeta zeros had slope $0.965\pm0.008$ on the classical formula,
and the nearest-neighbour law of two zero lists missed independence by a Kolmogorov distance up to $0.041$ (rule R4, bound $0.03$).
1. The slope: the code kept $\mathrm{Re}\,G$ in the swap term $\mathrm{Re}[e^{-2i(\vartheta(t+r)-\vartheta(t))}G(r)]$; $G=|\zeta(1+ir)|^2A(ir)$ is complex. With the full term the slope on fresh zeros is $0.996\pm0.013$.
2. The nearest-neighbour law to first order in the cross cluster function $c$: $P(u>x)=E_a(0;2x)\,(1+\int c\,S^{-1}m_x)$, with $m_x$ the density response of the sine process to an empty interval and $S$ its structure factor.
3. Registered test on 76 old, 16 fresh and 10 reversed replicas: $\sqrt N\cdot$distance falls from a median $1.40$ to $0.79$ (old) and from $4.24$ to $0.77$ (fresh); all seven rules pass; no replica stays above $0.03$.

Registration: [round226.txt](../../../data/study/preregister/round226.txt) (commit e5b64511, before the corrected statistics).
Code: [r226.py](../r226.py), independent check [r226_check.py](../r226_check.py); it imports [r222.py](../r222.py) unchanged.
Data: [r226_theory.json](../../../data/study/r226_theory.json), [r226_null.json](../../../data/study/r226_null.json), [r226_thresholds.json](../../../data/study/r226_thresholds.json),
[r226_pc1.json](../../../data/study/r226_pc1.json), [r226_pc2.json](../../../data/study/r226_pc2.json), [r226_run.json](../../../data/study/r226_run.json).
Earlier: [CROSSZEROS_23DEC.md](CROSSZEROS_23DEC.md) (round 222; conventions as there). No literature search was made; statements about the literature are from memory.

## 1. The slope 0.965 of the zeta pair correlation

**Formula (quoted from memory: Bogomolny and Keating; Conrey and Snaith; rederived as the case $a=b=\zeta$ of the note of round 222).**

$$R_2(t,t+r)=\bar d(t)\bar d(t+r)+\frac1{2\pi^2}\mathrm{Re}\Big[(\ln\zeta)''(1+ir)-B(ir)+e^{-2i(\vartheta(t+r)-\vartheta(t))}\,G(r)\Big],$$

$$B(ir)=\sum_p\frac{\ln^2p}{(p^{1+ir}-1)^2},\qquad G(r)=|\zeta(1+ir)|^2A(ir),\qquad A(ir)=\prod_p\frac{(1-p^{-1-ir})(1+p^{-1-ir}-2/p)}{(1-1/p)^2}.$$

Term by term against `r222.py`: $(\ln\zeta)''-B$ is `Dpsi` (right); $G$ is `Gpsi` (right, complex); the window average of the phase over 200 heights is right.
The fault is one line of `pred_lag` (and of `pred_short`): the phase average is reduced to its real part and multiplied by `Gv.real`, so the code computes
$\mathrm{Re}(\text{phase})\,\mathrm{Re}\,G$ in place of $\mathrm{Re}(\text{phase}\cdot G)$: the term $-\mathrm{Im}(\text{phase})\,\mathrm{Im}\,G$ is missing.
$A(ir)$ is real only at $r=0$: $G(0.5)=5.03-0.90i$, $G(1)=1.34-1.04i$, $G(2)=-0.04-0.58i$ (computed). The note's formula was right; the code was not.

**Candidates turned on and off (computed; zeros 1 to 20,000, window $[1000,18026.2]$, 19325 zeros, 40 bins of width 0.5 on lags 0.25 to 20.25, block bootstrap).**

| variant | slope | rms residual |
|---|---|---|
| as coded in round 222 ($\mathrm{Re}\,G$ only) | $0.9660\pm0.0102$ | 0.0056 |
| full complex $G$ | $0.9925\pm0.0101$ | 0.0033 |
| full $G$, phase taken at the mean height (candidate b) | $0.8165\pm0.0108$ | 0.0275 |
| full $G$, 2000 heights in the average | $0.9925\pm0.0101$ | 0.0033 |
| no swap term | $1.3966\pm0.0143$ | 0.0209 |
| full $G$, lags above 1.25 (38 bins) | $0.9675\pm0.0299$ | 0.0031 |
| full $G$, lags below 5.25 (10 bins) | $0.9969\pm0.0119$ | 0.0037 |
| full $G$, lags above 5.25 (30 bins) | $0.9700\pm0.0306$ | 0.0032 |

(a) a missing term: yes, in the code. (b) the window average must be exact, and it was. (c) binning and fit range: no effect beyond the errors (the first two bins carry the slope; the residuals of round 222 there were $+0.012$, $-0.017$, now $+0.001$, $-0.008$).
(d) the zero list: $N(t)-\vartheta(t)/\pi-1$ has mean $-0.0015$ and stays below 1.36 in absolute value on the window: complete.

**Registered test on zeros 20,001 to 40,000 (window $[18048.1,33169.7]$, 19970 zeros; not used above).**

| variant | slope | rms residual |
|---|---|---|
| full complex $G$, 40 bins | $0.9956\pm0.0128$ | 0.0029 |
| as coded in round 222 | $0.9601\pm0.0126$ | 0.0052 |
| full $G$, lags above 1.25 / below 5.25 / above 5.25 | $0.993\pm0.029$ / $0.994\pm0.015$ / $0.995\pm0.030$ | |

Rules P1 ($|{\rm slope}-1|\le3$ SE) and P2 (gain at least 0.01): pass. The deficit of round 222 is the missing term; nothing is left over at the present accuracy (1.3 %).

**Round 222's cross statistics with the same correction (measured values of round 222, predictions recomputed; only pairs of equal modulus change).**

| statistic of round 222 | as registered | with the full swap term |
|---|---|---|
| slope of $U$ on predicted $U$, 42 objects | $0.945\pm0.054$, rms $z$ 1.73 | $0.971\pm0.024$, rms $z$ 0.87 |
| projection of $V$, 52 replicas | $0.995\pm0.046$, quadrature $+0.062$ | $0.993\pm0.028$, quadrature $+0.026$ |
| rms of $V-V_{\rm pred}$ over the 52 replicas | 0.0434 | 0.0090 |
| lag-resolved slopes, 16 pairs, mean | $1.005\pm0.008$ | $1.006\pm0.008$ |
| largest change of a predicted $U$ | | 0.0135 |

The slope of $U$ moves towards 1 and its scatter halves; the oscillating statistic $V$ fits five times better (the projection was right before because the missing part is in quadrature on average);
the lag-resolved slopes do not move (bins of width 1 average the swap term; the rms residual falls in all nine pairs of equal modulus, for example 0.0042 to 0.0031 for $\chi^{(7)}_1,\chi^{(7)}_2$).
Example: $\chi^{(13)}_1\times\chi^{(13)}_7$, replica 1: predicted $U$ $-0.0364$ as coded, $-0.0460$ in full; measured for the object $-0.0462\pm0.0035$ (it was the $-2.8\sigma$ outlier of round 222).

## 2. The nearest-neighbour law to first order

**Setting.** Unfold by list $a$ (density 1). For a zero of $b$ at the origin, $u$ is the distance to the nearest zero of $a$ on either side; $u>x$ means $J=[-x,x]$ holds no zero of $a$.
$c(y)=R_{ab}(y)-1$ is the cross cluster function of round 222 (with the full swap term), $y$ = position of an $a$-zero relative to the $b$-zero.

**Step 1 (exact, formal).** The law of $a$ seen from a zero of $b$ (Palm measure) is the law of $a$ weighted by $F(a)=E[d_b(0)\mid a]/\bar d_b$. By the explicit formula $d_b(0)-\bar d_b$ is a sum over prime powers $n$ of
$\Lambda(n)\chi_b(n)n^{-1/2-it}$, and the same modes with $\chi_a(n)$ are linear statistics of the zeros of $a$. So $F(a)=1+\sum_ih(x_i)-\text{mean}$: a tilt by a linear statistic. (heuristic: $h$ is defined through its Fourier transform at the points $\ln n$ only.)

**Step 2 (proved for a determinantal process with kernel $K$).** For the weight $\prod_i(1+h(x_i))$,
$$\frac{P_h(J\ \text{empty})}{P(J\ \text{empty})}=\frac{\det(1+(h-1_J-h1_J)K)}{\det(1+hK)\,\det(1-K_J)}=1+\int h(y)\,m_x(y)\,dy+O(h^2),$$
$$m_x(y)=\begin{cases}-1,&|y|<x\\ \rho_J(y)-1,&|y|>x\end{cases}\qquad \rho_J(y)=K(y,y)+\int_J\!\!\int_JK(y,s)(1-K_J)^{-1}(s,t)K(t,y)\,ds\,dt,$$
by $\frac{d}{d\varepsilon}\ln\det$ and $K(1-1_JK)^{-1}=K+K1_J(1-K_J)^{-1}1_JK$. $\rho_J$ is the density of the process given that $J$ is empty. For the sine kernel $K^2=K$ gives $\int m_x=0$ (the points pushed out of $J$ sit outside): a constant $h$ does nothing.

**Step 3 (proved, linear response).** The same tilt changes the density at $y$ to $1+h(y)+\int T_2(y-y')h(y')dy'$, $T_2=-\mathrm{sinc}^2$. This must be the cross density $1+c$: in Fourier space $\hat h(k)=\hat c(k)/S(k)$,
$S(k)=\min(|k|/2\pi,1)$ the structure factor of the sine process. For a prime mode $n$ ($k_n=\pi\ln n/\ell<2\pi$): $c$ has weight $\Lambda(n)^2\psi(n)/(2\ell^2n)$, $S(k_n)=\ln n/2\ell$, so $h$ has weight $\Lambda(n)^2\psi(n)/(\ell\,n\ln n)$: the tilt is of order $1/\ell$, its effect on the density of order $1/\ell^2$ (rigidity).

**The law (heuristic: steps 1 to 3, sine kernel for the response, first order).**

$$P(u>x)=E_a(0;2x)\,\big(1+\delta(x)\big),\qquad \delta(x)=\int c(y)\,w_x(y)\,dy,\qquad w_x=S^{-1}m_x .$$

$E_a(0;2x)=\sum_n\max(s_n-2x,0)/\sum_ns_n$ from the gaps $s_n$ of $a$ (exact for a point independent of $a$; it carries the lower-order terms of $a$'s own statistics; the GUE value $\det(1-K_{[0,2x]})$ in its place is worse: median $\sqrt N\cdot$distance 1.56 against 1.40 before the correction).
Properties (derived, verified): $w_x$ is even, so only the even part of $c$ enters; $c$ constant gives 0; for a slow modulation $c=c_0\cos ky$, $k\to0$, the law is a change of density, $\delta=c_0\,2xE'(2x)/E(2x)$
(computed at $x=0.3$: $-1.146c_0$ at $k=0.2$ against $-1.145c_0$; a Poisson-type formula $-\int_Jc$ would give $-0.6c_0$). Second-order terms, of size $(\sup|E\delta|)^2$, are not in the law.

**Numerics.** Fredholm determinants by Nystrom with 40 Gauss-Legendre nodes (Bornemann's method, from memory); $m_x$ on 32768 points of step 0.02; $S^{-1}$ by FFT; $x=0,0.02,\ldots,1.6$; $c$ on $|y|<10$ (cut at 6: same to $10^{-4}$), 60 heights per window.

## 3. Test

Statistic: $K=\sqrt N\cdot$Kolmogorov distance between the empirical distribution of $u$ and the law; $K_0$ without $\delta$, $K_1$ with it. Thresholds from a null set (136 pairs of lists with the alignment destroyed by a shift of 1200 or 2100 mean spacings in the unfolded coordinate):
null median 1.132, 95 % point 1.963, maximum 2.422.

| class | replicas | median $K_0$ | max $K_0$ | median $K_1$ | max $K_1$ | distance before: median, max | after: median, max | improved |
|---|---|---|---|---|---|---|---|---|
| old (R4 of round 222, $D=0$) | 76 | 1.397 | 3.208 | 0.793 | 1.430 | 0.0176, 0.0414 | 0.0103, 0.0181 | 70 |
| fresh (new shifts) | 16 | 4.238 | 11.218 | 0.770 | 0.992 | 0.0476, 0.0762 | 0.0091, 0.0129 | 16 |
| reversed (roles exchanged) | 10 | 2.627 | 3.454 | 1.144 | 1.457 | 0.0339, 0.0445 | 0.0148, 0.0188 | 10 |

The seven replicas above 0.03 in round 222 (all pairs mod 13 whose $\psi$ has order 4 or 2, where $|G|$ is largest: $G(0.075)=1.55-3.60i$ for $\chi^{(13)}_1\times\chi^{(13)}_4$):

| replica | distance before | predicted sup of the correction | distance after | projection |
|---|---|---|---|---|
| $\chi^{(13)}_1\times\chi^{(13)}_4$, 1 | 0.0414 | 0.0302 | 0.0162 | 1.28 |
| $\chi^{(13)}_1\times\chi^{(13)}_4$, 2 | 0.0374 | 0.0311 | 0.0155 | 1.16 |
| $\chi^{(13)}_4\times\chi^{(13)}_7$, 1 | 0.0394 | 0.0311 | 0.0174 | 1.15 |
| $\chi^{(13)}_4\times\chi^{(13)}_7$, 2 | 0.0364 | 0.0302 | 0.0167 | 1.17 |
| $\chi^{(13)}_2\times\chi^{(13)}_5$, 1 | 0.0326 | 0.0259 | 0.0161 | 1.31 |
| $\chi^{(13)}_2\times\chi^{(13)}_5$, 2 | 0.0336 | 0.0268 | 0.0155 | 1.13 |
| $\chi^{(13)}_1\times\chi^{(13)}_7$, 2 | 0.0304 | 0.0269 | 0.0131 | 1.13 |

(projection: least-squares coefficient of the measured $F_N-F_0$ on the predicted $F_1-F_0$; 1 if the law is exact.) Fresh examples: $\zeta$ shifted by 72.1 (39887 zeros): 0.0562 to 0.0044; $\chi^{(5)}_1\times\chi^{(5)}_3$ shifted by 297.3: 0.0762 to 0.0098.
The diagonal part of $c$ alone leaves the old median at 0.94 and does nothing for the seven (0.0419 for the first): the failure of R4 was the swap term, as its correlation with $|V_{\rm pred}|$ suggested.

**Rules.**

| rule | content | outcome |
|---|---|---|
| N1A | median $K_1$ over 76 old replicas $\le1.200$ | pass (0.793) |
| N2A | maximum $K_1$ over 76 old replicas $\le2.890$ | pass (1.430) |
| N1B | median $K_1$ over 16 fresh replicas $\le1.328$ | pass (0.770) |
| N2B | maximum $K_1$ over 16 fresh replicas $\le2.594$ | pass (0.992) |
| N3 | of 43 replicas with predicted effect above the null median, at least 31 improve | pass (43 of 43; coin probability $10^{-13}$) |
| P1 | zeta slope on zeros 20,001 to 40,000 within 3 SE of 1 | pass ($0.9956\pm0.0128$) |
| P2 | gain over the coded formula at least 0.01 | pass (0.0356) |

**How much of the R4 failure is removed.** All of it at the registered level: before, 8 of 76 replicas were above 0.03 (on all sample points; 7 on round 222's grid) and 15 above the null 95 % point; after, none. Two remarks, both post hoc:
- The corrected distances are at the level of Kolmogorov's law for independent samples (median 0.83, 95 % 1.36): old median 0.79, 3 of 76 above 1.36; fresh median 0.77, none above. The null set (median 1.13) is noisier than the test replicas: its shift is not constant in height, so each block keeps a real coupling of random sign. The thresholds were therefore lenient; the rules would also pass with Kolmogorov's own thresholds (median of 76: 0.83, maximum of 76: 2.0).
- The law is slightly short where the swap term dominates: the projection is $1.16\pm0.04$ on the eight strongest swap replicas (standard error of their mean) (and $1.040\pm0.008$ on the fresh, diagonal ones; $1.065\pm0.016$ over the 43), and their $K_1$ (mean 1.19) and the reversed replicas (median 1.14) sit above the rest (0.79). The missing 4 to 16 % is of the size of the second-order term ($c$ reaches 0.11 there).

## 4. Validation and independent check

Before the registration (`r226.py selftest`, 10 lines, all pass): $E(0;1)=0.1702174214$; $E(0;s)-(1-s+\pi^2s^4/36)$ equal to the next term $-\pi^4s^6/675$ at $s=0.05,0.1,0.2$; variance of the GUE spacing $2\int E\,ds-1=0.179994$ (0.1799..., from memory);
$\int m_x=-0.001$ (tail beyond 328); $w+T_2*w=m$ to 0.0005; step 2 against exact determinants of the tilted process ($d\ln E/d\varepsilon$ by central difference, $\varepsilon=10^{-3}$: $-0.388116$, formula $-0.388116$); Poisson lists: gap formula against $e^{-2x}$ (0.004), $\sqrt N$ distance 0.55;
first zero 14.134725142; $D_\psi$ in double precision against mpmath ($6\cdot10^{-6}$); round 222's $U$, $V$ rebuilt as coded ($2\cdot10^{-5}$).

After the run ([r226_check.py](../r226_check.py), own code, no import of r226.py, r222.py, r217.py; 6 of 6 pass):
- C1: $E(0;1)=0.1702174214$ by Clenshaw-Curtis Nystrom and the product of $1-\lambda_i$; small-$s$ expansion; spacing variance 0.179994.
- C2: $\delta(x)$ of two fresh replicas from the plain Dirichlet series $\sum\Lambda(n)^2\psi(n)n^{-1-ir}$, $n\le2\cdot10^5$, mode by mode ($\delta=\sum_na_n\hat m_x(k_n)/S(k_n)$, own $\rho_J$, no FFT): $\zeta$ shift 72.1: $+0.0753$, $+0.1271$, $+0.2354$ at $x=0.2,0.3,0.5$ against $+0.0764$, $+0.1269$, $+0.2332$; $\chi^{(5)}_1$ shift 43.3: $+0.0760$, $+0.1310$, $+0.2520$ against $+0.0780$, $+0.1313$, $+0.2484$ (largest difference 0.0037; truncated series).
- C3: the swap part of $\delta$ for $\chi^{(13)}_1\times\chi^{(13)}_4$ with $G$ from `mpmath.dirichlet` and an own Euler product: $+0.0505$, $+0.0584$ against $+0.0506$, $+0.0584$.
- C4: nearest neighbours by brute force and own Kolmogorov distances on 6 replicas: equal to $2\cdot10^{-15}$.
- C5: pair correlation on zeros 20,001 to 40,000 with own counts (histogram of differences), own $E_0$ (quadrature), own prediction of bins 1 to 3 (mpmath): $y$ to $3\cdot10^{-5}$, prediction to $7\cdot10^{-6}$, slope $0.9957\pm0.0124$.
- C6: rules recomputed from the rows; the four registered sha256 values match.

Limits: $G$ and the diagonal part are rebuilt independently for three replicas only; the response uses the sine kernel although the lists are more rigid than GUE at these heights (spacing variance 0.142 to 0.159);
the replicas share lists, so the pass probabilities are nominal; the reversed class is not independent of the old one.

## 5. Registration slips

- The registration gives the window of the second half as $[18047.1,33169.7]$; the code uses first zero plus 1 = 18048.1.
- The null set overstates the sampling noise of the test replicas (section 3); thresholds lenient by a factor of about 1.4.
- The check script's first tolerances on C5 (own $E_0$ by quadrature against r226's midpoint sum: $y$ to $10^{-6}$, slope to $10^{-6}$) were too tight and were set to $10^{-4}$ and $5\cdot10^{-4}$ after the first run (differences $3\cdot10^{-5}$ and $10^{-4}$).
- A first null set (mirrored lists, gaps of $a$ from the whole window) was replaced before the registration by the shifted one; its median was 1.27.
- The brief asked for fresh shifts "chosen for large predicted oscillating term"; for $|D|\ge25$ the swap term averages out over the window, so the fresh shifts were chosen for a large diagonal term and the swap term is tested again only on the reversed class.
- The corrected slopes of round 222 (section 1) are not blind: the measured values were known.
- CPU: about 6 minutes in all (theory 53 s, pair correlation 25 s per half, run 5 s, check 5 s, selftest 20 s, exploration 60 s).

## 6. Classical and ours

Classical in substance (from memory, not verified): the two-point formula with the complex arithmetic factor (Bogomolny and Keating; Conrey and Snaith); gap probabilities as Fredholm determinants and their numerical evaluation (Bornemann);
conditional densities of determinantal processes; linear response through the structure factor.
Ours, prior art not checked: the first-order cross nearest-neighbour law $P(u>x)=E_a(0;2x)(1+\int c\,S^{-1}m_x)$ and its test on zeros; the finding that the swap term between characters of one modulus is visible in the nearest-neighbour law at the 3 % level. Status: heuristic law, computed on 102 replicas; no theorem.

## 7. Next step

The obstacle left is the 4 to 16 % shortfall on the swap-dominated replicas. It rests on two assumptions: first order in $c$, and the sine kernel for the response of $a$. To break next: the second-order term of step 2
(the second cumulant of $\sum h(x_i)$ given $J$ empty, computable with the same matrices), then the response with $a$'s own two-point function (Bogomolny-Keating in place of $T_2$).
For fact 2094: the code line of `r222.py` should be corrected in a new round's code (r222.py is registered and left as it is), and the sentences "R4 failed" and "0.965 not explained" can be replaced by the results above.
