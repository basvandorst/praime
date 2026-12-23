# The tail of the truncated zero sum for a degree-2 L-function: form factor, not aliasing (round 225)

> **In short:** For the curves 11a and 37a the variance statistic on the primes to $10^8$, corrected by the zeros below height 1000, lay below the closed form in all 42 cells. (1) The offset splits exactly into a tail term and a cross term. (2) The cross term is grid aliasing: mean zero, a tenth of the offset. (3) The tail term carries the offset: zeros above $T$ count at $x$ only by the fraction $\min(1, \ln x/(2\ln(\sqrt N\gamma/2\pi)))$. A white tail fails ($\chi^2 = 565$ on 80), the prime diagonal alone fails (228), the sharp-cornered form factor fits with amplitude $0.912 \pm 0.032$ and misses its limit narrowly (117.1 against 112.3); $\zeta$ shows no offset.

Pre-registration: [round225.txt](../../../data/study/preregister/round225.txt), committed before any statistic on new windows, cuts or grids. Code: [r225.py](../r225.py); independent check: [r225_check.py](../r225_check.py). Data: [r225_predictions.json](../../../data/study/r225_predictions.json) (sha256 `8f516196…2e9250`, registered), [r225_blind.json](../../../data/study/r225_blind.json), [r225_posthoc.json](../../../data/study/r225_posthoc.json); outputs [theory](../../../data/study/r225_theory_output.txt), [blind](../../../data/study/r225_blind_output.txt), [post hoc](../../../data/study/r225_posthoc_output.txt), [check pre](../../../data/study/r225_check_pre_output.txt), [check post](../../../data/study/r225_check_post_output.txt). Round 220: [CURVES_23DEC.md](CURVES_23DEC.md); round 218 ($\zeta$): [TRUNCATION_23DEC.md](TRUNCATION_23DEC.md). Labels: **proved**, **derived** (from the explicit formula, with a stated neglected term), **heuristic**, **computed**. No literature search this round; two statements are quoted from memory and marked.

## 1. Setting

Conventions of round 220: analytic normalisation, $\rho = \tfrac12 + i\gamma$, sums over both signs of $\gamma$, $u = \ln x$, $E_f(u) = \psi_f(e^u)e^{-u/2}$, $y = 1+\delta$, grid $u_j = \ln 10^4 + jh$, $h = \ln2/13860$, $j \le 184167$; $\delta$ is the realised value $e^{kh} - 1$.

$$Z_T(u) = -2r - \sum_{0<|\gamma|\le T}\frac{e^{i\gamma u}}{\rho} - \frac{L'}{L}(0)e^{-u/2} + 2e^{-u} + \tfrac23e^{-2u},\qquad R_T = E_f - Z_T = -\sum_{|\gamma|>T}\frac{e^{i\gamma u}}{\rho}.$$

$$F(u) = \sqrt y\,Z_T(u+\ln y) - Z_T(u),\qquad X(u) = \sqrt y\,R_T(u+\ln y) - R_T(u),\qquad \frac{M(x)}{\sqrt x} = F + X.$$

$V_\delta(T) = K_f(\delta) - \sum_{|\gamma|\le T}|w_\rho|^2$ is the exact mass of the tail ($K_f = \delta\mathfrak D_f$ of fact 2095, $w_\rho = (y^\rho-1)/\rho$). $\ell(g) = \ln(\sqrt N g/2\pi)$ for a curve and $\tfrac12\ln(g/2\pi)$ for $\zeta$: the density of zeros is $\ell(g)/\pi$ per unit $g > 0$ and the Heisenberg time at height $g$ is $2\ell(g)$.

Zeros: 11a to height 1500 (2709), 37a to 1000 (1870 and the central zero), $\zeta$ below 1000 (649). Primes: the $\psi$ grids of round 220 (no new sieve).

## 2. The decomposition (proved, algebra)

On any set $W$ of base points,

$$\underbrace{\operatorname{mean}_W(F+X)^2}_{\hat K} - \underbrace{\bigl[\operatorname{mean}_WF^2 - \textstyle\sum_{\rm kept}|w|^2\bigr]}_{\text{OD}_T} - K_f \;=\; q + c,\qquad q = \operatorname{mean}_WX^2 - V_\delta(T),\quad c = 2\operatorname{mean}_WFX.$$

Round 220's residual is $q + c$ at $T = 1000$ on the full window. Its 42 values are reproduced to $3\cdot10^{-15}$ and split as follows (known cells, computed before registration):

| $\delta$ | 11a: $q$ | $c$ | 37a: $q$ | $c$ |
|---|---|---|---|---|
| 0.1 | $-0.00099$ | $-1.2\cdot10^{-5}$ | $-0.00139$ | $-7.5\cdot10^{-5}$ |
| 0.5 | $-0.00114$ | $-8.1\cdot10^{-5}$ | $-0.00167$ | $-5.1\cdot10^{-5}$ |
| 1.5 | $-0.00145$ | $-1.9\cdot10^{-5}$ | $-0.00227$ | $-4.8\cdot10^{-5}$ |
| 2.5 | $-0.00156$ | $-5.3\cdot10^{-5}$ | $-0.00246$ | $-1.2\cdot10^{-4}$ |
| 4.1 | $-0.00172$ | $-8.9\cdot10^{-5}$ | $-0.00332$ | $+1.3\cdot10^{-5}$ |

The offset sits in $q$.

## 3. The cross term $c$ is aliasing (derived; computed)

$F$ has frequencies $|\gamma| \le T$ and $X$ has frequencies above $T$, so on a continuous window $c$ is an edge term (estimated size $10^{-5}$). On the grid the omitted zeros near the multiples of $\Omega = 2\pi/h = 125637$ fold onto the kept frequencies (the mechanism of round 218). Because $\Omega\ln y = 2\pi k$ exactly, a folded zero carries the transfer function of the kept zero it lands on.

- Registered model (heuristic): mean 0, $\operatorname{Cov}(c_a, c_b) = 16\,S\,B_{ab}$, $S = \sum_{k\ge1}\frac{\ell(k\Omega)}{\pi}\frac{2\pi}{L_W}\frac1{(k\Omega)^2}$, $B_{ab} = \sum_{\text{kept }\gamma>0}|w_a|^2|w_b|^2|\rho|^2 + 2r^2(\sqrt{y_a}-1)^2(\sqrt{y_b}-1)^2$. On the 42 known cells $c$ has rms $0.74$ and $0.65$ in units of this sd.
- Sub-grids (rule R5, passed): at $T = 1000$ on the full window, $q$ on the grids of step $2h$ (offsets $0$, $h$) and $3h$ (offsets $0$, $h$, $2h$) differs from $q$ on the full grid by at most $2.2\cdot10^{-5}(2+\delta)$ (tolerance $10^{-4}(2+\delta)$), while $c$ changes sign. Example, 11a at $\delta = 2.5$: $q = -0.001560$, $-0.001560$, $-0.001559$, $-0.001557$, $-0.001563$ on the five sub-grids against $-0.001560$; $c = -1.85$, $+0.78$, $-3.17$, $+4.76$, $-3.19\cdot10^{-4}$ against $-0.53\cdot10^{-4}$. The components $e_2 = (c_{2h,0} - c_{2h,h})/2$, $f_1 = c_{3h,0} - c$, $f_2 = (c_{3h,h} - c_{3h,2h})/\sqrt3$ against covariance $16(S_m - S_1)B$: $\chi^2 = 24.9$ on 12 (limit $26.22$).
- Decade windows (rule R4, **failed**): $\chi^2 = 58.7$ on 24 (limit $42.98$). The registered covariance uses the diagonal $B_{ab}$ of the kept zeros; a decade window (resolution $2\pi/L_W = 2.7$) does not resolve them. Post hoc: the folded tail is white noise on the grid, $X_{\rm al}(u_j) = \sqrt y\,\xi_{j+k} - \xi_j$ with $\operatorname{Var}\xi = \frac4{\pi\Omega}\sum_k\ell(k\Omega)/k^2$, so $c = \frac2n\sum_m\xi_mg(m)$ with $g(m) = \sqrt yF_{m-k}1_{m-k\in W} - F_m1_{m\in W}$: the realised kept signal replaces its diagonal. With that covariance $\chi^2 = 17.8$ on 24 (not registered).

So explanation A of the task ("the offset is aliasing, its sign changes with the grid") describes $c$ and only $c$: $|c| \approx 10^{-4}$, a tenth of the offset.

## 4. The tail term $q$

### 4.1 The prime side of the tail (derived)

The density of zeros is the explicit formula read as a distribution: $\frac{\ell(g)}\pi - \frac1\pi\sum_n\frac{\Lambda_f(n)}{\sqrt n}\cos(g\ln n)$ per unit $g>0$ (the smooth part is the digamma term, $\ell/\pi$ up to $O(1/g)$). Inserted in $R_T$:

$$R_T(u) = \sum_n\frac{\Lambda_f(n)}{\sqrt n}\,\kappa_T(u - \ln n) + R_T^{\rm sm}(u),\qquad \kappa_T(v) = \tfrac12\operatorname{sgn}v - \tfrac1\pi\operatorname{Si}(Tv),\qquad \hat\kappa_T(g) = \frac1{ig}1_{|g|>T},$$

with $R_T^{\rm sm} \approx -\frac{2\ell(T)}{\pi}\frac{\cos Tu}{Tu}$ (estimated mean square below $10^{-7}$ at $T = 1000$; neglected). The tail is the fine structure of $\psi_f$ at relative scale $1/T$. Its two-point function $C_T(a) = \int\kappa_T(v)\kappa_T(v-a)\,dv = \frac1\pi\int_T^\infty\frac{\cos ga}{g^2}dg$ has $C_T(0) = \frac1{\pi T}$ (Parseval). Hence on a window of length $L_W$

$$\operatorname{mean}_WR_T^2 = \frac1{\pi T}\cdot\frac1{L_W}\sum_{\ln n\in W}\frac{\Lambda_f(n)^2}n \;+\; \frac1{L_W}\sum_{n\ne m}\frac{\Lambda_f(n)\Lambda_f(m)}{\sqrt{nm}}\,C_T\Bigl(\ln\frac nm\Bigr).$$

The first term is the diagonal. $\sum_{n\le x}\Lambda_f(n)^2/n = \tfrac12\ln^2x + C_f + o(1)$ (Rankin–Selberg: $a_p^2 = 1 + \lambda_{\mathrm{sym}^2}(p)$), so the diagonal is $u/(\pi T)$ at $u = \ln x$; computed on $(10^6, 4\cdot10^6]$: $20.1164$ (11a), $20.0973$ (37a) against $\tfrac12(u_1^2-u_0^2) = 20.1125$.

### 4.2 Where the deficit comes from (derived, then heuristic)

The diagonal mass of the omitted zeros (what round 220 added) is $V_E(T) = \frac2{\pi T}(\ell(T)+1)$ up to $10^{-6}$. The prime diagonal is $\frac u{\pi T}$. They differ by

$$V_E(T) - \frac u{\pi T} = \frac2{\pi T}\Bigl(\ell(T) + 1 - \frac u2\Bigr) = \frac2{\pi T}(s+1),\qquad s := \ell(T) - \frac u2 = \tfrac12\ln\frac{NT^2}{4\pi^2x}.$$

So the white-tail value is reached only if the off-diagonal prime pairs supply the rest. In the language of the zeros: $\operatorname{mean}R_T^2$ at time $u$ is a pair sum $\sum_{\gamma,\gamma'}\frac{e^{i(\gamma-\gamma')u}}{\rho\bar\rho'}$, and a zero at height $g$ enters with the form factor $F(u/2\ell(g))$, $F(\tau) = \min(\tau, 1)$. The ramp $F = \tau$ **is** the prime diagonal: $\int_T^\infty\frac2{g^2}\frac{\ell(g)}\pi\frac u{2\ell(g)}dg = \frac u{\pi T}$. (Proved range of the diagonal evaluation for degree 2: $x < T$, Rudnick–Sarnak, quoted from memory; our window has $x > T$, so the ramp up to $\tau = 1$ is a hypothesis. A single $L$-function has unitary pair statistics at high zeros whatever the symmetry type of its family.)

The three hypotheses for $\mathbb E\,q$ in a cell:

- **A** (white tail): $0$.
- **B** (form factor, sharp corner): with $\mathrm{Def}(u) = \sum_\gamma\frac2{|\rho|^2}\bigl(1 - \frac u{2\ell(\gamma)}\bigr)_+$,
  $$\mathbb E\,q = -\operatorname{mean}_W\bigl[y\,\mathrm{Def}(u+\ln y) + \mathrm{Def}(u)\bigr] + 2\sqrt y\operatorname{mean}_W\sum_{\gamma:\,2\ell(\gamma) > u + \frac12\ln y}\frac{2\cos(\gamma\ln y)}{|\rho|^2}.$$
  For the tail above $T$: $\mathrm{Def}(u) = \frac2\pi\frac{\ell(G) - u/2 + 1}{G}$, $G = \max(T, g^{\ast}(u))$, $g^{\ast}(u) = \frac{2\pi}{\sqrt N}e^{u/2}$. The last term says that the lag-$\ln y$ correlation of the omitted zeros (the corner term $2\Lambda_f(n)/(\pi T)$ of round 220 at $y = n$) is absent while they are on the ramp; the time $u + \tfrac12\ln y$ in its condition is a modelling choice.
- **B′** (prime diagonal alone, at every $x$): $\mathbb E\operatorname{mean}_WX^2 = c_{\rm band}\frac1{L_W}\bigl[y\,S_2(W+\ln y) + S_2(W)\bigr]$, $S_2(I) = \sum_{\ln n\in I}\Lambda_f(n)^2/n$, $c_{\rm band} = \frac1\pi(\frac1{T_a} - \frac1{T_b})$.

B and B′ coincide on the ramp ($x < NT^2/4\pi^2$) and differ after it. The posthoc heuristic of round 220 is B with the weight $(y+1)$ at one time; the shift $u \to u + \ln y$ of the first term removes its factor-2 excess at large $\delta$.

**Scaling form (derived from B; the candidate exact statement).** $g = g^{\ast}(u)e^{\sigma}$ turns the tail integral into

$$\mathrm{Def}_T(u) = \frac2{\pi T}\,D(s),\qquad s = \tfrac12\ln\frac{NT^2}{4\pi^2x},\qquad D(s) = e^s\int_s^\infty e^{-\sigma}\varphi(\sigma)\,d\sigma,$$

where $\ell - \varphi(\ell - u/2)$ is the pair intensity of a zero at height $g$ at time $u$. Sharp corner: $\varphi = \sigma_+$, $D(s) = s+1$ for $s \ge 0$ and $e^s$ for $s < 0$. Whatever $\varphi$ is, the deficit depends on $(N, T, x)$ through $NT^2/x$ only, times $1/T$; and $D(s) = s + 1 + o(1)$ for $s \to +\infty$ is the prime diagonal. (That the off-diagonal part depends on $u - 2\ell(g)$ alone is the structure of the swap term $(\sqrt Ng/2\pi)^{-2ir}$ in the ratios-conjecture form of the pair correlation; quoted from memory, heuristic.)

### 4.3 Cells and covariance

Bands: b1 = zeros in $(500, 1000]$, b2 = $(1000, 1500]$ (11a), tail = above the last cut (from the primes). A band's signal is its own zero sum: the test of the form factor on a band uses no primes. Windows: $[10^4,10^5)$, $[10^5,10^6)$, $[10^6,10^7)$, $[10^7, 2.857\cdot10^7]$ (W1–W4). Main $\delta$: 0.1, 0.5, 1.5, 2.5; corner $\delta$: $n-1$ and $n-1\pm0.1$, $n = 2,\dots,5$, corner excess $e_n = q(n-1) - \tfrac12[q(n-1-0.1)+q(n-1+0.1)]$.

Covariance inside a block (heuristic; checked): random phases at the true ordinates, $\operatorname{Cov}_{ab} = 4\operatorname{Re}\sum_{j\ne k}p_j\bar p_k\operatorname{sinc}^2\frac{(\gamma_j-\gamma_k)L_W}2f_jf_k$, $p_j = w_j(\delta_a)\overline{w_j(\delta_b)}$; Monte Carlo (400 draws) agrees to $2$–$15\,\%$. For the tail its continuum form, $4\int_T^\infty\frac\ell\pi g^{-4}F^2\bigl[\frac{2\ell}{L_W}Q_{ab}(\Lambda) - Q_{ab}(1)\bigr]dg$ with the triangle $\Lambda(c) = (1-|c|/L_W)_+$, agrees with the pair formula on the bands to $9\,\%$. Under B the pairs carry $f = \min(1, u/2\ell)$: on the ramp this is the variance of the off-diagonal prime sum with independent signs, $\frac{2u^2}{3\pi T^3L_W}$ for $E$ (derived).

## 5. Results (computed; all blind except where stated)

**R1, the decision rule** (80 cells: main $\delta$, 4 windows, 11a 3 bands, 37a 2 bands; limit $112.33$, the 0.99 quantile):

| hypothesis | $\chi^2$ | 11a b1 | 11a b2 | 11a tail | 37a b1 | 37a tail | outcome |
|---|---|---|---|---|---|---|---|
| A | $564.9$ | $10.0$ | $32.8$ | $269.1$ | $19.6$ | $233.4$ | fail |
| B | $117.1$ | $10.3$ | $24.5$ | $33.6$ | $16.4$ | $32.3$ | fail |
| B′ | $228.0$ | $49.6$ | $54.3$ | $50.1$ | $32.8$ | $41.3$ | fail |

Amplitude of B, $a_B = \mu_B^{\mathsf T}\Sigma_B^{-1}q/\mu_B^{\mathsf T}\Sigma_B^{-1}\mu_B = 0.912 \pm 0.032$ (A predicts $0 \pm 0.042$). By the registered rule no hypothesis survives; the registered reading of this case (A fails, B fails by its $\chi^2$, $0.7 \le a_B \le 1.1$) is **"B at leading order, the corner of the form factor is not sharp"**. The bands alone do not separate A from B (their signal is one sd per cell); the tail does.

The tail cells, $q$ measured against B and B′ (sd under B):

| window | $\delta$ | 11a, $T = 1500$: $q$ | B | B′ | sd | 37a, $T = 1000$: $q$ | B | B′ | sd |
|---|---|---|---|---|---|---|---|---|---|
| W1 | 0.1 | $-0.00208$ | $-0.00216$ | $-0.00220$ | $0.00013$ | $-0.00352$ | $-0.00365$ | $-0.00368$ | $0.00023$ |
| W1 | 2.5 | $-0.00348$ | $-0.00383$ | $-0.00384$ | $0.00024$ | $-0.00630$ | $-0.00633$ | $-0.00636$ | $0.00043$ |
| W2 | 0.1 | $-0.00115$ | $-0.00114$ | $-0.00114$ | $0.00015$ | $-0.00208$ | $-0.00211$ | $-0.00213$ | $0.00028$ |
| W2 | 2.5 | $-0.00112$ | $-0.00174$ | $-0.00165$ | $0.00029$ | $-0.00166$ | $-0.00311$ | $-0.00304$ | $0.00053$ |
| W3 | 0.1 | $+0.00009$ | $-0.00039$ | $-0.00011$ | $0.00017$ | $-0.00007$ | $-0.00080$ | $-0.00058$ | $0.00032$ |
| W3 | 2.5 | $+0.00027$ | $-0.00057$ | $+0.00056$ | $0.00032$ | $-0.00066$ | $-0.00105$ | $+0.00026$ | $0.00060$ |
| W4 | 0.1 | $+0.00002$ | $-0.00016$ | $+0.00064$ | $0.00026$ | $+0.00058$ | $-0.00033$ | $+0.00055$ | $0.00050$ |
| W4 | 2.5 | $-0.00063$ | $-0.00024$ | $+0.00217$ | $0.00046$ | $+0.00026$ | $-0.00044$ | $+0.00267$ | $0.00088$ |

On the ramp (W1) B and B′ agree with the data at $13$–$16$ sd from zero. After it the data return to zero: faster than the sharp corner allows (W2 at $\delta = 2.5$, W3), and B′ overshoots in W4.

**R2, the corner term** (80 cells; limit $112.33$): "lag term fully present" (C0) $\chi^2 = 223.0$, fail; B $88.4$, pass; B′ $110.7$, pass. On the ramp the corner term $2\Lambda_f(n)/(\pi T)$ of the tail is not in the primes. Example, tail W1, $e_n$ for $n = 2, 3, 4, 5$: 11a $+0.00033$, $+0.00040$, $+0.00004$, $-0.00052$ against B $+0.00042$, $+0.00025$, $0$, $-0.00030$; 37a $+0.00091$, $+0.00165$, $+0.00002$, $+0.00118$ against $+0.00062$, $+0.00122$, $0$, $+0.00094$ (signs follow $-\Lambda_f(n)$; none at $n = 4$).

**R3, the $\zeta$ control** (tail above 1000; $2\ell(T) = 5.07 < \ln10^4$, so every omitted zero that matters is past its Heisenberg time): A and B both predict $0$; $\chi^2 = 22.6$ on 16 main cells and $9.0$ on 16 corner cells (limit $32.00$): pass. B′ fails ($3363$ and $71.6$): for $\zeta$ the prime diagonal exceeds the tail mass by $+0.003$ to $+0.017$ and the off-diagonal (Hardy–Littlewood) pairs remove it. Largest $|q|$: $0.00036$ at sd $0.00018$. The $\zeta$ residual $q + c$ on the full windows is positive in 61 of 63 cells ($-0.00002$ to $+0.00030$ at the levels printed): no negative offset.

**R6, scaling** (tail above $T = 500, 1000, 1500$ for 11a and $500, 1000$ for 37a on the windows $s \in [0, 0.9]$, $[-1, 0]$, $[-2,-1]$; $\delta = 0.1, 0.5$): $Tq_T$ is the same for every $T$: $\chi^2 = 10.5$ on 18 (limit $34.81$): pass. Example, 11a, $s \in [0, 0.9]$, $\delta = 0.1$: $Tq_T = -1.53$, $-1.68$, $-1.62$ (sd $0.37$, $0.30$, $0.26$). The power of this rule against "the deficit depends on $x$ alone" was registered as $0.58$ only.

**The scaling function** ($D = -q\pi T/(2(y+1))$ at $\delta = 0.05$ on unit windows in $u$; 45 cells over both curves and all cuts, pooled in bins of $s$ after the run; cells of different $T$ overlap, so the errors are a guide):

| $s$ | cells | measured $D$ | sharp $D$ | difference |
|---|---|---|---|---|
| $[1.0, 2.1)$ | 7 | $2.44$ | $2.53$ | $-0.09 \pm 0.10$ |
| $[0.5, 1.0)$ | 5 | $1.62$ | $1.76$ | $-0.14 \pm 0.14$ |
| $[0.0, 0.5)$ | 5 | $0.94$ | $1.26$ | $-0.32 \pm 0.15$ |
| $[-0.5, 0.0)$ | 5 | $0.30$ | $0.80$ | $-0.50 \pm 0.17$ |
| $[-1.0, -0.5)$ | 5 | $0.17$ | $0.49$ | $-0.32 \pm 0.17$ |
| $[-1.5, -1.0)$ | 5 | $0.15$ | $0.29$ | $-0.15 \pm 0.17$ |
| $[-2.2, -1.5)$ | 8 | $0.10$ | $0.15$ | $-0.05 \pm 0.13$ |
| $[-3.4, -2.2)$ | 5 | $0.22$ | $0.07$ | $+0.15 \pm 0.19$ |

The ramp $D = s+1$ holds for $s > 0.5$; around the corner ($-1 < s < 0.5$) the deficit is smaller than the sharp form by about $0.3$ to $0.5$ and is gone by $s \approx -0.6$ (post hoc).

**Residual of round 220 by cut and window start** ($q + c$; $\delta = 0.1, 0.5, 1.5, 2.5, 4.1$; last column: negative cells among the 21 levels):

| curve | $T$ | $x_0$ | residual | negative |
|---|---|---|---|---|
| 11a | 500 | $10^4$ | $-0.00112$, $-0.00126$, $-0.00197$, $-0.00191$, $-0.00166$ | 21 |
| 11a | 1000 | $10^4$ | $-0.00100$, $-0.00122$, $-0.00147$, $-0.00161$, $-0.00181$ (known) | 21 |
| 11a | 1500 | $10^4$ | $-0.00080$, $-0.00102$, $-0.00115$, $-0.00140$, $-0.00175$ | 21 |
| 11a | 1500 | $10^5$ | $-0.00036$, $-0.00055$, $-0.00043$, $-0.00046$, $-0.00058$ | 21 |
| 11a | 1500 | $10^6$ | $+0.00003$, $-0.00018$, $+0.00014$, $+0.00008$, $-0.00002$ | 8 |
| 37a | 500 | $10^4$ | $-0.00203$, $-0.00236$, $-0.00345$, $-0.00353$, $-0.00501$ | 21 |
| 37a | 1000 | $10^5$ | $-0.00076$, $-0.00098$, $-0.00128$, $-0.00104$, $-0.00129$ | 21 |
| 37a | 1000 | $10^6$ | $-0.00006$, $-0.00032$, $-0.00092$, $-0.00082$, $-0.00107$ | 21 |

The offset shrinks with the window start and vanishes for 11a once the window starts at $10^6$ with $T = 1500$ ($NT^2/4\pi^2 = 6.3\cdot10^5$); it does not scale like $1/T$ at fixed $x$ because $s$ grows with $T$.

## 6. Verdict

1. **A is rejected** as the explanation of the offset: $\chi^2 = 565$ on 80; $q$ is grid-independent to $4\,\%$. Aliasing exists, in the cross term only, at a tenth of the offset.
2. **B′ is rejected**: the prime diagonal alone overshoots after $x \approx NT^2/4\pi^2$, and for $\zeta$ everywhere.
3. **B holds at leading order** (amplitude $0.912 \pm 0.032$; ramp cells at $13$–$16$ sd; corner term absent on the ramp; no offset for $\zeta$; scaling in $T$), **and fails as an exact law** ($\chi^2 = 117.1 > 112.3$; tail blocks $33.6$ and $32.3$ on 16): the corner of the form factor is not sharp.

**The statement for degree 2** (status: ramp derived and confirmed; scaling heuristic and passed; corner function open). For the zeros above $T$ of $L(s,f)$, conductor $N$, on a window of $u = \ln x$:

$$\operatorname{mean}X_T^2 = V_\delta(T) - \frac2{\pi T}\operatorname{mean}\bigl[y\,D(s(u+\ln y)) + D(s(u))\bigr] + (\text{lag term}),\qquad s(u) = \tfrac12\ln\frac{NT^2}{4\pi^2e^u},$$

with $D(s) = s + 1$ on the ramp, where $\frac2{\pi T}(s+1) = V_E(T) - \frac1{\pi T}\frac d{du}\sum_{n\le e^u}\frac{\Lambda_f(n)^2}n$ is the gap between the tail mass and the prime diagonal, and $D \to 0$ after the corner. The truncated zero sum at height $T$ therefore gives the fixed-$\delta$ variance at $x$ to within its diagonal tail only for $x \gtrsim NT^2/4\pi^2$; for $\zeta$ the condition is $x \gtrsim T/2\pi$ and was always met.

## 7. Registration slips

1. Rule R4 failed: its covariance (diagonal of the kept zeros) is wrong on decade windows; the white-noise form of Section 3 was found after the run.
2. The registration says "r225_check.py pre: 52 of 52"; the count is 47 of 47.
3. The mode `posthoc` was added to r225.py after the blind run (sha256 at registration `6ce9e88e…`, now different); `theory` and `blind` were rerun on the final script: prediction file and blind JSON byte-identical.
4. Planned cuts were 500, 1000, 2000: PARI needs 10 CPU minutes per curve for height 1500, so 11a has 500, 1000, 1500 and 37a has 500, 1000 (registered as a deviation). Grid changes are sub-grids of round 220's grid, not a new sieve (registered).
5. Before registration: the first tail covariance used $|t_a|^2|t_b|^2$ in place of $p_a\bar p_b$ (found by the check script, repaired); the first tail mass of 37a forgot the central zero (found by the 42 known cells).
6. The check script recomputes all 384 values $q$ and the rules R1–R3; R4, R5, R6 and the post hoc tables are not recomputed independently.
7. B's sharp-corner misfit was visible on the known cells before registration (10–30 % too negative on the full window); it is registered as such.

## 8. Open

- The corner function: derive $\varphi$ from the swap term with the Rankin–Selberg factor ($\zeta(1\pm ir)L(\mathrm{sym}^2f, 1\pm ir)$) and test the predicted $D(s)$; the measured difference from the sharp form is $-0.3$ to $-0.5$ for $-1 < s < 0.5$. This assumes the off-diagonal part depends on $u - 2\ell(g)$ only; R6 supports it with little power.
- The lag term's switching time ($u + \tfrac12\ln y$ here) is a choice; R2 cannot separate B from B′.
- The covariance model is heuristic; B's $\chi^2$ sits $4.7$ above the limit, so a $5\,\%$ error of the variance would change the formal outcome but not the amplitude.
- Prior art not examined.

## Validation

```
S=<scratch dir holding r220_grid.npz of `r220.py sieve`>
python3 writeup/code/study/r225.py zeros $S      # 12.5 min (PARI: 11a to 1500 in 610 s, 37a to 1000 in 140 s)
python3 writeup/code/study/r225.py theory $S     # 90 s the first time (signals on the grid), 48 s after
python3 writeup/code/study/r225_check.py pre $S  # 5 s, 47 checks
python3 writeup/code/study/r225.py blind $S      # 1 s
python3 writeup/code/study/r225.py posthoc $S    # 2 s
python3 writeup/code/study/r225_check.py post $S # about 1 min, 11 checks
```
