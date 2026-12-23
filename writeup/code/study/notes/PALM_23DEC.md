# Round 228: the Palm moment at close pairs of zeros, from the primes (23 Dec 2026)

**In short.** Round 224 measured the Palm ratio $P$ of the curvature at close pairs of zeros at 2.28 to 2.40, "1.29 times its CUE($N_{\rm eff}$) value", not derived.
1. $P=4.2426\,K/a$ (local identity): $a$ is the small-gap coefficient and $K$ the constant of the small-height law of the extrema. Round 224's $a$ carried the swap-term fault of round 222; with the full term the pair-correlation formula gives the measured counts (1.006 $\pm$ 0.015) and the factor is 1.4, all of it in $K$.
2. $K$ has no Euler-product factor at leading order. At order $1/l$ the primes tilt the local zero density at close pairs: $\ln K_L=\ln K_{\rm CUE}(2l)+9\tilde c(q)/(8l)$, $\tilde c(1)=-1.557$ from the exact Euler factors.
3. Registered twice. Round 228 (Gaussian tilt, $c=-1.012$): 9 of 10 rules, the derived first-order rule failed at $10^8$ ($-0.147\pm0.039$). Round 228b (exact tilt, three fresh windows of $\zeta$ at $10^5,10^7,10^9$): 4 of 4, pooled $-0.053\pm0.015$.

Registrations: [round228.txt](../../../data/study/preregister/round228.txt) (commit 18b67f7c), [round228b.txt](../../../data/study/preregister/round228b.txt) (commit 50f3e8ba), each before its grids.
Code: [r228.py](../r228.py), [r228b.py](../r228b.py), independent check [r228_check.py](../r228_check.py).
Data: [r228_consts.json](../../../data/study/r228_consts.json), [r228_known.json](../../../data/study/r228_known.json), [r228_theory.json](../../../data/study/r228_theory.json), [r228_run.json](../../../data/study/r228_run.json), [r228b_theory.json](../../../data/study/r228b_theory.json), [r228b_run.json](../../../data/study/r228b_run.json).
Earlier: [PREFACTOR_23DEC.md](PREFACTOR_23DEC.md) (round 224), [CROSSZEROS_23DEC.md](CROSSZEROS_23DEC.md) (rounds 222, 226).
No literature search. Quoted from memory: Keating-Snaith moments, the hybrid Euler-Hadamard product (Gonek-Hughes-Keating), Landau's formula, Gonek-Hejhal for $\sum|\zeta'(\rho)|^{-2}$, Bogomolny-Keating.

## 1. Conventions

As in rounds 217/224. $l=\vartheta'(t)$ ($\zeta$: $\tfrac12\ln\tfrac{t}{2\pi}$); $M_0=EZ^2=\tfrac{\varphi(q)}{q}\big(2l+2\gamma+2\sum_{p\mid q}\tfrac{\ln p}{p-1}\big)$; zeros $\gamma$; extrema $t_c$ of the completed function, $C=Z''(t_c)$; normalised gap $s=(\gamma'-\gamma)\,l/\pi$.

$$J=\Big\langle\Big(\frac{2l}{|Z'(\gamma)|}\Big)^{3/2}\Big\rangle_{\rm zeros},\qquad P=\frac{\big\langle(4l^2/|C|)^{3/2}\big\rangle_{{\rm pairs},\,s<0.35}}{J},\qquad a_{35}=\frac{\#\{s<0.35\}/\#{\rm gaps}}{\tfrac{\pi^2}{9}0.35^3\,(1-\tfrac{18\pi^2}{225}0.35^2)} .$$

CUE($N$), exact (round 224): $P=C_P\,K(N)/(1-N^{-2})$, $C_P=12\cdot2^{-3/2}=4.2426$, $K(N)=E_{N-2}|\Lambda|^{5/2}/(N^{3/2}E_{N-1}|\Lambda|^{1/2})$, $K(2)=0.3278$, $K(\infty)=0.6974$.
The small-height law is $\#\{|Z(t_c)|/\sqrt{M_0}<x\}/\#{\rm extrema}=\tfrac{4}{3\pi}K\,\langle(2l\sqrt{M_0}/|Z'|)^{3/2}\rangle x^{3/2}$ and, by step 1 of round 224 (proved, local), $K=P\,a/C_P$ in the limit of zero gap.
Estimator: $\hat K=P\,a_{35}\,\rho/C_P$, $\rho=a(0)/a(0.35)$ from the pair-correlation formula (section 3.1), fixed per object before the data. Error: block bootstrap (20 blocks per function, 400 resamples, seed 228), sd of the logarithm.
Stencil $3h$; $h$ per object in the tables.

## 2. Derivation

**Step 1 (heuristic; hybrid model).** $Z=e^{X}W$, $X=\mathrm{Re}\sum_{n\le X_0}\Lambda(n)\chi(n)n^{-1/2-it}/\ln n$, $W$ the matrix part. If $X$ is independent of the zeros, the sum over close pairs of $|C|^{-3/2}$ and the sum over zeros of $|Z'|^{-3/2}$ carry the same factor $Ee^{-\frac32X}$: no arithmetic factor in $P$ or $K$ at leading order.
A tilt of the primes by moments ($a_{5/4}/a_2$ against $a_{1/4}/a_1$) would give a constant factor; it is the wrong rule: for $\sum|\zeta'(\rho)|^{-2}$ it gives $a_0/a_1=1$ where the known value is $a_{-1}=6/\pi^2$ (Gonek-Hejhal, from memory).
So the factor of round 224 is a lower-order effect. Measured: $l\,\ln(\hat K/K(2l))$ is $-1.9$ to $-2.4$ from $l=3.7$ to $9.4$ (a $1/l$ law, no constant).

**Step 2 (exact given the model; the model heuristic).** The same primes modulate the local density of zeros: density $=(l/\pi)(1-\varepsilon)$, $\varepsilon=\tfrac1l\mathrm{Re}\sum\Lambda(n)\chi(n)n^{-1/2-it}$ (explicit formula). With $W$ scale-free at the local density:
close pairs with extremum below $x$ occur at rate $\propto(1-\varepsilon)\,e^{-\frac32X}$, and $\sum_{\rm zeros}|Z'|^{-3/2}\propto(1-\varepsilon)^{-1/2}e^{-\frac32X}$, so

$$K_L=K_W\,\frac{E[(1-\varepsilon)e^{-\frac32X}]}{E[(1-\varepsilon)^{-1/2}e^{-\frac32X}]},\qquad \ln\frac{K_L}{K_W}=-\tfrac32\,E_{\rm tilt}[\varepsilon]+O(l^{-2}),\quad E_{\rm tilt}[\varepsilon]=\frac{E[\varepsilon\,e^{-\frac32X}]}{E[e^{-\frac32X}]} .$$

Prime by prime, $z=\chi(p)p^{-1/2-it}$, $x=1/p$, uniform phase: $\varepsilon_p=\tfrac{\ln p}{l}\mathrm{Re}\tfrac{z}{1-z}$, $e^{-\frac32X_p}=|1-z|^{3/2}$, and from $\mathrm{Re}\tfrac{z}{1-z}=r\,\partial_r(-\ln|1-z|)$, $r=|z|$:

$$\frac{E[\mathrm{Re}\tfrac{z}{1-z}\,|1-z|^{3/2}]}{E|1-z|^{3/2}}=-\tfrac34\,\tau_p,\qquad \tau_p=\frac{x\;{}_2F_1(\tfrac14,\tfrac14;2;x)}{{}_2F_1(-\tfrac34,-\tfrac34;1;x)}=x-\tfrac{17}{32}x^2+\dots$$

(quadrature: $10^{-10}$ at $p=2,3,7$). $\tau_2=0.3966$, $\tau_3=0.2837$, $\tau_5=0.1809$. The Gaussian form $-\tfrac32\mathrm{cov}(\varepsilon,X)$ has $-\ln(1-x)$ in place of $\tau_p$: 0.6931, 0.4055, 0.2231. Round 228 registered the Gaussian form; that was the error.

**Step 3 (the cut cancels at first order; heuristic).** For CUE($N$), $\ln|\Lambda|=-\mathrm{Re}\sum_nT_n/n$ and density $1+\tfrac2N\mathrm{Re}\sum_nT_n$, $T_n=\mathrm{Tr}\,U^ne^{-in\theta}$ Gaussian of variance $n$: the modes $n\le n_0$ give $E_{\rm tilt}[\varepsilon]=-\tfrac32\,n_0/N$. With $N=2l$, $n_0=\ln X_0$ and the same $W$:

$$\ln K_L=\ln K_{\rm CUE}(2l)+\frac{9\,\tilde c(q)}{8\,l}+O(l^{-2}),\qquad \tilde c(q)=\lim_{X_0\to\infty}\Big[\sum_{p\le X_0,\ p\nmid q}\ln p\;\tau_p-\ln X_0\Big].$$

$\tilde c(q)=-\gamma-\sum_p\tfrac{\ln p}{p(p-1)}+\sum_p\ln p\,(\tau_p-\tfrac1p)-\sum_{p\mid q}\ln p\,\tau_p$: $\tilde c=-1.5574$ ($\zeta$), $-1.869$ ($q=3$), $-1.849$ (5), $-1.816$ (7), $-1.765$ (11), $-2.144$ (12), $-1.747$ (13), $-1.719$ (17). Gaussian form: $c=-1.0117$ ($\zeta$), $-1.457$, $-1.371$, $-1.312$, $-1.240$, $-1.938$, $-1.217$, $-1.184$.
Check of the structure (computed): $N\ln(K(N)/K(\infty))\to-1.1250=-\tfrac98$, so the first-order law reads $\ln K_L=\ln K(\infty)-\tfrac98(1+2|\tilde c|)/(2l)$: for $\zeta$, $K_L\approx0.697\,e^{-2.31/l}$.
Round 228's ansatz: $K(N^{\ast})$, $N^{\ast}=2l/(1+2|c|)$ with the Gaussian $c$, equal to the Gaussian first-order law at first order.

**Step 4 (second order of the same model; computed).** $E(1-\varepsilon)^4$ gives $a=1-3\Lambda_q/l^2$, the Bogomolny-Keating small-gap coefficient ($\sum_{n\le X_0}\Lambda(n)^2/n-\tfrac12\ln^2X_0\to-\Lambda=-1.5731$): $a$ has no $1/l$ term, $K$ has one. This is why no single matrix size fits both.

Not derived: the term of order $1/l^2$ in $K$ (the cut does not cancel there), hence the level at $l\approx4$ and the dependence on $q$ there.

## 3. Ingredients on known data ($q=5,7,11,13$; grids of rounds 206, 217, 224; $t\ge100$; computed)

$q=11$ was measured as an ingredient in round 224 ([r224_ingredients11.json](../../../data/study/r224_ingredients11.json)): known, not fresh.

### 3.1 The small-gap coefficient

$R_2(r)=1+\mathrm{Re}[D(1+ir)+e^{-2ilr}|\zeta_q(1+ir)|^2A(ir)]/(2l^2)$. Round 224 used $\cos(2lr)\,\mathrm{Re}\,G$ for the swap term (the fault round 226 found in round 222). $\mathrm{Im}\,G$ is of order $r$ and enters at the same order as the result:

| | $q=5$ | $q=7$ | $q=11$ | $q=13$ |
|---|---|---|---|---|
| $a(0)$, full swap term | 0.571 | 0.562 | 0.607 | 0.623 |
| $a(0)$ as coded in round 224 | 0.682 | 0.680 | 0.709 | 0.720 |
| $a_{35}$ predicted (formula integrated to $s=0.35$) | 0.667 | 0.662 | 0.700 | 0.713 |
| $a_{35}$ measured | 0.699 | 0.672 | 0.697 | 0.712 |

All moduli, measured over predicted counts: $0.983\pm0.054$ ($s<0.15$), $0.953\pm0.036$ (0.20), $0.989\pm0.025$ (0.25), $1.000\pm0.019$ (0.30), $1.006\pm0.015$ (0.35), $1.003\pm0.010$ (0.45); the as-coded form gives 0.85 to 0.94.
The measured coefficient at $s<0.3$ is 11 % above $a(0)$: $R_2$ rises faster than the GUE shape.

### 3.2 $K$, $P$, moments, the slow field

| | $q=5$ | $q=7$ | $q=11$ | $q=13$ |
|---|---|---|---|---|
| zeros; mean $l$ | 19648; 3.955 | 24030; 3.897 | 48573; 4.101 | 60502; 4.174 |
| $\hat K$ (sd of ln) | 0.321 (0.025) | 0.313 (0.029) | 0.341 (0.020) | 0.347 (0.021) |
| first order, exact tilt | 0.3545 | 0.3541 | 0.3716 | 0.3776 |
| $K(N^{\ast})$ (Gaussian $c$, resummed) | 0.3428 | 0.3487 | 0.3779 | 0.3873 |
| first order, Gaussian | 0.4041 | 0.4078 | 0.4276 | 0.4341 |
| $K(N_{\rm eff})$, corrected $a$; $K(2l)$ | 0.2247; 0.5985 | 0.2201; 0.5971 | 0.2431; 0.6021 | 0.2517; 0.6038 |
| $P$ ($s<0.35$) | 2.279 | 2.329 | 2.392 | 2.365 |
| $P$ of CUE($N_{\rm eff}$), corrected $a$ | 1.671 | 1.658 | 1.691 | 1.705 |
| $K(x)$, $x=0.0175,0.035,0.07,0.14$ | .306 .314 .346 .354 | .328 .307 .354 .358 | .368 .366 .373 .372 | .367 .395 .374 .370 |
| $E(\lvert Z\rvert/\sqrt{M_0})^{1/2}$: measured; $a_k\,$CUE($N_2$) | 0.7119; 0.7123 | 0.7067; 0.7066 | 0.6962; 0.6956 | 0.6931; 0.6924 |
| $E(\lvert Z\rvert/\sqrt{M_0})^{5/2}$: measured; $a_k\,$CUE($N_2$); $a_k\,$CUE($2l$) | 1.492; 1.445; 1.236 | 1.506; 1.464; 1.282 | 1.534; 1.501; 1.356 | 1.542; 1.512; 1.379 |
| mean $\varepsilon$ at zeros, $p\le2$: measured; model | $-0.0160$; $-0.0165$ | $-0.0164$; $-0.0169$ | $-0.0148$; $-0.0151$ | $-0.0142$; $-0.0146$ |
| mean $\varepsilon$ at close pairs, $p\le2$: measured; model $\lambda^4$ | $-0.0454$; $-0.0417$ | $-0.0497$; $-0.0425$ | $-0.0439$; $-0.0391$ | $-0.0432$; $-0.0379$ |

Reading.
- The moments of $|Z|$ follow $a_k\times$ exact CUE($N_2$) moments with $N_2=M_0/a_1-1$ (the size that matches the second moment, 8.6 to 8.9): 0.1 % at power $\tfrac12$, 2 to 3 % low at power $\tfrac52$; with $N=2l$ the power $\tfrac52$ is 10 to 17 % low. ($a_{1/4}=0.9935$, $a_{5/4}=0.9841$, $a_{-3/4}=0.7891$ for $\zeta$.)
- The density model holds at zeros (Landau; 3 %) and semi-quantitatively at close pairs: the tilt there is 10 to 18 % stronger than $\lambda^4$ (for $p\le3$: $-0.107$ against $-0.096$, $q=5$).
- $P$ falls with the gap threshold (2.40 at $s<0.2$, 2.34 at 0.35, 2.20 at 0.6), so $\hat K$ is about 4 % low from this alone.
- Monte Carlo CUE($N$) (computed, scratch): $P\,a/C_P$ at gaps below 0.3 to 0.35 is within 2 % of $K(N)$ for $N=3,4,8$ and 4 to 5 % low for $N=16$. $K(x)$ at fixed $x$ is biased low and the bias grows with $N$ ($x=0.07$: 1.02, 0.93, 0.91, 0.75, 0.55 for $N=2,3,4,8,16$), so $K(x)$ is reported only. At $l\approx4$ the measured $K(x)$ is flat in $x$, the shape of $N\approx2$ to 3, not of $N=2l\approx8$.
- The "1.29" of round 224 was $P$ against CUE($N_{\rm eff}$) with the faulty $a$. With the corrected $a$: $P/P_{\rm CUE}(N_{\rm eff})=1.36$ to 1.43, and $\hat K/K(N_{\rm eff})=1.38$ to 1.43.

## 4. Round 228: registered test (Gaussian first-order law and the ansatz $K(N^{\ast})$)

Fresh grids, built after commit 18b67f7c. $\zeta$ by the Riemann-Siegel sum with the term $C_0$, phases in long double, against mpmath at 4 points ($10^{-4}$, $2\cdot10^{-6}$, $2\cdot10^{-8}$); characters by Euler-Maclaurin class sums (imaginary part below $10^{-10}$).

| object | window | $h$ | zeros | $l$ | $\hat K$ (sd ln) | $K(N^{\ast})$ | $\ln\hat K/K(N^{\ast})$ | first order Gaussian, ln | $K(N_{\rm eff})$, ln | $K(2l)$, ln | $a_{35}$: meas., pred. | $P$; $P^{\ast}$; CUE($N_{\rm eff}$) | $\ln c_0^B/c_0^{A\ast}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zeta_a | $[2000.5, 21999]$ | 0.025 | 23555 | 3.725 | 0.3502 (0.032) | 0.3922 | $-0.113$ | 0.4363, $-0.220$ | 0.2570, $+0.310$ | 0.5930, $-0.527$ | 0.757, 0.739 | 2.287; 2.624; 1.714 | $-0.055$ |
| zeta_b | $10^6+[0.5, 31499]$ | 0.016 | 60124 | 5.997 | 0.4628 (0.021) | 0.5054 | $-0.088$ | 0.5232, $-0.123$ | 0.4083, $+0.125$ | 0.6326, $-0.312$ | 0.877, 0.891 | 2.344; 2.519; 2.035 | $-0.188$ |
| zeta_c | $10^8+[0.5, 7579]$ | 0.012 | 20002 | 8.291 | 0.4893 (0.039) | 0.5574 | $-0.130$ | 0.5670, $-0.147$ | 0.4796, $+0.020$ | 0.6504, $-0.285$ | 0.917, 0.944 | 2.329; 2.577; 2.218 | $-0.328$ |
| chi3 | $[500, 5999]$ | 0.025 | 6289 | 3.620 | 0.2608 (0.058) | 0.2970 | $-0.130$ | 0.3744, $-0.362$ | 0.1957, $+0.287$ | 0.5900, $-0.816$ | 0.603, 0.626 | 2.230; 2.447; 1.606 | $+0.044$ |
| chi12 | $[300, 3999]$ | 0.025 | 4799 | 4.101 | 0.2772 (0.057) | 0.2605 | $+0.062$ | 0.3534, $-0.243$ | 0.2102, $+0.277$ | 0.6025, $-0.776$ | 0.633, 0.635 | 2.163; 2.028; 1.630 | $+0.218$ |
| q17 (14 functions) | $[100, 2999]$ | 0.025 | 52438 | 4.096 | 0.3439 (0.020) | 0.3878 | $-0.120$ | 0.4342, $-0.233$ | 0.2488, $+0.323$ | 0.6021, $-0.560$ | 0.716, 0.712 | 2.345; 2.659; 1.700 | $-0.052$ |

$P^{\ast}=C_PK(N^{\ast})/a(0)$. No extremum on the wrong side of the axis.

| rule | content | outcome |
|---|---|---|
| R1 | zeta_b, zeta_c pooled: $\lvert\ln\hat K/K(N^{\ast})\rvert\le0.10$ | pass, at the edge: $-0.098\pm0.019$ |
| R2 | $K(2l)$ rejected at $10^6$, $10^8$ (below $-0.07$) | pass: $-0.312$, $-0.285$ |
| R3 | six pooled in $[-0.17,+0.05]$ | pass: $-0.102\pm0.012$ |
| R4 | 5 of 6 in $[-0.25,+0.12]$ widened by 3 sd | pass: 6 of 6 |
| R5 | rms about $K(N^{\ast})$ below that about $K(N_{\rm eff})$ and $K(2l)$ | pass: 0.110 against 0.250, 0.583 (Gaussian first order: 0.234) |
| R6 | $\ln\hat K({\rm chi12})/\hat K({\rm q17})<-0.12$ | pass: $-0.215\pm0.061$ (predicted $-0.398$); chi3 against zeta_a: $-0.295\pm0.066$ (predicted $-0.278$) |
| R7 | pooled $\ln P/P^{\ast}$ in $[-0.22,0]$; $\ln P/P_{\rm CUE}(N_{\rm eff})>0.15$ for $l<4.5$ | pass: $-0.101\pm0.008$; $+0.310$ (at $10^6,10^8$: $+0.131$) |
| R8 | Gaussian first-order law at $10^8$: within 0.10 | **fail**: $-0.147\pm0.039$ (at $10^6$: $-0.123\pm0.021$) |
| R9 | $a_{35}$ against the integrated formula, pooled within 0.06 | pass: $-0.008\pm0.011$ |
| R10 | $\ln c_0^B/c_0^{A\ast}$ pooled over $l<4.5$ in $[-0.15,+0.05]$ | pass: $-0.048\pm0.015$ (with $K(N_{\rm eff})$: $+0.379$) |

Reading. $K(N^{\ast})$ is 10 % above $\hat K$ on every object but chi12, also at $l=8.3$ where it equals the Gaussian first-order law: the offset does not decay, so the first-order coefficient was wrong (R8). The pair-correlation formula with the full swap term holds on fresh data (R9). $c_0^B/c_0^{A\ast}$ at $10^6$, $10^8$ is low as the finite-height bias of section 3.2 says.
Exploratory: $K(0.14)/K(0.035)$ = 1.02, 0.79, 0.63, 1.16, 1.05, 0.99 (sd 0.05, 0.015, 0.018, 0.17, 0.18, 0.03) against the CUE shape at $N^{\ast}$: 0.95, 0.88, 0.81, 0.95, 0.95, 0.95 and at $2l$: 0.74, 0.63, 0.57, 0.75, 0.72, 0.72: at $l\approx4$ the shape of a small matrix; at $10^8$ in between.

## 5. Round 228b: registered test of the exact tilt (three fresh windows of $\zeta$)

Registered after the run of section 4 (the law is post hoc on that data), before these grids (commit 50f3e8ba).

| object | window | $h$ | zeros | $l$ | $\hat K$ (sd ln) | first order, exact tilt | ln | first order, Gaussian | ln | $\ln\hat K/K(N^{\ast})$ | $l\ln\hat K/K(2l)$ | $a_{35}$: meas., pred. |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zeta_f | $10^5+[0.5, 32449]$ | 0.02 | 50726 | 4.911 | 0.4161 (0.022) | 0.4329 | $-0.040$ | 0.4905 | $-0.165$ | $-0.110$ | $-1.947$ | 0.847, 0.841 |
| zeta_d | $10^7+[0.5, 13199]$ | 0.0135 | 29999 | 7.140 | 0.4727 (0.022) | 0.5030 | $-0.062$ | 0.5482 | $-0.148$ | $-0.125$ | $-2.196$ | 0.902, 0.924 |
| zeta_e | $10^9+[0.5, 3993]$ | 0.0105 | 12001 | 9.443 | 0.5071 (0.056) | 0.5450 | $-0.072$ | 0.5816 | $-0.137$ | $-0.124$ | $-2.432$ | 0.969, 0.958 |

| rule | content | outcome |
|---|---|---|
| S1 | pooled $\ln\hat K/$law within 0.08 | pass: $-0.053\pm0.015$ |
| S2 | Gaussian law rejected (below $-0.08$) | pass: $-0.155$ |
| S3 | $l\ln(\hat K/K(2l))$ pooled in $[-2.3,-1.5]$ | pass: $-2.04\pm0.09$ (exact tilt $-1.752$, Gaussian $-1.138$) |
| S4 | each object within $\max(3\,{\rm sd},0.10)$ | pass: $-0.040$, $-0.062$, $-0.072$ |

Post hoc on round 228's objects with the exact tilt: zeta_a $-0.058$, zeta_b $-0.020\pm0.021$, zeta_c $-0.073\pm0.039$, q17 $-0.089$, chi3 $-0.237$, chi12 $-0.189$; known $q=5,7,11,13$: $-0.099$, $-0.123$, $-0.086$, $-0.086$.

## 6. Verdict

- **What the 1.29 was.** Not an Euler-product constant: at leading order the prime factor cancels in $P$ and $K$ (step 1), and the measured deficit of $K$ against CUE($2l$) scales as $1/l$ over $l=3.7$ to 9.4. It is a finite-height term of order $1/l$ whose coefficient is arithmetic: $\tfrac98(1+2|\tilde c(q)|)/2$ in $\ln K$, the 1 from the matrix, $2|\tilde c|$ from the exact Euler-factor tilt of the zero density at close pairs. Part of the number 1.29 itself was the faulty swap term in round 224's $a$.
- **Status of the first-order law** $\ln K_L=\ln K_{\rm CUE}(2l)+9\tilde c/(8l)$: heuristic derivation, registered on three windows of $\zeta$ (4 of 4). It is not exact on the data: the six windows of $\zeta$ sit at $-0.02$ to $-0.07$ with no decay in $l$ (pooled registered $-0.053\pm0.015$). The estimator's own bias (4 % from the gap threshold, 0 to 5 % in CUE for $N=8$ to 16) covers this range; a missing piece of the $1/l$ coefficient of about $-0.3$ is not excluded (measured coefficient $-2.04\pm0.09$ against $-1.75$).
- **Level at $l\approx4$ and the dependence on $q$: open.** The first-order law is 9 to 12 % high for complex characters and 19 to 24 % high for the real characters mod 3 and 12 (second order). For the Gaussian-resummed form: $\hat K=0.90\,K(N^{\ast})$ on 12 of 13 objects (known 4, fresh 9; chi12 at 1.06), from $l=3.6$ to 9.4: an empirical regularity with no derivation (its first-order term is the wrong one).
- **Law A of round 224 corrected.** $c_0^{A\ast}$ with $K(N^{\ast})$ gives $c_0^B/c_0^{A\ast}=0.95$ ($l<4.5$, fresh, R10) where $K(N_{\rm eff})$ with the corrected $a$ gives 1.46. This uses the empirical $K(N^{\ast})$.

## 7. Registration slips

- Round 228: the dry run of the code used $\zeta$ near $5\cdot10^5$ (15,000 zeros, $l=5.65$), seen before the registration ($-0.085\pm0.035$); R7's second part was restricted to $l<4.5$ after it. The ansatz $K(N^{\ast})$ and the estimator $\hat K$ were chosen on known data; the intervals of R3 and R7 are centred on the known offset, so they test stability, not the law at zero offset.
- R1 passed at $-0.098$ against a bound of 0.10 while the offset is $5\sigma$ from zero: read it as a stable factor, not as agreement.
- Round 228b is post hoc on round 228's objects and tests $\zeta$ only; the dependence of $\tilde c$ on $q$ is not registered. The task asked for one registration file; the second one exists because the first derived rule failed.
- R6's prediction ($-0.398$) was missed by $3\sigma$ in size (measured $-0.215$) though the rule (below $-0.12$) passed.
- The pass probabilities in both files are estimates, not computed. $J$ has a logarithmically divergent variance (terms $|Z'|^{-3/2}$ at close pairs); the block bootstrap understates its error somewhat (largest term 0.1 to 0.9 % of the sum on known data).
- The CUE Monte Carlo for the estimator bias (seeds 2281, 2282, scratch scripts) is not in the repo; the check script has its own for $N=4$.

## 8. Independent check ([r228_check.py](../r228_check.py)); CHECK PASS

- Registered hashes of r228.py, r228b.py and both prediction files; commit times before grid times before run times, for both rounds.
- Own zeros and extrema (cubic spline roots) on zeta_b, chi3, zeta_e: zeros and close pairs identical in number (60124/2240, 6289/161, 12001/494); $P$ within 0.2 %, $a_{35}$ identical; own pair-correlation integral: $\rho$ within 0.3 %; $\hat K$ 0.4619 (0.4628), 0.2616 (0.2608), 0.5066 (0.5071).
- $c(1)=-1.01155$ and $\tilde c(1)=-1.55675$ by direct sums to $10^6$ (the tilt by quadrature); $K(2)$, $K(4)$, $E|\Lambda_2|^2=3$, slope $-1.127$; CUE(4) Monte Carlo: $P\,a/C_P=0.511$ against 0.507.
- Limits: the grids are those of r228.py (checked against mpmath at 4 points each; the character code against mpmath.dirichlet at $t=20.3$, $55.7$ only); the bootstrap and the window averages have one implementation.

## 9. Classical and ours

Classical (from memory, not searched): CUE moments, hybrid product, Landau's formula, discrete negative moments, lower-order terms of the pair correlation and their matrix size.
Ours, prior art not checked: the first-order law for $K$ with $\tilde c(q)$ and $\tau_p$, the identity $N\ln(K(N)/K(\infty))\to-\tfrac98$, the reading of the Bogomolny-Keating term as $E(1-\varepsilon)^4$, all measurements.

## 10. Rerun

```
J=/home/bas/.claude/jobs/984f6317/tmp; W=$J/r228; P=.venv/bin/python3; S=writeup/code/study
(ulimit -v 900000; timeout 600 nice $P $S/r228.py consts > consts.log 2>&1)                           # 15 s, ends in CONSTS PASS
(ulimit -v 900000; timeout 900 nice $P $S/r228.py known $J/r206 $J/r217 $J/r224 > known.log 2>&1)     # 25 s
(ulimit -v 900000; timeout 600 nice $P $S/r228.py theory > theory.log 2>&1)                           # 5 s; rewrites r228_theory.json (hash registered)
for o in zeta_a zeta_b zeta_c chi3 chi12 q17; do (ulimit -v 900000; timeout 1200 nice $P $S/r228.py grid $W $o > grid_$o.log 2>&1); done   # 1, 12, 36, 30, 71, 68 s; only if missing
(ulimit -v 900000; timeout 900 nice $P $S/r228.py run $W > run.log 2>&1)                              # 20 s
(ulimit -v 900000; timeout 600 nice $P $S/r228b.py theory > theoryb.log 2>&1)                         # 5 s, ends in THEORY PASS
for o in zeta_f zeta_d zeta_e; do (ulimit -v 900000; timeout 1200 nice $P $S/r228b.py grid $W $o > grid_$o.log 2>&1); done                # 4, 25, 114 s; only if missing
(ulimit -v 900000; timeout 900 nice $P $S/r228b.py run $W > runb.log 2>&1)                            # 10 s
(ulimit -v 900000; timeout 900 nice $P $S/r228_check.py $W > check.log 2>&1)                          # 60 s, ends in CHECK PASS
```

Rebuilding a grid changes its file time; the check then still passes (it asks for grids after the commits and before the run files, so rerun `run` after any rebuild).
