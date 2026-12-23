# The corner of the form factor for degree 2: the swap term and its arithmetic comb (round 229)

> **In short:** Round 225 found that the zeros above height $T$ of a degree-2 $L$-function count at $x$ by a function $D(s)$ of $s = \tfrac12\ln(NT^2/4\pi^2x)$, and that a sharp corner missed its limit ($\chi^2 = 117.1$ against $112.3$). (1) The swap term of the ratios recipe gives $D = D_0 + D_c$, $D_c$ an integral of $Z(r) = \prod_pE_p(ir)/(1-1/p)^2$. (2) Two local identities make it finite. (3) On round 225's cells $\chi^2$ falls to $99.0$. (4) Blind on 17a, 19a, 37b (162 cells): $\chi^2$ $200.6 \to 165.9$, amplitude $1.20 \pm 0.20$; four rules pass. A mirrored comb fits almost as well.

Pre-registration: [round229.txt](../../../data/study/preregister/round229.txt) (commit 580d06a0, before the fresh zeros and prime sums existed). Code: [r229.py](../r229.py) (sha256 `0d1672ad…e73007`, registered, not edited after the blind run); independent check [r229_check.py](../r229_check.py); post hoc [r229_posthoc.py](../r229_posthoc.py). Data: [r229_predictions.json](../../../data/study/r229_predictions.json) (sha256 `b00ca99e…30be054`, registered), [r229_blind.json](../../../data/study/r229_blind.json), [r229_posthoc.json](../../../data/study/r229_posthoc.json); outputs [theory](../../../data/study/r229_theory_output.txt), [fresh](../../../data/study/r229_fresh_output.txt), [blind](../../../data/study/r229_blind_output.txt), [check](../../../data/study/r229_check_output.txt), [post hoc](../../../data/study/r229_posthoc_output.txt). Round 225: [TAIL_DEGREE2_23DEC.md](TAIL_DEGREE2_23DEC.md); the swap term for characters: [CROSSZEROS_23DEC.md](../notes/CROSSZEROS_23DEC.md), [LOCAL_LAWS_23DEC.md](../notes/LOCAL_LAWS_23DEC.md). Labels: **proved**, **derived**, **heuristic**, **computed**. No literature search this round; statements about the literature are from memory.

## 1. Setting

Conventions of rounds 220 and 225: analytic normalisation, $\rho = \tfrac12 + i\gamma$, sums over both signs of $\gamma$, $u = \ln x$, $y = 1 + \delta$, $\ell(g) = \ln(\sqrt N g/2\pi)$ (density of zeros $\ell/\pi$ per unit $g > 0$, Heisenberg time $u_H(g) = 2\ell(g) = \ln(Ng^2/4\pi^2)$),

$$R_T(u) = -\sum_{|\gamma|>T}\frac{e^{i\gamma u}}{\rho},\qquad X(u) = \sqrt y\,R_T(u+\ln y) - R_T(u),\qquad q = \operatorname{mean}_W X^2 - V_\delta(T),$$

with $V_\delta(T)$ the exact diagonal mass of the tail. Round 225: $\mathbb E\,q = -\tfrac2{\pi T}\operatorname{mean}_W[y\,D(s(u+\ln y)) + D(s(u))] + \text{lag}$, $s(u) = \ell(T) - u/2 = \tfrac12\ln\tfrac{NT^2}{4\pi^2x}$, and the registered sharp form (hypothesis B there, **H0** here)

$$D_0(s) = s + 1\ \ (s \ge 0),\qquad D_0(s) = e^{s}\ \ (s < 0).$$

Local data of $f$: $\lambda_j = \lambda_f(p^j)$ (so $\lambda_1 = a_p/\sqrt p$, $\lambda_{j+1} = \lambda_1\lambda_j - \lambda_{j-1}$ at a good prime, $\lambda_j = \lambda_1^j$ at a prime of multiplicative reduction), $1/L(s,f) = \sum\mu_f(n)n^{-s}$ with $\mu_f(p) = -\lambda_1$, $\mu_f(p^2) = 1$ (good) or $0$ (bad), $\Lambda_f(p^k) = (\alpha^k + \beta^k)\ln p$.

## 2. Derivation

**Step 1 (exact algebra; then the two-point function).** On a window the mean of $R_T(u)^2$ is the pair sum $2\operatorname{Re}\sum_{\gamma,\gamma'>T}e^{i(\gamma-\gamma')u}/(\rho\bar\rho')$ up to terms oscillating with $\gamma + \gamma'$. With the two-point density $R_2(g, g+r) = \delta(r)d(g) + d(g)d(g+r) + C(r;g)$, $d = \ell/\pi$, and $1/(\rho\bar\rho') \to 1/g^2$:

$$\mathbb E\,R_T(u)^2 = 2\int_T^\infty\frac{dg}{g^2}\,I(u;g),\qquad I(u;g) = d(g) + \int C(r;g)\,e^{iru}\,dr .$$

(*derived*; neglected: the smooth part $d\cdot d$, mean square below $10^{-6}$; pairs across the cut, relative size $r/T$; the $O(1/g)$ terms of the density.) White tail: $I = d$. Sharp form factor: $I = d\min(1, u/u_H)$.

**Step 2 (diagonal term; heuristic, the method of Bogomolny and Keating, quoted from memory).** From $d - \bar d = -\tfrac1\pi\operatorname{Re}\sum\Lambda_f(n)n^{-1/2-it}$ the diagonal part of $C$ is $\tfrac1{2\pi^2}\operatorname{Re}\sum_n\Lambda_f(n)^2n^{-1-ir}$, and its transform is a comb at the prime powers:

$$\int C_{\rm diag}(r)e^{iru}dr = \frac1{2\pi}\sum_n\frac{\Lambda_f(n)^2}{n}\,\delta(u - \ln n)\qquad(u > 0).$$

Inserted in step 1 this is the prime diagonal of round 225, $\tfrac1{\pi T}\tfrac{d}{du}\sum_{n\le e^u}\Lambda_f(n)^2/n$ (*proved there* by Parseval on the prime side). Its smooth part is $u/(2\pi)$ because $\sum_n\Lambda_f(n)^2n^{-s}$ has a double pole at $s = 1$ (Rankin–Selberg: $L(s, f\times f) = \zeta(s)L(s,\mathrm{sym}^2f)$ has a simple pole).

**Step 3 (swap term; heuristic: the ratios recipe of Conrey, Farmer, Zirnbauer and Conrey, Snaith, quoted from memory, applied here to one degree-2 $L$-function in the $t$-aspect).** In the average over $t$ of $L(\tfrac12+\alpha+it)L(\tfrac12+\beta-it)/[L(\tfrac12+\gamma+it)L(\tfrac12+\delta-it)]$ the recipe keeps the diagonal of the product of the first halves of the two approximate functional equations, $G(\alpha,\beta,\gamma,\delta)$, and of the second halves, $X\cdot G(-\beta,-\alpha,\gamma,\delta)$ with $X = X(\tfrac12+\alpha+it)X(\tfrac12+\beta-it) = (Nt^2/4\pi^2)^{-(\alpha+\beta)}(1 + O(1/t))$ (functional equation $\Lambda(s) = (\sqrt N/2\pi)^s\Gamma(s+\tfrac12)L(s) = \varepsilon\Lambda(1-s)$; $\varepsilon^2 = 1$). The pair correlation is $\partial_\alpha\partial_\beta$ at $\gamma = \alpha$, $\delta = \beta$, $\alpha + \beta = ir$. In the swapped term the local sum over $p^m, p^n$ (numerators) and $p^h, p^k$ (denominators) with $m + h = n + k$ is

$$E_p(z) = \sum_{j\ge-2}c_j(p)^2\,p^{jz},\qquad c_j(p) = \sum_{k=0}^{2}\mu_f(p^k)\,\lambda_f(p^{k+j})\,p^{-k-j/2},\qquad z = \alpha+\beta,$$

($j = m - k = n - h$; the exponent $m\beta + n\alpha - h\alpha - k\beta = jz$ depends on $z$ only). The two factors $1/L(1 - \alpha + \gamma, f\times f)$, $1/L(1 - \beta + \delta, f\times f)$ vanish at the point and take the two derivatives; the residue $R$ of $L(s, f\times f)$ cancels against the Euler product $R = \prod_pL_p(1)(1 - 1/p)$:

$$C(r;g) = \frac1{2\pi^2}\operatorname{Re}\Bigl[\sum_n\frac{\Lambda_f(n)^2}{n^{1+ir}} + \Bigl(\frac{Ng^2}{4\pi^2}\Bigr)^{-ir}Z(r)\Bigr],\qquad Z(r) = \prod_p\frac{E_p(ir)}{(1-1/p)^2} = |\zeta(1+ir)|^2\prod_p\frac{E_p(ir)\,|1 - p^{-1-ir}|^2}{(1-1/p)^2}.$$

The second product converges (conditionally; its terms are $(\lambda_1^2 - 1)(2\cos(r\ln p) - 2)/p + O(p^{-2})$). Closed forms (*proved*, checked against the definition to $3\cdot10^{-16}$): at a good prime $c_j = p^{-j/2}(1 - \tfrac1p)(\lambda_j - \lambda_{j+2}/p)$ for $j \ge -1$ (with $\lambda_{-1} = 0$) and $c_{-2} = 1/p$; at a bad prime $c_j = \lambda_1^jp^{-j/2}(1 - p^{-2})$ for $j \ge 0$ and $c_{-1} = -\lambda_1p^{-1/2}$. For $\zeta$ the same computation gives $E_p = p^{-1-z} + (1-\tfrac1p)^2/(1 - p^{z-1})$ and $Z = \zeta(1+z)\zeta(1-z)A(z)$ with the Conrey–Snaith factor $A$: the classical formula.

**Step 4 (two identities; proved).** $F_p(x) = \sum_jc_jx^j = L_p(x/\sqrt p)/L_p(1/(x\sqrt p))$ (local factors as functions of $p^{-s}$) $= \frac{(1 - \alpha/(x\sqrt p))(1 - \beta/(x\sqrt p))}{(1 - \alpha x/\sqrt p)(1 - \beta x/\sqrt p)}$. With $\beta = \bar\alpha$, $|\alpha| = 1$, numerator and denominator are complex conjugates on $|x| = 1$, so $|F_p| = 1$ there:

- $\sum_jc_j^2 = 1$ (Parseval), hence $E_p(0) = 1$ and $Z(r) = r^{-2} + O(1)$ at $r \to 0$: the double pole of the swap term cancels the $-r^{-2}$ of the diagonal (finite pair density at $r = 0$);
- $\sum_jj\,c_j^2 = 0$ (the winding number of $F_p$: two zeros and a double pole inside the circle; one and one at a bad prime), hence $Z$ has no $1/r$ term.

So $Z_{\rm reg}(r) = Z(r) - r^{-2}$ is bounded and smooth, with $Z_{\rm reg}(-r) = \overline{Z_{\rm reg}(r)}$.

**Step 5 (the form factor of one zero; derived from steps 2–4).** With $\mathrm{f.p.}\int r^{-2}e^{irv}dr = -\pi|v|$ and $Y(v) = \int Z_{\rm reg}(r)e^{irv}dr$,

$$I(u;g) = \frac1{2\pi}\sum_n\frac{\Lambda_f(n)^2}n\delta(u-\ln n) - \frac{(u - u_H)_+}{2\pi} + \frac{Y(u - u_H)}{4\pi^2},\qquad u_H = 2\ell(g)$$

(the mirror term at $v = -(u + u_H)$ is dropped). The first two terms are the sharp form factor $d\min(1,u/u_H)$ with the actual prime sum in place of $u$. $Y$ is the arithmetic of the corner: formally $Z = \sum_qC(q)q^{ir}$ over rationals $q = \prod p^{j_p}$, $C(q) = \prod c_{j_p}^2/(1-1/p)^2$, so $Y$ is a comb of masses $2\pi C(q)$ at $u = u_H - \ln q$ minus its smooth mean: **before the corner at every $\ln(Ng^2/4\pi^2) - \ln(a/b)$ with $a > b$, after the corner only at fractions $q < 1$, whose denominators carry $p$ or $p^2$ only** ($j \ge -2$). This is the dual of the prime comb at $u = \ln n$: an approximate functional equation for the form factor, the dual variable being $Ng^2/(4\pi^2x)$. The mass at $q = 1$, exactly at the corner, is $2\pi M_f$ with

$$M_f = \prod_p\frac{c_0(p)^2}{(1-1/p)^2} = \prod_{p\nmid N}\Bigl(1 - \frac{\lambda_f(p^2)}p\Bigr)^2\prod_{p\mid N}\Bigl(1 + \frac1p\Bigr)^2$$

(the mean value of $Z$ on the line): $0.932$ (11a), $0.048$ (37a), $3.644$ (17a), $2.286$ (19a), $5.972$ (37b); on $r \in [50, 200]$ the tables average to $0.925$, $-0.033$, $3.650$, $2.351$, $5.947$ (*computed*).

**Step 6 (the average over the tail and over the window; exact).** With $g = Te^{w/2}$, $2\,dg/g^2 = e^{-w/2}dw/T$, $u_H(g) = u_H(T) + w$ and $\int_0^\infty e^{-w/2-irw}dw = (\tfrac12+ir)^{-1}$:

$$\boxed{\;D(s) = D_0(s) + D_c(s) + D_p(u),\qquad D_c(s) = -\frac1{4\pi}\operatorname{Re}\int_0^\infty\frac{Z_{\rm reg}(r)\,e^{-2irs}}{\tfrac12 + ir}\,dr,\qquad D_p(u) = \tfrac12\Bigl(u - \frac{d}{du}\sum_{n\le e^u}\frac{\Lambda_f(n)^2}n\Bigr)\;}$$

$$\mathbb E\,q = -\frac2{\pi T}\operatorname{mean}_W\bigl[y\,D(s(u+\ln y)) + D(s(u))\bigr] + \text{lag},\qquad \operatorname{mean}_We^{-2irs(u)} = e^{ir(u_{\rm mid} - 2\ell(T))}\operatorname{sinc}\frac{rL_W}2 .$$

$D_0$ is recovered exactly: $\tfrac1\pi\int_T^\infty g^{-2}(u - u_H(g))_+dg$ turns $s + 1$ into $e^s$ for $s < 0$. Each mass of the comb becomes a one-sided exponential: $D_c(s) \ni -\tfrac14C(q)\,q^{-1/2}e^{s}\,[s < \tfrac12\ln q]$; at the corner $D$ steps down by $M_f/4$. The lag term (correlation at lag $\ln y$) is kept in the form of round 225, the same for H0 and H1.

**Step 7 (far side; computed, with a heuristic reason).** For $s \to -\infty$ the integral gives $D_c \to -\tfrac14e^s(Z(z)|_{z=-1/2} + 4)$ if $Z$ continues to $\operatorname{Re}z = -\tfrac12$, so $D \to -\tfrac14e^sZ(-\tfrac12)$. In the tables $D_c/D_0 = -0.99, -0.91, -0.81, -1.07, -1.19$ (11a, 37a, 17a, 19a, 37b) at $s = -4$: the derived $D$ decays faster than $e^s$, i.e. $Z$ is small at $z = -\tfrac12$ (for $\zeta$ the factor $1/\zeta(2+2z)$ of $A$ vanishes there). After the corner the tail has its full diagonal mass almost at once; the sharp form keeps a deficit $e^s$ from the zeros still on the ramp, and the arithmetic comb cancels it.

**What is what.** Proved: the algebra of steps 1 and 6, the local factor and the identities of step 4. Recipe-heuristic: steps 2, 3 (so the formula for $C$), and the reduction of step 1 to the two-point function. Quoted from memory: the recipe, the $\zeta$ formula it reduces to, Rankin–Selberg. Ours, prior art not checked: $Z$ for degree 2 in this form, the identities, $D(s)$, the test.

## 3. Numerics

$r$-grid of midpoints, step $0.02$, to $r = 200$ (to $100$: $D$ changes by less than $2\cdot10^{-4}$); local factors exact for $p \le 3000$ and to first order in $1/p$ for $3000 < p \le 10^6$; $\zeta(1+ir)$ by Euler–Maclaurin (mpmath: $2\cdot10^{-15}$); prime diagonal exact to $4\cdot10^6$ (11a, 37a) or $10^6$ (fresh curves), smooth beyond. $Z_{\rm reg}(0) = 4.05, 2.70, 3.48, 3.33, 2.72$ (11a, 37a, 17a, 19a, 37b). For the bands of round 225 the same kernel is summed zero by zero: $\Delta\mathbb E\,q = \sum_\gamma\tfrac2{|\rho|^2}\tfrac\pi{\ell(\gamma)}\tfrac1{2\pi^2}[y\Psi_L(u_{\rm mid} + \ln y - u_H(\gamma)) + \Psi_L(u_{\rm mid} - u_H(\gamma))]$, $\Psi_L(v) = \operatorname{Re}\int_0^{200}Z_{\rm reg}e^{irv}\operatorname{sinc}(rL/2)dr$.

The corner function (means over $0.25$ in $s$; $D = D_0 + D_c$):

| $s$ | $D_0$ | $D_c$: 11a | 37a | 17a | 19a | 37b |
|---|---|---|---|---|---|---|
| $+2.0$ | $3.000$ | $-0.020$ | $-0.031$ | $-0.020$ | $-0.006$ | $-0.022$ |
| $+1.0$ | $2.000$ | $+0.094$ | $-0.087$ | $-0.152$ | $-0.025$ | $-0.063$ |
| $+0.5$ | $1.500$ | $-0.073$ | $-0.077$ | $+0.067$ | $-0.279$ | $-0.116$ |
| $+0.25$ | $1.250$ | $-0.501$ | $-0.036$ | $-0.121$ | $-0.134$ | $+0.142$ |
| $0.0$ | $1.000$ | $-0.296$ | $-0.066$ | $-0.435$ | $-0.223$ | $-0.245$ |
| $-0.25$ | $0.779$ | $-0.153$ | $-0.245$ | $-0.405$ | $-0.344$ | $-0.516$ |
| $-0.5$ | $0.607$ | $-0.509$ | $-0.167$ | $-0.079$ | $-0.231$ | $-0.143$ |
| $-0.75$ | $0.472$ | $-0.770$ | $-0.050$ | $-0.371$ | $-0.337$ | $-0.335$ |
| $-1.0$ | $0.368$ | $-0.623$ | $-0.234$ | $-0.482$ | $-0.291$ | $-0.181$ |
| $-1.5$ | $0.223$ | $-0.205$ | $-0.334$ | $-0.148$ | $-0.278$ | $-0.167$ |
| $-2.0$ | $0.135$ | $-0.154$ | $-0.149$ | $-0.201$ | $-0.176$ | $-0.120$ |
| $-3.0$ | $0.050$ | $-0.048$ | $-0.048$ | $-0.039$ | $-0.044$ | $-0.057$ |
| $-4.0$ | $0.018$ | $-0.018$ | $-0.017$ | $-0.015$ | $-0.020$ | $-0.022$ |

The function is not universal: it depends on the curve through its Rankin–Selberg coefficients, and it is negative between $s \approx 0.5$ and the far side, where it cancels $D_0$. The prime term $D_p$ is small (at most $4\cdot10^{-5}$ in $q$, a third of a standard deviation in one cell).

## 4. Known data (not blind; computed before the registration)

Round 225's 80 cells (11a: tail above 1500, bands $(500,1000]$, $(1000,1500]$; 37a: tail above 1000, band $(500,1000]$; decade windows; $\delta = 0.1, 0.5, 1.5, 2.5$; covariance of hypothesis B; limit $112.33$):

| | $\chi^2$ | 11a b1 | 11a b2 | 11a tail | 37a b1 | 37a tail |
|---|---|---|---|---|---|---|
| H0 (sharp) | $117.1$ | $10.3$ | $24.5$ | $33.6$ | $16.4$ | $32.3$ |
| H1 (derived) | $99.0$ | $13.2$ | $20.2$ | $20.2$ | $17.5$ | $28.0$ |

Amplitude of the correction ($a = (\mu_1-\mu_0)^{\mathsf T}\Sigma^{-1}(q-\mu_0)/d^2$): $0.79 \pm 0.18$; amplitude of H1 $0.938 \pm 0.032$ (H0: $0.912 \pm 0.032$). With the swap term alone (no $D_p$): $98.1$. Tail cells, examples: 11a W3, $\delta = 0.1$: $q = +0.00009$, H0 $-0.00039$, H1 $+0.00006$ (sd $0.00017$); 11a W2, $\delta = 2.5$: $-0.00112$, $-0.00174$, $-0.00102$ ($0.00029$); 37a W4, $\delta = 0.1$: $+0.00058$, $-0.00033$, $+0.00007$ ($0.00050$).

The pooled $D$ table of round 225 ($\delta = 0.05$, unit windows, 45 cells):

| $s$ | measured | $D_0$ | derived | se |
|---|---|---|---|---|
| $[1.0, 2.1)$ | $2.44$ | $2.53$ | $2.56$ | $0.10$ |
| $[0.5, 1.0)$ | $1.62$ | $1.76$ | $1.79$ | $0.14$ |
| $[0.0, 0.5)$ | $0.94$ | $1.26$ | $1.04$ | $0.15$ |
| $[-0.5, 0.0)$ | $0.30$ | $0.80$ | $0.57$ | $0.17$ |
| $[-1.0, -0.5)$ | $0.17$ | $0.49$ | $0.00$ | $0.17$ |
| $[-1.5, -1.0)$ | $0.15$ | $0.29$ | $-0.08$ | $0.17$ |
| $[-2.2, -1.5)$ | $0.11$ | $0.15$ | $-0.01$ | $0.13$ |
| $[-3.4, -2.2)$ | $0.22$ | $0.07$ | $0.00$ | $0.19$ |

Dry run of the fresh design on the same two curves (cuts 250, 500, 1000; half-decade windows): 11a $\chi^2$ $68.8$ (H0), $69.4$ (H1) on 54, amplitude $0.49 \pm 0.21$; 37a $62.2$, $60.9$, $0.71 \pm 0.56$. The known data favoured H1 on round 225's cells and did not separate the two on the dry-run cells; this was registered as such.

## 5. The blind test

Fresh curves 17a1, 19a1, 37b1 (prime conductor, rank 0; chosen before any data among eight candidates for the largest predicted separation). Zeros to height 1000 by PARI (1747, 1762, 1871; first zeros $4.74199316$, $5.03912355$, $3.50910294$); $a_p$ for the $1857859$ primes to $3\cdot10^7$. Cells: tails above $T = 250, 500, 1000$; six half-decade windows from $10^4$ to $10^7$; $\delta = 0.1, 0.5, 1.5$: 162 cells. Covariance: the tail model of round 225 (B form), nested over the cuts. Corners $NT^2/4\pi^2$: $2.7\cdot10^4$ to $9.4\cdot10^5$.

| rule | content | $P(\text{pass}\mid\text{H1})$, $P(\text{pass}\mid\text{H0})$ | result | outcome |
|---|---|---|---|---|
| R1 | $\chi^2$(H1) $\le 206.79$ | $0.99$, $0.84$ | $165.9$ | pass |
| R2 | $\chi^2$(H0) $- \chi^2$(H1) $\ge 0$ (expected $\pm24.6$, sd $9.9$) | $0.9935$, $0.0065$ | $+34.7$ | pass |
| R3 | amplitude of the correction within $1 \pm 0.519$ | $0.99$, $0.0085$ | $1.204 \pm 0.201$ | pass |
| R4 | amplitude of H1 within $1 \pm 0.077$ | $0.99$, $0.97$ | $0.958 \pm 0.030$ | pass |

$\chi^2$(H0) $= 200.6$ (inside the limit too: R1 has no power, as registered). Without the lag term: $192.8$ and $157.4$, amplitude $1.22$. By curve (54 cells each): 17a $54.0 \to 41.6$, amplitude $1.06 \pm 0.30$; 19a $95.2 \to 78.0$, $1.66 \pm 0.37$; 37b $51.4 \to 46.3$, $0.91 \pm 0.40$.

Cells at the largest cut ($T = 1000$, $\delta = 0.1$; measured, H0, H1; sd $0.0003$ to $0.0005$):

| window | $s$ (17a) | 17a: $q$ | H0 | H1 | 19a: $q$ | H0 | H1 | 37b: $q$ | H0 | H1 |
|---|---|---|---|---|---|---|---|---|---|---|
| W1 | $+1.59$ | $-0.00333$ | $-0.00351$ | $-0.00363$ | $-0.00371$ | $-0.00358$ | $-0.00367$ | $-0.00381$ | $-0.00404$ | $-0.00397$ |
| W2 | $+1.02$ | $-0.00203$ | $-0.00274$ | $-0.00263$ | $-0.00191$ | $-0.00281$ | $-0.00269$ | $-0.00286$ | $-0.00327$ | $-0.00316$ |
| W3 | $+0.44$ | $-0.00161$ | $-0.00197$ | $-0.00189$ | $-0.00236$ | $-0.00204$ | $-0.00183$ | $-0.00285$ | $-0.00250$ | $-0.00251$ |
| W4 | $-0.13$ | $-0.00068$ | $-0.00122$ | $-0.00072$ | $-0.00033$ | $-0.00128$ | $-0.00095$ | $-0.00140$ | $-0.00173$ | $-0.00181$ |
| W5 | $-0.71$ | $+0.00012$ | $-0.00069$ | $-0.00031$ | $-0.00078$ | $-0.00072$ | $-0.00034$ | $-0.00020$ | $-0.00102$ | $-0.00052$ |
| W6 | $-1.28$ | $-0.00018$ | $-0.00039$ | $+0.00001$ | $+0.00089$ | $-0.00041$ | $-0.00003$ | $-0.00094$ | $-0.00057$ | $-0.00024$ |

($s$ of 19a is $0.06$ higher, of 37b $0.39$ higher.)

## 6. Post hoc (not registered)

- **Mirrored comb (control).** $Z$ replaced by $\bar Z$ (masses at $u_H + \ln q$ in place of $u_H - \ln q$): fresh cells $\chi^2 = 169.5$ (H1: $165.9$), amplitude $1.12 \pm 0.20$; known cells $102.2$ (H1: $99.0$), $0.74 \pm 0.18$. The data confirm the size and the envelope of the correction (the lowering around the corner and the cancellation of $e^s$ after it), which both orientations share, and do not resolve on which side of the corner the individual masses sit: half-decade windows and the average over $g$ smooth the comb.
- **By cut** (marginal, 54 cells each): 250: $59.2 \to 50.9$, amplitude $1.21 \pm 0.41$; 500: $70.3 \to 52.6$, $1.36 \pm 0.31$; 1000: $93.7 \to 65.8$, $1.38 \pm 0.25$. Without the cut 250 (108 cells): $147.1 \to 114.0$, $1.26 \pm 0.21$.
- **Pooled amplitude** over round 225's cells (known) and the fresh cells: $0.975 \pm 0.134$.
- **Measured corner function on the fresh tails** ($\delta = 0.1$, 54 cells; cuts nested, errors a guide):

| $s$ | cells | measured | $D_0$ | derived | se |
|---|---|---|---|---|---|
| $[1.0, 2.1)$ | 6 | $2.31$ | $2.52$ | $2.49$ | $0.11$ |
| $[0.5, 1.0)$ | 6 | $1.89$ | $1.85$ | $1.81$ | $0.14$ |
| $[0.0, 0.5)$ | 8 | $1.27$ | $1.32$ | $1.23$ | $0.13$ |
| $[-0.5, 0.0)$ | 9 | $0.37$ | $0.80$ | $0.50$ | $0.14$ |
| $[-1.0, -0.5)$ | 8 | $0.14$ | $0.46$ | $0.16$ | $0.15$ |
| $[-1.5, -1.0)$ | 7 | $-0.06$ | $0.28$ | $0.03$ | $0.16$ |
| $[-2.2, -1.5)$ | 7 | $-0.14$ | $0.16$ | $-0.01$ | $0.18$ |
| $[-3.4, -2.2)$ | 3 | $-0.43$ | $0.08$ | $0.00$ | $0.31$ |

After the corner the measured deficit is zero within errors, as derived; the sharp form's $e^s$ is absent.

## 7. Verdict

1. **The derived corner function is confirmed at the registered level**: R1–R3 (and R4) pass on 162 blind cells; the sharp corner loses by $34.7$ in $\chi^2$ where $\pm24.6$ was expected; the amplitude of the correction is $1.20 \pm 0.20$ blind, $0.79 \pm 0.18$ on the known cells, $0.98 \pm 0.13$ together.
2. **What is established**: the corner of the form factor of a degree-2 $L$-function is lowered by a curve-dependent amount of order $0.3$ to $0.5$ in $D$ around $s = 0$, and after the corner the omitted zeros carry their full mass ($D \approx 0$ for $s < -0.5$ instead of $e^s$). The size is given without a free constant by $Z_{\rm reg}$.
3. **What is not established**: the arithmetic comb itself. The mirrored control fits within $3.6$ of H1 on the fresh cells; the positions $u_H - \ln q$ and the step $M_f/4$ at the corner are untested. The curve dependence is weakly supported only (amplitudes $1.06$, $1.66$, $0.91$ per curve, each within $1.8$ sd of 1).
4. The covariance model is the heuristic one of round 225; 19a has $\chi^2 = 78.0$ on 54 under H1 (one-sided probability $0.02$).

**The statement for degree 2** (status: ramp derived and confirmed in round 225; corner derived from the ratios recipe, envelope confirmed blind, comb open). For the zeros above $T$ of $L(s, f)$, conductor $N$:

$$\operatorname{mean}X_T^2 = V_\delta(T) - \frac2{\pi T}\operatorname{mean}\bigl[y\,D(s(u+\ln y)) + D(s(u))\bigr] + \text{lag},\qquad D = D_0 + D_c + D_p,$$

$D_0 = s+1$ ($s \ge 0$), $e^s$ ($s<0$); $D_c(s) = -\tfrac1{4\pi}\operatorname{Re}\int_0^\infty Z_{\rm reg}(r)e^{-2irs}(\tfrac12+ir)^{-1}dr$; $Z_{\rm reg} = |\zeta(1+ir)|^2\prod_pE_p(ir)|1-p^{-1-ir}|^2(1-\tfrac1p)^{-2} - r^{-2}$; $E_p(z) = \sum_{j\ge-2}c_j(p)^2p^{jz}$.

## 8. Registration slips

1. The check script's first tolerance on $Z(r)$ (own Euler product to $8\cdot10^4$ against the table to $10^6$) was $0.02(1 + r^{-2})$ and failed at $0.032$ where $|Z| = 11$; the truncation error is relative ($0.26\,\%$ expected, $0.39\,\%$ found), and the tolerance was changed after that run to $0.005(1 + |Z|)$. The other ten checks passed on the first run.
2. $a_p$ of the fresh curves for $p \le 10^6$ were computed (in memory) before the registration, for $Z$ and for the choice of curves; stated in the registration. The blind data are the zeros and $\psi_f$ on the grid.
3. Before the registration: a first run had two fresh curves (17a, 19a; $d = 4.3$); 37b was added for power ($d = 4.96$) on its predicted separation alone. A smoothness check threshold on $Z_{\rm reg}$ near $r = 0$ was loosened from $0.005$ to $0.05$ (37a: $0.016$, the slope of $\operatorname{Im}Z_{\rm reg}$).
4. Primes to $3\cdot10^7$ and not $10^8$, cuts to 1000 (CPU limit); registered.
5. The registration promised no test of the comb's orientation; the mirrored control is post hoc.
6. The lag term is added at blind time from the kept zeros (registered recipe); H0, H1 and all rules have one implementation in r229.py; the check recomputes 27 of 162 values $q$ from own point counting and own zero sums (largest difference $1.4\cdot10^{-17}$), $Z$ at five points, six swap terms (to $1.0\cdot10^{-5}$ on values up to $6.3\cdot10^{-4}$) and the four rules. The covariance and the H0 values are not recomputed independently (they are round 225's functions).
7. CPU: about 16 minutes (fresh phase 557 s: zeros 122, 123, 139 s, prime pass 173 s).

## 9. Open

- The comb: a statistic that resolves $u_H - \ln q$, for example short windows in $u$ on the band of zeros in a narrow range of $g$ (no average over $g$), or the step $M_f/4$ at the corner for 37b ($M_f = 5.97$) against 37a ($0.048$) at the same conductor. Assumption to break: that decade or half-decade windows can see it.
- Step 7: the behaviour of $Z$ at $z = -\tfrac12$ for degree 2 (which $L$-function of $p^{-2-2z}$ controls it) is not derived; the cancellation of $e^s$ is computed and measured.
- The lag term's switching time and the heuristic covariance are those of round 225.
- The swap term rests on the ratios recipe; the diagonal term is proved only for $x < T$ (Rudnick–Sarnak, from memory). Prior art not examined: status "ours, prior art not checked".

## Validation

```
S=<scratch dir holding r220_grid.npz, r225_lam2.npz, r225_const.json, zeros_11a.npy, zeros_37a.npy of round 225>
python3 writeup/code/study/r229.py theory $S          # 37 s, 19 checks; writes r229_predictions.json and $S/r229_ztab.npz
python3 writeup/code/study/r229.py fresh $S           # 9.3 min (PARI zeros 3 x 2 min, a_p to 3e7: 3 min)
python3 writeup/code/study/r229.py blind $S           # 40 s
python3 writeup/code/study/r229_check.py $S           # 30 s, 11 checks, PASS/FAIL
python3 writeup/code/study/r229_posthoc.py $S         # 15 s
```
