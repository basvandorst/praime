# The four-point residual read in additive characters (22 December 2026)

Question: can the connected residual $\varphi_0$ ($0.027$ at $q = 3$, odd $n$; $0.012$ at $q = 5$ after the character term) be located in the Fourier spectrum of the irreducibles and derived from it? Code: [`fourier4.py`](fourier4.py) (own irreducible sieve, $n$-dimensional FFT over $\mathbb{Z}_q^n$, singular series, Berlekamp–Massey conductors; bookkeeping against `fqr.c`'s rows). Tables: `f4_q_n.txt` for $(3,7), (3,9), (3,11), (5,5), (5,6), (5,7)$; rows for $(3,11)$ and $(5,7)$ regenerated with `fqr` (`rows_3_11.txt`, `rows_5_7.txt`).

## 1. Setting and two exact identities (proved, checked to the last digit)

$X$ = indicator of the monic irreducibles of degree $n$ on $V = \mathbb{F}_q^n$ (lower coefficients), $N = q^n$, $I = |X|$. Additive characters $\psi_b(u) = e(\sum b_k u_k/q)$, $F(\psi) = \sum_u X(u)\psi(u)$, $P = |F|^2$, so $P = \widehat{A}$ for the pair count $A(g)$, and $\sum_\psi P = NI$. Parallelogram count summed over the fourth point: $\sum_{g_2} \#\{u : u, u+g, u+g_2, u+g+g_2 \text{ irr}\} = A(g)^2$ **exactly**, hence `fqr.c`'s non-degenerate count is $\mathrm{nd} = \sum_g A(g)^2 - (2I^2 - I) - 2T_3 = \tfrac1N\sum_\psi P^2 - (2I^2 - I) - 2T_3$, with $T_3$ the three-term progressions. So the four-point statistic is a functional of the **pair** data $A$ plus the 3-AP count: a fourth moment of $F$.

**Conductor.** $\psi_b$ factors through $u \bmod m$ ($\deg m = d$) iff $\sum_k m_k b_{j+k} = 0$ for $j < n - d$: the minimal $d$ is the linear complexity of $(b_0, \dots, b_{n-1})$ (Berlekamp–Massey); class sizes $(q-1)q^{\min(2d-1,\,2n-2d)}$ (checked).

**Bookkeeping.** With $A = bS + E$ on $g \ne 0$ ($b = I^2/N$), `lin` split into the own-pair part $\mathrm{lin}_g = 2\,hl(g)\,\varepsilon(g)$ and the other four pairs $\mathrm{lin}_{o}$:
$$\rho = \sum_{g\ne0} E^2 \;+\; \underbrace{[2\sum bSE - \mathrm{lin}_g]}_{\text{cross}} \;-\; \mathrm{lin}_{o} \;-\; D, \qquad D := (I^2 - I) + 2T_3 - \Big(\sum_{g\ne0} b^2S^2 - \mathrm{HL4}\Big),$$
reproducing `fqr.c`'s $\sum\rho$ at every point ($-2193.584$ vs $-2193.582$ at $(3,7)$). $D$ is the exact degenerate-column term: the true pair and 3-AP counts against what the HL4 sum leaves out of $\sum b^2S^2$.

**Lemma (proved).** For every prime $P$ the average over $g_2 \bmod P$ of the local factor of $S_4(\{0,g,g_2,g+g_2\})$ equals the local factor of $S_2(g)^2$: for $P \nmid g$, $\tfrac{1}{|P|}\big[(1-\tfrac2{|P|}) + 2(1-\tfrac3{|P|}) + (|P|-3)(1-\tfrac4{|P|})\big] = (1-\tfrac2{|P|})^2$; for $P \mid g$, $\tfrac1{|P|}(1-\tfrac1{|P|}) + (1-\tfrac1{|P|})(1-\tfrac2{|P|}) = (1-\tfrac1{|P|})^2$. So at leading order Hardy–Littlewood predicts $\sum_{g_2}\mathrm{HL4}(g,g_2) = b^2S(g)^2$, i.e. **zero variance of the pair counts**; the whole statistic lives in the secondary terms (relative $1/N$), and $D$, $\mathrm{lin}_o$ and $\sum E^2$ are all of that order. The four-point residual is therefore a Montgomery–Soundararajan-type variance comparison, not a four-point correlation in the usual sense.

## 2. The table (computed; Poisson units $\sum_{g\ne0} bS$)

| $(q,n)$ | $\sum E^2$ | cross | $-\mathrm{lin}_o$ | $-D$ | $\varphi = -\rho$ | top classes of $\sum E^2$ (lin. complexity: share) |
|---|---|---|---|---|---|---|
| (3,7) | $+0.148$ | $+0.001$ | $-0.146$ | $-0.026$ | $0.0226$ | 3: 0.043, 4: 0.097, 5: 0.007 |
| (3,9) | $+0.196$ | $+0.000$ | $-0.089$ | $-0.136$ | $0.0285$ | 4: 0.059, 5: 0.107, 6: 0.009 |
| (3,11) | $+0.239$ | $+0.000$ | $-0.058$ | $-0.206$ | $0.0254$ | 5: 0.066, 6: 0.122, 7: 0.009 |
| (5,5) | $+0.137$ | $+0.001$ | $-0.225$ | $+0.050$ | $0.0362$ | 2: 0.044, 3: 0.092 |
| (5,6) | $+0.265$ | $+0.000$ | $-0.170$ | $-0.075$ | $-0.0205$ | 1: 0.040, 3: 0.166, 4: 0.020 |
| (5,7) | $+0.232$ | $+0.000$ | $-0.111$ | $-0.130$ | $0.0091$ | 3: 0.072, 4: 0.138 |

($D = -\text{tail} + 2\Delta T_3$ in the script's print-out; $T_3/T_{3,\mathrm{HL}}$: $1.074, 1.014, 1.007$ at $q = 3$, $0.870, 0.871, 0.871$ at $q = 5$; **the $q = 5$ ratios are wrong**: the 3-AP tail in `fourier4.py` overflows by rounding (REFEREE_22DEC.md finding 1), the true $T_3/T_{3,\mathrm{HL}}$ at $q = 5$ is $1.0002, 0.9996, 1.0002$ by brute force; the $q = 3$ ratios are right to $10^{-3}$.)

Readings:

- $\sum E^2$ is the empirical variance of the pair counts, a Fano factor $\approx 0.022\,n$ at $q = 3$ and $\approx 0.035\,n$ at $q = 5$ (grows like $n$, the function-field $\log(x/h)$ of Montgomery–Soundararajan). It sits at linear complexity $\lfloor n/2 \rfloor \dots \lceil n/2\rceil + 1$: the minor arcs, 97–99 % of it.
- $\mathrm{lin}_o$ and $D$ are major-arc objects: $|\widehat{\mathrm{lin}_o}|^2$ has 74–96 % of its weight at linear complexity $\le 3$ (`share` lines in `f4_*.txt`), and $D$ is singular-series bookkeeping plus the 3-AP count.
- The two sides cancel to within $\varphi$ at every point, but the split between $\mathrm{lin}_o$ and $D$ moves with $n$ (at $q = 3$: $-0.146/-0.026$, $-0.089/-0.136$, $-0.058/-0.206$) while their sum tracks $\sum E^2$. No linear-complexity class "carries" $\varphi_0$: the residual is the mismatch between a minor-arc fourth moment of $F$ and major-arc first-moment sums.

**Spectral fourth moment (computed).** On the dominant class, $\langle P^2\rangle/\langle P\rangle^2 = 1.92, 1.91, 1.96$ at $(3,7),(3,9),(3,11)$ and $1.78, 1.92, 1.98$ at $(5,5),(5,6),(5,7)$, against $2$ for a complex Gaussian $F$; the fluctuation part $\langle (P-P_0)^2\rangle/\langle P\rangle^2 = 0.86, 0.88, 0.93$ ($q=3$) and $0.75, 0.84, 0.97$ ($q=5$) against $1$. The mean power is predicted by Hardy–Littlewood at every class to $\le 1$ % ($\sum P_0 / \sum P$ per class), including the minor arcs: the singular series encodes the mean spectrum; the deficit is in the fourth moment, and it shrinks towards Gaussian with $n$.

## 3. What a derivation needs (heuristic)

Each term is a finite, exactly defined sum: (i) $\sum E^2 = \tfrac1N\sum_\psi (P - P_0)^2$, a fourth moment of Gauss-sum-weighted character sums $\pi_n(\chi)$, i.e. of the zeros of the $L(u,\chi)$ of conductor degree $\approx n/2$ at fixed $q$ (Katz–Sarnak gives the $q \to \infty$ limit; Rains' theorem makes the $n$-th powers of the eigenangles i.i.d. for $n \ge$ number of zeros, so the limit fourth moment is $2M^2 - M$, a $-1/M$ correction, which would fall like $1/n$, not flat; the measured defect is flat to within errors, so the fixed-$q$ term is the object); (ii) $D$ and $\mathrm{lin}_o$: the secondary terms of $\sum_{g_2 \in V} S_4(g,g_2)$ and of $\sum_{g_2} S_4(g,g_2)\varepsilon(g_2)$ (Ramanujan-sum expansions over moduli, the same calculus that gives the sum rule $q^n - n - q/(q-1)$), plus the 3-AP excess/deficit $T_3 - T_{3,\mathrm{HL}}$ ($+7$ % to $+0.7$ % at $q=3$, $-13$ % at $q = 5$, itself a character-sum quantity). The earlier guess "a fourth moment of zeros at one conductor with a Katz–Sarnak value $c/q$" is **refuted** as a complete description: the fourth moment is spread over three classes and is compared with major-arc sums of the same order.

## Verdict

- Exact: the shifted four-point statistic is $\tfrac1N\sum_\psi |F|^4$ minus pair and 3-AP terms (**proved**); HL's own $g_2$-average returns $S_2^2$ prime by prime (**proved**), so the residual is a secondary-term variance comparison.
- The fluctuation power sits at linear complexity $n/2 \pm 1$, grows like $n$, and is 7–14 % sub-Gaussian in its fourth moment at the dominant class (**computed**); the superposition and bookkeeping terms are major-arc sums of the same size, so no conductor class carries $\varphi_0$ (**computed**).
- A formula for $\varphi_0(q)$ needs the fixed-$q$ fourth moment of the character sums and the secondary terms of two singular-series sums in closed form; neither is done here (**open**).
