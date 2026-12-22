# The far field of the sieve layer: the charge of a prime on a distant window, read at four distances (round 201, 22 Dec 2026)

Registration: [round201.txt](../../../data/study/preregister/round201.txt) (commit 7107c52b, before any computation). Code: [r201.py](../r201.py), check [r201_check.py](../r201_check.py), post-hoc second order [r201_near2.py](../r201_near2.py); results [r201.json](../../../data/study/r201.json), [r201_near2.json](../../../data/study/r201_near2.json).

Status: **R1, R1', R2, R3, R4 pass; R5 fails** (the first-order formula for the near window is 9.3 % off at 10 SE; the second-order terms computed post hoc bring it to 2.8 %, 2.8 SE). One registration slip (section 5): the pair-sum constant of the near-window sum rule was computed with an indexing error before the run; the prediction quoted here is the corrected one, and the primes themselves found the error.

## 0. The claim

Round 199 derived from layer 1 alone (Hardy–Littlewood $k$-point functions with additive far fields) that a prime at $p$ carries a *charge* on a distant window $W = (p+a, p+b]$, $a \to \infty$, $b/a$ fixed:

$$\mathbb E[\psi(W) - |W| \mid p \text{ prime}] = -\tfrac12 \ln\frac{b}{a} + o(1),$$

that a composite $m$ near $p$ carries $+\tfrac12 \ln(b/a)\,\pi_m/(1-\pi_m)$, and that charges add. For the gap $g$ after $p$ this gives $\mathbb E[M \mid g] = \tfrac12 \ln\frac ba\,[-2 + \tfrac{g-1}{\ln p - 1}]$: a slope $\beta(p) = \ln(b/a)/(2(\ln p - 1))$ in $\psi$ per unit gap and a mean $-\tfrac12 \ln(b/a)$. With $W = (1.1p, 1.3p]$ the slope was predicted at $+7.6\cdot10^{-5}$ in correlation units and measured at $-1.5\cdot10^{-5} \pm 4.8\cdot10^{-5}$: unresolved. The charge depends on the window only through $b/a$, while the layer-2 noise $\mathrm{sd}\,M = \sqrt{V(a,b)\,p}$ shrinks with the window: so the same charge was read here in windows of ratio 3 at offsets $a/p = 0.1, 0.01, 0.001, 0.003$, in a ratio-9 window, and in the near window $(p, 1.001p]$ where the next prime sits inside the window and the far-field form does not apply.

## 1. Derivation recap, with labels

* **MS (theorem).** $F_0(L) = \sum_{d \le L} (S(d) - 1) = -\tfrac12 \ln L + C + \text{periodic}(L) + o(1)$ with $S$ the pair singular series. The constant, computed on the exact products to $10^7$: $C = -0.70755$ in four bands $[10^3, 10^4], \ldots, [10^6, 10^7]$ to $8\cdot10^{-4}$; it equals $\tfrac12(1 - \gamma - \ln 2\pi) = -0.707546$, Montgomery–Soundararajan's constant $A$ ([arXiv:math/0003234](https://arxiv.org/abs/math/0003234)). The check script recomputes it to $10^{-3}$. (Fact 2065 quotes the sharp-sum constant as $-\tfrac12(\gamma + \ln 2\pi) = -1.2075$; the exact products say $-0.7075$. The main session should look at that sentence of fact 2065.)
* **HL (conjecture).** $\mathbb E[\Lambda(p + d) \mid p \text{ prime}] = S(d)$; the charge of a prime on $W$ is $F_0(b) - F_0(a) = -\tfrac12 \ln(b/a) + e_W$, where $e_W$ is the edge term left by the periodic part. The primes' residues fix the parities and classes of the integer edges $a(p) = \lfloor p/10\rfloor$, $b(p) = \lfloor 3p/10 \rfloor$ etc.; averaged over the primes of a range with the same residue structure, $e_W = -0.9\cdot10^{-4}, -0.5\cdot10^{-4}, +1.5\cdot10^{-4}, +2.3\cdot10^{-4}$ for W1, W2, W3, W3b (computed, section `farfield`). The multiplication $p \mapsto 3p$ permutes the units mod $10q$ for $3 \nmid q$, which is why the edges' classes cancel.
* **ADD (heuristic).** Charges of a configuration add. Checked in round 199 on the exact triple series at 1–2.5 %; its failure at short range is what the near window measures (section 3.3).
* **Average odds (approximation).** The composites' odds $\pi_m/(1-\pi_m)$ are replaced by $1/(\ln p - 1)$; the exact conditional odds $S_3(0, j, g)/(S_2(g) \ln p)$ differ (even $m$ have none). This is the larger second-order term (section 3.3).
* **Layer 2 (RH, fact 2050).** $V(a,b) = 2\sum_{\gamma > 0} |((1+b)^\rho - (1+a)^\rho)/\rho|^2$ from the 40,000 zeros: $0.13336, 0.05083, 0.00943, 0.02212, 0.02727, 0.00531$ for W1, W2, W3, W3b, W5, N. The measured $\mathrm{Var}\,M/(V p)$: $1.01, 0.98, 1.05, 1.00, 1.01, 1.04$ pooled (W1 first decade $0.79$: the finite-window cross terms of round 199).

Near window $N = (p, p+h]$, $h = \lfloor p/1000 \rfloor$, registered first-order curve:
$$\mathbb E[M_N \mid g] = \lambda - g + [F_0(h) - F_0(g)] + F_0(h-g) - \frac{1}{\lambda - 1}\sum_{j=1}^{g-1}[F_0(h-j) - F_0(g-j)],\qquad \lambda = \ln p,$$
($\lambda - g$: the prime at $p+g$ gives $\ln p - 1$, the $g-1$ composites $-1$ each), leading slope $-1 + (\ln h - \ln g)/(2(\lambda-1)) \approx -0.73$; the registered prediction is the regression slope of this curve over the $g$ histogram of each bin. Sum rule for $N$: $\mathbb E[M_N \mid p] - \mathbb E_u[M_N] = F_0(h)$.

## 2. Data and estimators

All $N = 50{,}182{,}955$ primes in $[10^7, 10^9)$, one sieve to $1.3\cdot10^9$, $\psi$ with prime powers, exact integer window lengths. Bins of $0.1$ in $\log_{10} p$; $\tilde L$ = standardised $g/\ln p$, $\tilde M_W$ = standardised $M_W$ per bin; $r_W = \frac1n \sum \tilde L \tilde M_W$ with the shift-test SE (200 cyclic shifts by multiples of 20,000 primes); $r_{W,\rm pred} = \sum_b (n_b/n)\,\beta(x_b)\,\mathrm{sd}_b(g)/\mathrm{sd}_b(M_W)$. `comb` = $\sum_{W \in \{W1,W2,W3,W3b\}} M_W/s_W^2$, the inverse-variance combination of the four disjoint ratio-3 windows. Natural slopes: per bin $r_b\,\mathrm{sd}(M)/(\mathrm{sd}(g/\ln p)\ln x_b)$, pooled as the $n$-weighted bin mean, SE scaled from the SE of $r$ by the prediction's own conversion (section 5). Sum rule: $D_W = \overline{M_W(p)}^{\,p} - \mathbb E_u[M_W]$, with $\mathbb E_u$ the $1/\ln n$-weighted mean over *all* integers of the bin, computed exactly through the prime powers ($\sum_n \psi(\lfloor cn \rfloor)/\ln n = \sum_q \Lambda(q)\,G(\lceil q/c \rceil)$, $G$ by Euler–Maclaurin with $\mathrm{li}$, checked against direct sums to $1.6\cdot10^{-14}$) and a direct block sum of the lengths; SE from the scatter of the 20 bin values.

## 3. Results

### 3.1 The slope (R1, R1', R3, R4)

Pooled; shift-test SE in brackets; $z_{\rm pred} = (r - r_{\rm pred})/\mathrm{SE}$, $z_0 = r/\mathrm{SE}$. Natural slopes in $\psi$ per unit gap against $\beta = 0.0294$ (pooled; $0.033$ at $10^{7.7}$, $0.029$ at $10^{8.7}$).

| window | offsets $a/p, b/p$ | $r \cdot 10^4$ (SE) | $r_{\rm pred}\cdot10^4$ | $z_{\rm pred}$ | $z_0$ | slope (SE) | pred |
|---|---|---|---|---|---|---|---|
| W1 | 0.1, 0.3 | $-0.13$ ($0.48$) | $0.92$ | $-2.18$ | $-0.27$ | $0.010$ ($0.015$) | $0.029$ |
| W2 | 0.01, 0.03 | $1.19$ ($0.56$) | $1.34$ | $-0.27$ | $2.11$ | $0.025$ ($0.012$) | $0.029$ |
| W3 | 0.001, 0.003 | $4.41$ ($0.89$) | $2.98$ | $1.61$ | $4.95$ | $0.045$ ($0.009$) | $0.029$ |
| W3b | 0.003, 0.009 | $3.04$ ($0.73$) | $1.97$ | $1.46$ | $4.17$ | $0.045$ ($0.011$) | $0.029$ |
| W5 | 0.001, 0.009 | $5.50$ ($0.76$) | $3.57$ | $2.53$ | $7.20$ | $0.090$ ($0.013$) | $0.059$ |
| comb | four ratio-3 | $5.82$ ($0.84$) | $4.47$ | $1.63$ | $6.97$ | | |

Per decade: the 12 values of $z_{\rm pred}$ lie between $-1.93$ and $+2.43$ (W5, first decade). Shift means $< 3\cdot10^{-5}$.

* **R1 pass**: six pooled $|z_{\rm pred}| < 3$ (largest $2.53$, W5; $2.18$ for W1 on the low side), twelve per-decade $|z| < 3.5$.
* **R1' pass**: $r_{\rm comb}/\mathrm{SE} = 6.97$; W3 alone $4.95$, W3b $4.17$, W5 $7.20$. The far-field charge of the sieve layer on the macroscopic error exists; the boundary term of round 199 is confirmed in sign and order of magnitude.
* **R3 pass**: the four ratio-3 natural slopes $0.010, 0.025, 0.045, 0.045$ (SE $0.015, 0.012, 0.009, 0.011$) give $\chi^2 = 5.5$ on 3 dof; common value $0.0364 \pm 0.0056$ against $\beta = 0.0294$ ($1.3$ SE above). Reading: the measured slopes grow toward the near side (W1 $0.3\beta$, W2 $0.9\beta$, W3 and W3b $1.5\beta$, each at 1–2 SE); the homogeneity test does not separate "one charge at all distances" from "a charge that fades beyond $a/p = 0.01$". W5 (ratio 9) measures $0.090 \pm 0.013$ against $2\beta = 0.059$: the $\ln(b/a)$ scaling holds within $2.5$ SE.
* **R4 pass**: 20 random relabellings of $g$ within bins per window: $\max |r| = 3.4\cdot10^{-4} < 3/\sqrt n = 4.2\cdot10^{-4}$, means within $3.5/\sqrt{20 n}$.

The SE of $r$ came out at $0.5$–$0.65/\sqrt n$ for the narrow windows ($0.34/\sqrt n$ for W1, as in round 199): the rigidity gain shrinks with the correlation length of $M$, as registered.

### 3.2 The sum rule (R2)

$D_W$ pooled (SE from the bin scatter), prediction $-\tfrac12 \ln(b/a) + e_W$:

| window | $D_W$ (SE) | pred | $z_{\rm pred}$ | $z_0$ |
|---|---|---|---|---|
| W1 | $-0.15$ ($0.48$) | $-0.549$ | $0.82$ | $-0.3$ |
| W2 | $-0.37$ ($0.21$) | $-0.549$ | $0.89$ | $-1.8$ |
| W3 | $-0.67$ ($0.13$) | $-0.549$ | $-0.90$ | $-5.2$ |
| W3b | $-0.66$ ($0.10$) | $-0.549$ | $-1.14$ | $-6.7$ |
| W5 | $-1.33$ ($0.12$) | $-1.098$ | $-1.89$ | $-10.9$ |
| four ratio-3 combined | $-0.615$ ($0.073$) | $-0.549$ | $-0.91$ | $-8.4$ |
| N | $-7.02$ ($0.16$) | $-7.12$ | $0.61$ | $-45$ |

**R2 pass** (7 readings within 3 SE; the combination $8.4$ SE below zero and $0.9$ SE from $-\tfrac12\ln 3$; per decade the largest is W1's first decade at $2.9$ SE with the lower-bound SE registered for W1). The prime-sampled mean of the macroscopic error, with the layer-2 drift removed by the exact uniform mean, is the one-prime charge $-\tfrac12 \ln 3$ at $a/p = 0.001$–$0.01$; at $a/p = 0.1$ the noise ($0.5$) is as large as the charge. For the near window the sum rule is the Montgomery–Soundararajan sum itself: $-7.02 \pm 0.16$ against $F_0(h)$ averaged over the primes, $-7.12$, i.e. the primes to $10^9$ fix the constant of $\sum_{d \le h}(S(d) - 1)$ to $\pm 0.16$ at $h = 10^4$–$10^6$ (section 5 on how this reading corrected the pipeline).

### 3.3 The near window (R5: fail at first order; second order post hoc)

Measured detrended slope $b_N = -0.659 \pm 0.007$ ($-0.688 \pm 0.010$ and $-0.656 \pm 0.008$ per decade) against the registered first-order $-0.727$: $9.3\,\%$ short, $10$ SE; in correlation units the same, $r_N/r_{N,\rm pred} - 1 = -9.3\,\%$. **R5 fails** at the registered 5 %.

Post hoc ([r201_near2.py](../r201_near2.py), exact singular series, not registered): replacing (a) the two primes' additive fields by the exact triple series $S_3(0,g,n)/S_2(g) - 1$ on $(g, h]$ (exact to $n = 10^5$, additive tail beyond) moves the pooled prediction from $-0.727$ to $-0.721$; replacing (b) the average odds $1/(\lambda-1)$ by the exact conditional odds $\pi_j = S_3(0,j,g)/(S_2(g)\lambda)$ of each composite in the gap moves it to $-0.684$; both together: $-0.678$. The remaining gap to the measurement is $0.019 \pm 0.007$ ($2.8\,\%$, $2.8$ SE). So the additive calculus is right at the overlap scale to first order in the structure and the 9 % was mostly the odds approximation: half the composites in a gap are even and carry no charge, and the odd ones carry about twice the average. What is left ($2.8$ SE) is of the size of the next order (composite–composite and composite–second-prime correlations inside the gap), not computed.

### 3.4 Independent check

[r201_check.py](../r201_check.py), all 53 readings pass: own sieve to $1.56\cdot10^8$; for the first $10^6$ primes above $10^8$ the gaps are exact and every $M_W$ agrees with the dump to $5\cdot10^{-4}$ (float32 storage); $N = \pi(10^9) - \pi(10^7)$; the uniform reference on $[10^8, 1.02\cdot10^8)$ by a direct sum over every integer (with $\psi$ tabulated) equals the prime-power formula to $10^{-5}$ for all five windows; the pooled $r_W$, $r_{W,\rm pred}$ and bin-mean slopes recomputed from the dump with its own binning to $10^{-8}$; $C$, $F_0$, the near-window slope prediction and the $N$ sum-rule predictions recomputed from an own $S(d)$ to $10^6$ (to $7\cdot10^{-3}$ for the $N$ sum rule from a different subsample of primes).

## 4. Where the far field ends

The charge is seen at $a/p = 0.001$ and $0.003$ at $4$–$5$ SE each, with a slope $1.5 \pm 0.35$ times the first-order value; at $0.01$ it is $0.9 \pm 0.4$ times; at $0.1$ it is $0.3 \pm 0.5$ times (and the sum rule at $0.1$ is $-0.15 \pm 0.48$). Nothing here contradicts one charge $-\tfrac12\ln(b/a)$ at every distance ($\chi^2 = 5.5/3$), and nothing excludes a cut-off between $a/p = 0.01$ and $0.1$. What is established: the sieve layer's far field reaches at least to distances $10^{-3}$–$10^{-2}$ of $p$ ($10^5$–$10^7$ integers, $10^4$–$10^6$ gaps away), far beyond the local scale of every statistic of rounds 1–195, and it is a term of the macroscopic error that the zeros do not contain (it is conditional on the configuration at $p$; layer 2 is the same for all $p$). Its size is $\ln 3/2 = 0.55$ in $\psi$, against a layer-2 standard deviation of $700$–$8{,}500$: $10^{-4}$ of the error, visible only because $5\cdot10^7$ primes are averaged. Round 199's result ($-1.5\cdot10^{-5} \pm 4.8\cdot10^{-5}$ at $a/p = 0.1$) is reproduced here (W1: $-1.3\cdot10^{-5} \pm 4.8\cdot10^{-5}$, the same data) and remains $2.2$ SE below the first-order value: W1 is the one window where the reading leans toward "no charge", and the one where the test has the least power.

To decide between "one charge everywhere" and "cut-off near $a/p \sim 0.05$": the SE at W1 would need a factor 3, i.e. $10^{10}$–$10^{11}$ primes, or a smoothed window (round 199, section 4.3: the sharp edges cost nothing here because they average over $p$, so the gain must come from more primes). A cheaper route is the slope's *dependence on* $a$ at fixed $b/a$ inside $[0.001, 0.01]$ with three or four windows and $10^9$ primes, which the present pipeline does in one pass.

## 5. Changes after registration, and slips

1. **Indexing error in the pair sum (slip, found by the data).** The farfield stage built $F_0 = \mathrm{cumsum}(S - 1)$ with $S(0) = 0$, so every $F_0(L)$ carried an extra $-1$ from $d = 0$. Before the run this gave $C = -1.7075$ and a near-window sum-rule prediction of $-8.12$; the measurement came out at $-7.02 \pm 0.16$ ($7$ SE), the deviation was a constant $+1.1$ across $h = 10^4$–$10^6$, and the Lambert-series fact 2068 ($\sum S(n)e^{-n/\lambda} = \lambda - \tfrac12 \ln 2\pi\lambda$) gave $C = \tfrac12(1 - \gamma - \ln 2\pi) = -0.7075$ for the sharp sum, which located the bug. The edge terms $e_W$ (differences of $F_0$) and the near-window slope prediction (the shift cancels: $2 - 1 - (g-1)/(\lambda-1) + (g-1)/(\lambda-1) = 1$, constant in $g$) were unaffected; the near-window sum rule prediction was corrected after the run (stage `post`), and R2 for $N$ was then evaluated. This is a post-registration correction of the prediction's numerical value, not of its formula; the main session should treat the $N$ row of R2 as "pass after correction".
2. **Natural-slope estimator.** The registration named the per-bin slope $\mathrm{Cov}(g, M)/\mathrm{Var}\,g$. With the raw gap this slope carries the within-bin trend of $g$ (round 199, section 6) and is useless (W1 pooled $-0.40 \pm 0.015$ nominal); the first conversion coded ($r \times$ mean of $\mathrm{sd}\,M/\mathrm{sd}\,g$) mixes a pooled $r$ with a bin-dependent factor and is biased. The slopes reported use the detrended gap per bin, $r_b\,\mathrm{sd}_b(M)/(\mathrm{sd}_b(g/\ln p)\ln x_b)$, $n$-weighted, with the SE scaled from the shift-test SE of $r$ by $b_{\rm pred}/r_{\rm pred}$. R3 and R5 use these. The correlation $r$ (primary, registered) is untouched.
3. The summary statistics (sum rule, R3, R5, variance reading) were moved into a `post` stage that recomputes them from the stored bins and results, so that items 1–2 did not require a rerun of the 14-minute stats pass.
4. [r201_near2.py](../r201_near2.py) (section 3.3) is post hoc.
5. The independent check's sieve bound was raised from $1.33\cdot10^8$ to $1.56\cdot10^8$ ($10^6$ primes above $10^8$ span $1.85\cdot10^7$ integers, not $1.85\cdot10^6$: an arithmetic slip in the check, no effect on results).

## 6. Lesson

A sum rule with an exactly computable reference (here the uniform mean through the prime powers) is worth more than a correlation: it caught an off-by-one in the theory side that no correlation could see, because the correlation is blind to constants. And the narrow-window trick works as computed: the same charge, a noise $3.8$ times smaller, and a $7$ SE detection where round 199 had $0.3$ SE. The next time a boundary term of layer 1 is to be read against layer 2, shrink the window to the smallest offset the derivation allows before adding primes.

*What the main session must check.* R1–R4 pass and R5 fails as stated; the slip of section 5.1 and that the $N$ sum rule is quoted as corrected post hoc; fact 2065's wording of the sharp-sum constant ($-1.2075$ there, $-0.7075$ here and in the primes); the natural-slope SE scaling of 5.2 is a convention, the registered $z$ are those of $r$; the "fading toward $a/p = 0.1$" is a reading at 1–2 SE per window, not a result.
