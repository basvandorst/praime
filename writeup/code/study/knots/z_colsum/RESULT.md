# The self-dual map as a column-sum functional: exact identity, registered test, and a scale-free column profile

Scratch of the fork (no git). Files: `colsum.py` (column sums of one cell), `analyze.py` (reproduction of $f$, histogram, profiles), `predict.py` (profile-transfer prediction), `PREDICTION.txt` (registered 16:11:43 UTC, before any Legendre symbol of the test cells), logs `analyze_train_M21161.log`, `predict.log`, `analyze_test_M21161.log`, `analyze_test_M42322.log`, `pooled_profile.log`.

## 1. Exact identity (proved, elementary)

Cell $C$ of primes $p \equiv 1 \pmod 4$, $N = \#C$; odd squarefree $k$, window $w(k) = \Phi_4(k/M)$, $\mathrm{Den} = \sum_k w(k)$. Column sum $S_k = \sum_{p \in C}(k/p)$ and $P_k = \#\{p \in C : p \nmid k\}$. Since $(p/k) = (k/p)$ for $p \equiv 1 \pmod 4$,
$$\sum_{p \ne p' \in C}(pp'/k) = S_k^2 - P_k \qquad\text{exactly, for every } k.$$
So the 9cc pair term is $A = \frac{1}{\mathrm{Den}}\sum_k w(k)\,(S_k^2 - P_k)$ and the map value is
$$f(C) = \frac{A - \mathrm{kern}(C)}{W^2}, \qquad W^2 = \sum_{p \ne p'}(pp')^{-1/2},\quad \mathrm{kern} = -\sum_{p \ne p'}(pp')^{-1/2}K_s(\sqrt{pp'}/M).$$
Hence $f(C) - 1 = (A - \mathrm{kern} - W^2)/W^2$ with the three reference points: **random columns** ($E[S_k^2] = P_k$) give $A = 0$, $f = -\mathrm{kern}/W^2 = +0.9999$; the **kernel law** gives $f = 0$, i.e. a window-weighted column *deficit* $\bar V = -W^2\,\mathrm{Den}/\sum_k w P_k \approx -0.029$ (a 2.9 % variance deficit per column); the measured $f = 1.76$ is a column *excess* of $+0.022$ (2.2 %). The whole self-dual map is a few-percent effect in the variance of the Legendre columns. Reproduction: `analyze.py` on the training cell $[0.4, 0.7)M$, $M = 21161$: $A = +7.4248$, $\mathrm{kern} = -9.7567$, $f = +1.7609 \pm 0.3366$, identical to `map2d_P64000_M21161.log`.

Theorem 7Z in this language (proved there, used here as reading): with the FE-odd weight $w_{7Z}(k/\sqrt N)$ instead of $\Phi_4(k/M)$, the per-pair sum over squarefree $k$ is exactly $0$ for $N = pp'$ (both $h > 1$ terms are negligible for $p, p' > 10^3$); so with that weight $A \equiv 0$ for every cell and the column functional vanishes identically: the self-dual map with $\Phi_4$ is the *window difference* $\Phi_4(k/M) - c\,w_{7Z}(k/\sqrt{pp'})$ paired with the columns, i.e. it measures how the column variance deviates from random **as a function of the modulus-to-prime ratio**. That motivated the hypothesis of section 3.

Also exact: in Mellin form, $\sqrt N\,G(N) = \frac{1}{2\pi}\int \tilde\Phi(\tfrac12 + it)\,M^{1/2 + it}N^{1/2 - it}\,\frac{L(\tfrac12 + it, \chi_N)}{L(1 + 2it, \chi_N^2)}\,dt$, so $f$ is a (weighted) **first moment of $L(\tfrac12 + it, \chi_{pp'})$ over the two-prime family**; its square (diagonal) part is the kernel law and its non-square part is the column functional at moduli $n \lesssim \sqrt{pp'}$ (the dual side: 9ff's ladder). Not pursued further here.

## 2. Column statistics (computed)

Training cell $[0.4, 0.7)M$, $M = 21161$, $N = 334$, $64323$ moduli up to $7.5M$. Column $z$-scores $z_k = S_k/\sqrt{P_k}$: mean $-0.019$, variance $0.997$, $P(|z| > 2) = 0.042$ (normal $0.0455$), $P(|z| > 3) = 0.0022$ (normal $0.0027$); histogram within $\pm 0.04$ of the normal density per half-unit bin (the kurtosis $4.7$ is the handful of tiny moduli $k < 0.02\,x_c$ with $S_k \approx N$). **The Legendre columns at the self-dual point are Gaussian with variance within 0.3 % of random; the map lives in the window-weighted 2–5 % deviations.**

Where $A$ comes from (training cell, windowed contribution to $f$ in kernel units by $k/M$): $k < M$: $-0.14$ in total; $[1.2, 1.5)$: $+0.37$; $[1.5, 2)$: $+0.09$; $[2, 2.5)$: $+0.10$; $[2.5, 3)$: $+0.22$; $[3, 4)$: $+0.17$; above $4$: $-0.01$. So the measured $+0.76$ of column excess sits at moduli $1.2$–$4$ times $M$, i.e. $2$–$7$ times the primes, **not** at $k \approx \sqrt{pp'}$.

## 3. Registered test (PREDICTION.txt, 16:11:43 UTC) and outcome

Hypothesis H (heuristic): the column variance ratio $V(r) = E_k[S_k^2 - P_k]/E_k[P_k]$ depends only on $r = k/x_c$, $x_c = \sqrt{ab}\,M$ the geometric centre of the cell (not on the cell's position relative to the window, not on $M$). Profile measured on the training cell; predictions by convolving it with the window of the test cell, with the exact kernel law:

| clause | cell | predicted $f$ | measured $f$ (`analyze.py` = `map2d` rows) | verdict |
|---|---|---|---|---|
| P1 | $[0.7, 1.0)^2$, $M = 21161$ | $+1.07 \pm 0.68$ | $-0.28 \pm 0.53$ | pass (1.6 s.e. of the combined error), low power |
| P2 | $[0.7, 1.0)^2$, $M = 42322$ | $+1.07 \pm 0.73$ | $+0.39 \pm 0.41$ | pass (0.8 s.e.), low power |
| control | $[0.4, 0.7)^2$, $M = 42322$ | $+1.83 \pm 0.35$ | $+1.66$ (9cc, known) | consistent |
| M1 | $k < M$ contributes $< 0.15$ to $A/W^2$ | | $+0.149$ | pass, at the edge |
| M2 | all $\lvert V\rvert \le 0.25$ for $k > 0.3M$ | | max $0.174$ | pass |

Honest reading: the $f$-level predictions pass but have no power (they could not separate $f = 0$, $1$, $1.07$, and the measured values are nearer $0$ than $1.07$); the mechanism clauses pass. The registered prediction was weak because the profile convolution cancels large terms ($-0.8 + 0.8$ from adjacent $r$-bins) and the training profile has $\pm 0.03$ noise per bin.

**Post hoc (unregistered, strong): the profile itself is universal in $r$ and not in $k/M$.** Three cells compared bin by bin (`pooled_profile.log`, 24 log-bins in $r \in [0.02, 9]$): $\chi^2 = 34.9$ (train vs test, $M = 21161$), $38.9$ (train vs test, $M = 42322$), $19.9$ (test vs test, two $M$) for 24 dof. The same comparison in $k/M$ bins (16 dof): $157$ and $188$ for the two different cells, $12$ for the same cell at two $M$. **The column variance profile is a function of modulus over prime size, $k/p$, and the 9cc map is this one profile convolved with the window at the cell's position.** Pooled profile $V(r)$ (s.e. $0.007$–$0.07$):

| $r = k/x_c$ | $V$ | reading |
|---|---|---|
| $0.02$–$0.03$ | $-0.38, -0.47$ | orthogonality side: columns suppressed toward $-1$ as $r \to 0$ (PNT in progressions) |
| $0.03$–$0.15$ | $-0.27 \to -0.11$ | rising |
| $0.15$–$0.42$ | $0.02, -0.10, -0.02, +0.04$ | about random |
| $0.42$–$0.55$ | $+0.093 \pm 0.027$ | excess ($3.4$ s.e.) |
| $0.55$–$0.91$ | $-0.01, -0.01$ | random |
| $0.91$–$1.17$ | $+0.066 \pm 0.019$ | excess ($3.5$ s.e.) |
| $1.17$–$1.95$ | $-0.113 \pm 0.013,\ -0.103 \pm 0.012$ | **deficit ($9$ s.e.), moduli $1.2$–$2$ times the primes** |
| $1.95$–$3.25$ | $+0.009, +0.023$ | random to slight excess |
| $3.25$–$4.19$ | $-0.020 \pm 0.009$ | slight deficit |
| $4.19$–$6.98$ | $+0.053 \pm 0.008,\ +0.044 \pm 0.007$ | **excess ($6$ s.e.), moduli $4$–$7$ times the primes** |
| $6.98$–$9$ | $-0.022 \pm 0.006$ | toward the kernel plateau |

This explains the diagonal oscillation of the 9cc map: a cell at $x_c/M = 0.53$ puts the window's weight ($k/M \in [1.2, 4]$) on $r \in [2.3, 7.5]$ (excess) and reads $f = 1.76$; a cell at $x_c/M = 0.84$ puts it on $r \in [1.4, 4.8]$, mostly the deficit, and reads $f \approx 0.1$.

## 4. Theory (sketch, heuristic, not derived)

$V(r)$ is the variance of $\sum_{p \in C}\chi_k(p)$ over the quadratic family at conductor $k \approx r\,x_c$, a prime sum over a short range $[0.4, 0.7)$ (or $[0.7, 1.0)$) in units of $M$, i.e. of logarithmic length $0.56$ (resp. $0.36$); by the explicit formula it is the family average of $\lvert\sum_\gamma (x_2^{i\gamma} - x_1^{i\gamma})/(\tfrac12 + i\gamma)\rvert^2$ over the zeros of $L(s, \chi_k)$ up to height $\approx 2\pi/\log(x_2/x_1) \approx 11$–$17$, i.e. the first $10$–$30$ zeros at $k \sim 10^4$–$10^5$. $r \to 0$ is the orthogonality regime (primes far above the conductor, the HMS $u < 1$ law, $V \to -1$); $r \to \infty$ is the kernel regime (the square duals, $V \to$ the kernel's per-column deficit $\approx -0.03$ smeared); the structure at $r \in [0.4, 7]$ (two excess bands and one deficit band) is the self-dual regime and is what 9dd located in the cross-height covariances of the first zeros. A USp prediction for $V(r)$ would need the two-level density of the family at supports up to $2\log(r x_c)/\log k$, beyond the proved range; it is the natural next derivation (the $\mathbb F_q[t]$ twin is the profile along $d - n$ of 9ee, where the orthogonality floor, the bump at $d = n, n+1$ and the plateau $-1$ are theorems).

## Labels

Section 1 proved (algebra) and computed (reproduction). Section 2 computed. Section 3: registered clauses P1, P2 pass at low power; M1, M2 pass; the $r$-universality of the profile is a post hoc finding (three cells, two $M$) and needs its own registration at a fresh cell (e.g. $[0.2, 0.4)^2$ or $[1.0, 1.4)^2$, prediction: the same pooled $V(r)$ within errors; the $f$ values follow by convolution). Section 4 heuristic.
