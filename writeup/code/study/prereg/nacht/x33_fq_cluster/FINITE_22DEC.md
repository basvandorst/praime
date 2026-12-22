# The HL side of the pair-count variance as numbers (22 December 2026)

Question (after [RAMANUJAN_22DEC.md](RAMANUJAN_22DEC.md)): the closed form of the Hardy–Littlewood secondary term stalled; get its finite part as a number and compare with the measured law $\sum E^2/Z \approx 0.0196 \ln N$. Code: [`finite_hl.py`](finite_hl.py) (generating functions for the singular-series sums, brute force over all pairs $(g, g_2)$ at $(3,5)$, $(3,7)$, $(5,5)$, the bookkeeping table and fits). Poisson units throughout: everything divided by $Z = \sum_{g \ne 0} bS_2(g)$, $b = I^2/N$.

## 1. The variance of the HL pair prediction is not the secondary term (computed)

Since $S_2(g) = C_2 \prod_{P \mid g} \frac{|P|-1}{|P|-2}$, the sums $\sum_g S_2$ and $\sum_g S_2^2$ over shifts of degree $< n$ are coefficients of $(1 - qu)^{-1}\prod_d (1 + (r_d^k - 1)u^d)^{\pi_q(d)}$; the first reproduces X31's sum rule $q^n - n - q/(q-1)$ to $10^{-5}$. The variance of $bS_2(g)$ over the $N - 1$ shifts, in Poisson units, is $3.6, 18.7, 104, 633, 4083$ at $q = 3$, $n = 5..13$ and $9.7, 34, 129, 495, 1962$ at $q = 5$, $n = 5..9$: it is $b \cdot \mathrm{Var}(S_2)$, the *leading-order* spread of the pair counts across shifts ($S_2$ varies by factors of $2$ with the linear divisors), four orders above $\sum E^2/Z \approx 0.2$. The quantity asked for in the brief is therefore not the HL side of the residual; the right combination is the one below.

## 2. The right combination, and its pure-HL part (proved bookkeeping, computed values)

With `fqr.c`'s decomposition (FOURIER section 1) the residual is $\varphi Z = H - \sum E^2$, where the HL-plus-superposition prediction of the pair-count variance is
$$H = \mathrm{lin}_o + D - \mathrm{cross}, \qquad D = \underbrace{\big[\mathrm{HL4} + I(I-1) + 2T_{3,\mathrm{HL}} - \textstyle\sum_g b^2 S_2(g)^2\big]}_{F_{\mathrm{HL}}:\ \text{pure HL}} + \underbrace{2(T_3 - T_{3,\mathrm{HL}})}_{\text{3-AP excess}},$$
$\mathrm{lin}_o$ the superposition term of the four other pairs (linear in the measured pair excesses $E$). $F_{\mathrm{HL}}$ is the finite part of RAMANUJAN's double-pole cancellation: the HL four-point sum over the box, with the HL values of the three degenerate columns, minus its leading order $\sum b^2 S_2^2$ (FOURIER's lemma).

**Checks.** Brute force over all $(N-1)(N-3)$ non-degenerate pairs reproduces `fqr.c`'s $\mathrm{HL4}$ to $2 \cdot 10^{-3}$ absolute at $(3,7)$ ($6{,}011{,}669.412$ vs $.414$) and $3 \cdot 10^{-1}$ at $(5,5)$ ($5.16 \cdot 10^7$), and $\sum b^2 S_2^2$ to $4 \cdot 10^{-3}$. **One bug found, in `fourier4.py` (not in `fqr.c`, which computes no $T_{3,\mathrm{HL}}$; corrected by the referee, REFEREE_22DEC.md)**: its 3-AP singular-series tail, formed as repeated powers up to degree 120, rounds the base to $1 \pm$ ulp and the exponent $\pi_q(d)$ blows it up (tail $1.148$ at $q = 5$ against $0.9998$), so its $T_{3,\mathrm{HL}}$ is $13$ % too high at $q = 5$ (and $0.7$ % at $(3,7)$); the generating-function value $b_3 \sum_g S_3(\{0,g,2g\})$ matches the measured $T_3$ to $0.04$, $0.02$, $0.09$ % at $q = 5$ and to $0.00$ % at $(3,11)$. The ratio $T_3/T_{3,\mathrm{HL}} = 0.87$ reported in FOURIER was this bug; the 3-AP excess is $< 2 \cdot 10^{-4}$ in Poisson units at every point with $n \ge 9$ or $q = 5$. $\varphi$ is unaffected ($D$ uses the measured $T_3$); only the split of $D$ moves.

## 3. The table

| $(q,n)$ | $\ln N$ | $\sum E^2/Z$ | $H$ | $\varphi = H - \sum E^2/Z$ | $F_{\mathrm{HL}}$ (corrected) | $\mathrm{lin}_o$ | $2\sum bSE/Z$ | $\mathrm{lin}_o / 2\sum bSE$ |
|---|---|---|---|---|---|---|---|---|
| (3,5) | 5.49 | 0.0373 | 0.060 | 0.023 | $-0.163$ | | 0.179 | |
| (3,7) | 7.69 | 0.1478 | 0.1705 | 0.0226 | $+0.0189$ | 0.1457 | 0.0995 | 1.46 |
| (3,9) | 9.89 | 0.1963 | 0.2248 | 0.0285 | $+0.1356$ | 0.0887 | 0.0595 | 1.49 |
| (3,11) | 12.08 | 0.2390 | 0.2644 | 0.0254 | $+0.2060$ | 0.0584 | 0.0372 | 1.57 |
| (3,13) | 14.28 | 0.2760 | 0.303 | 0.027 | | | 0.0330 | |
| (5,5) | 8.05 | 0.1373 | 0.1735 | 0.0362 | $-0.0500$ | 0.2248 | 0.1287 | 1.75 |
| (5,6) | 9.66 | 0.2648 | 0.2444 | $-0.0204$ | $+0.0750$ | 0.1696 | 0.1113 | 1.52 |
| (5,7) | 11.27 | 0.2321 | 0.2413 | 0.0091 | $+0.1302$ | 0.1109 | 0.0602 | 1.84 |

($(3,5)$ and $(3,13)$: $H = \sum E^2/Z + \varphi$ with $\varphi$ from DEEPEN/PHIQ; $F_{\mathrm{HL}}(3,5)$ by brute force; the $(3,5)$ row is transient, $N = 243$.)

**Fits at $q = 3$, odd $n$ (computed).** On $n = 7..13$: measured $\sum E^2/Z = 0.0194 \ln N + 0.001$ (max error $0.003$); HL side $H = 0.0199 \ln N + 0.022$ (max error $0.006$). So $a_{\mathrm{HL}} - a_{\mathrm{meas}} = +0.0005$ and $b_{\mathrm{HL}} - b_{\mathrm{meas}} = +0.021$, against $\varphi_0 = 0.026 \pm 0.002$: the two agree within the slope uncertainty, and they must, since $H - \sum E^2/Z = \varphi$ pointwise. Including $n = 5$ spoils both fits (max error $0.028$): the law starts at $\ln N \approx 7$.

**What $H$ is made of.** $F_{\mathrm{HL}}$ grows ($0.019, 0.136, 0.206$ at $q = 3$; increments per $\ln N$: $0.053$, then $0.032$, falling toward the measured slope $0.02$) while $\mathrm{lin}_o$ falls ($0.146, 0.089, 0.058$, within 20 % of $N^{-1/4} = 0.146, 0.084, 0.049$), and their sum tracks $\sum E^2 + \varphi_0$. $\mathrm{lin}_o$ is $1.5$ times the own-pair term $2\sum bSE$ at $q = 3$ ($1.5$–$1.8$ at $q = 5$): the two pairs with difference $g_2$ count fully, the two cross pairs about half. So the HL side is not pure HL at these $n$: a third to a half of it at $n = 7$–$11$ is the superposition of the measured pair excesses, which decays like a power of $N$; only in the limit is $H = F_{\mathrm{HL}}$, and then
$$\varphi_0 = \lim_n \big(F_{\mathrm{HL}} - \textstyle\sum E^2/Z\big) = b_{\mathrm{HL}} - b_{\mathrm{meas}},$$
the constant term of the double-pole finite part against the (near-zero) intercept of the measured line. Numerically $b_{\mathrm{HL}} = 0.022 \pm 0.006$ at $q = 3$ from the fit above, $0.027 \pm 0.003$ if the slopes are forced equal (heuristic: three to five points, transients at $n \le 7$).

## Verdict

- The variance over shifts of the HL pair prediction is the leading-order spread ($3.6$ to $4083$ Poisson units), not the secondary term: **computed**, with the sum rule as gate.
- The HL side of the residual is $H = \mathrm{lin}_o + D - \mathrm{cross}$; its pure-HL part $F_{\mathrm{HL}}$ is now computed independently of `fqr.c` at three points (agreement to $10^{-9}$ relative on HL4) and corrected at $q = 5$ for `fourier4.py`'s 3-AP singular-series tail bug (13 %): **computed**; the 3-AP excess is $< 2 \cdot 10^{-4}$, not $0.03$–$0.04$ as FOURIER's table says.
- $H = 0.0199 \ln N + 0.022$ against $\sum E^2/Z = 0.0194 \ln N + 0.001$ at $q = 3$, $n = 7..13$: same slope within $0.0005$, intercepts $0.021$ apart, equal to $\varphi_0$ within the errors, by construction (**computed**).
- $\varphi_0$ is the constant term of the pure-HL finite part in the limit where the superposition term ($\approx N^{-1/4}$) has died: **heuristic** (the limit is read from three points). A derivation of $\varphi_0$ is a derivation of $b_{\mathrm{HL}}$: the finite part of the degree-$> n$ moduli against the degenerate columns, with the measured line's intercept $\approx 0$ as the other half.
- Open: $F_{\mathrm{HL}}$ at $(3,13)$ (brute force is $N^2 = 2.5 \cdot 10^{12}$; needs the Ramanujan route or a per-$g$ sampling with a variance estimate) and the closed form of $b_{\mathrm{HL}}$.
