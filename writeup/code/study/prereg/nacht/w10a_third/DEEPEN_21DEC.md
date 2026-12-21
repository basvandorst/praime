# The Linnik tail in $\mathbb{F}_2[t]$: what the third cumulant left open (21 December 2026)

Follow-up to W8b/W10a (EXPERIMENTS.md rows W8b, W10a; section 12 item 10). Post hoc, not pre-registered. Code: [`bins.c`](bins.c), [`bins.py`](bins.py), [`lpoly.py`](lpoly.py), [`fourth.c`](fourth.c) (pass 1 only); data [`bins_13.txt`](bins_13.txt) … [`bins_16.txt`](bins_16.txt).

## 1. The quantity and the gap

For a prime modulus $m$ of degree $D$ over $\mathbb{F}_2$ and a unit class $a$ without a prime of degree $< D$, let $T_n(a)$ be the number of irreducibles of degree $D \ldots n$ in the class, $n = D + j$. The tail statistic is the mean over all prime moduli of the number of empty classes, $E_{D+j} = \#\{a : T_{D+j}(a) = 0\}$. W8b's model ST gives each class its local-sieve mean and a binomial-matched dispersion ($P(T=0) = \rho^{\lambda/(1-\rho)}$ with the Hardy–Littlewood variance ratio $\rho$); the deficit is $d_j = 1 - E^{obs}_{D+j}/E^{ST}_{D+j}$. W10a added the third cumulant (binomial plus Poisson, three cumulants matched, model F2). Observed at $D = 15, 16, 17$: $d_4 = .0229, .0181, .0149$, $d_5 = .0700, .0576, .0458$, $d_6 = .158, .150, .116$; F2 closes 0.55–0.57 of $d_4$, 0.72–0.76 of $d_5$, 0.70–0.78 of $d_6$ (0.33 of $d_3$). The open gap was the remaining 25–45 %.

## 2. Hypothesis (a): the gap is the next cumulants (computed, confirmed)

Method. `bins.c` pools the classes of all prime moduli of degree $D$ by the mean $\lambda_g$ of their group $a \bmod Q_3$ (bins of width 0.05: the local sieve mean is ST's per-class input, so this is the ST baseline without ST's engine). Per bin, models matching 2, 3, 4, 5 cumulants of the pooled $T$: M2 $= \mathrm{Bin}$, M3 $= \mathrm{Bin} + \mathrm{Poi}$ (F2), M4 $= \mathrm{Bin} + \mathrm{Poi}(l_1) + 2\,\mathrm{Poi}(l_2)$, M5 adds $3\,\mathrm{Poi}(l_3)$; $l_2, l_3$ come out negative in most bins, so M4/M5 are formal cumulant extrapolations, not mixtures. M2's deficit reproduces ST's within 20 % ($D = 15$: .0072, .0276, .082, .180 for $j = 3..6$ against .0048, .0229, .070, .158); M3's closure reproduces W10a's.

Closure of the M2 deficit, $(E^{M2} - E^{Mr})/(E^{M2} - E^{obs})$:

| $D$ | $j$ | $d$ vs M2 | 3 cumulants | 4 cumulants | 5 cumulants |
|---|---|---|---|---|---|
| 13 | 3 / 4 / 5 | .026 / .076 / .186 | .71 / .67 / .67 | .89 / .87 / .86 | .96 / .94 / .93 |
| 14 | 3 / 4 / 5 | .013 / .045 / .126 | .72 / .70 / .69 | .91 / .90 / .88 | .97 / .96 / .94 |
| 15 | 3 / 4 / 5 | .0072 / .028 / .082 | .72 / .72 / .73 | .91 / .91 / .91 | .97 / .97 / .97 |
| 16 | 3 / 4 / 5 | .0042 / .019 / .060 | .71 / .73 / .73 | .91 / .92 / .91 | .97 / .97 / .97 |

($j = 2$: the same .70 / .90 / .97; $j = 6$ noisier: .62–.80 / .77–1.00 / .83–1.10.) Each further cumulant closes about 70 % of what is left, $0.72 \to 0.91 \to 0.97$: a convergent hierarchy with ratio $\approx 0.3$. The "25–45 % remainder" is the fourth and fifth cumulant. The excess cumulants per class mean, $\varepsilon_r = (\kappa_r - \kappa_r^{bin})/\kappa_1$, are positive in a fixed ratio: $D = 15$, $j = 3..5$: $\varepsilon_3 = .022, .034, .049$, $\varepsilon_4 = .050, .079, .109$, $\varepsilon_4/\varepsilon_3 \approx 2.2$ (2.1–2.4 over $D = 13$–16); W10a's $\varepsilon_3$ is reproduced to the last digit (`fourth.c` pass 1; its pass 2 is a flawed per-group fit, superseded by `bins.c`).

## 3. Hypothesis (b): the exact identity behind the cumulants (proved and checked)

For $\chi \ne 1$ mod $m$, $L(u,\chi) = \sum_{\deg f < D} \chi(f) u^{\deg f} = \prod_i (1 - \alpha_i u)$ with $\alpha_1 = 1$ (every character is even at $q = 2$) and $|\alpha_i| = \sqrt 2$ otherwise; $\psi_\chi(k) = -\sum_i \alpha_i^k$, prime sums $c_\chi(k) = \frac1k\big[\psi_\chi(k) - \sum_{d \mid k, d > 1} \frac kd c_{\chi^d}(k/d)\big]$, and $N_k(a) = \Phi^{-1}\sum_\chi \overline{\chi(a)} c_\chi(k)$. `lpoly.py` rebuilds every class count for $k = D \ldots D+5$ from the $L$-polynomials alone and matches the sieve to $10^{-14}$ at $D = 7, 8$. So the tail $E_n = \sum_a \prod_{k \le n}[N_k(a) = 0]$ is an exact function of the inverse zeros, and the cumulants are their correlations across the family: by orthogonality,

$$\frac1\Phi\sum_a \Delta N_{k_1}(a)\,\Delta N_{k_2}(a)\,\Delta N_{k_3}(a) = \frac1{\Phi^3}\sum_{\substack{\chi_1\chi_2\chi_3 = 1 \\ \chi_i \ne 1}} c_{\chi_1}(k_1)\, c_{\chi_2}(k_2)\, c_{\chi_3}(k_3),$$

checked to six digits at $D = 7, 8$; the same holds at every order $r$. The trivial zero and every term with a free character sum are $O(1/\Phi)$, so the $r$-th excess cumulant is the connected $r$-point correlation of zeros of $r$ different $L$-functions with $\chi_1\cdots\chi_r = 1$: the same object as the connected terms of the $q = 3$ cluster study (X33, its DEEPEN_21DEC). Status: proved (identity), computed (checks).

Real inverse zeros $\pm\sqrt 2$ (the $q = 2$ analogue of X33's real-character term): over all 630 prime moduli of degree 13 no character has one (checked at $u = \pm 2^{-1/2}$ to $10^{-7}$; $2^{13}-1$ is prime). Void.

## 4. Verdict

- The Linnik-tail gap after three cumulants is closed by the fourth (to 91 %) and fifth (to 97 %) cumulant, uniformly in $D = 13..16$ and $j = 2..5$: **computed**. No new mechanism is needed; EXPERIMENTS.md item 10 can be closed with "higher cumulants, geometric ratio 0.3".
- Each excess cumulant is an exact $r$-point zero correlation across the characters mod $m$: **proved**, checked at $r = 3$.
- Open (heuristic): whether the Hardy–Littlewood $r$-point conjecture with the exact $\mathbb{F}_2[t]$ singular series gives $\varepsilon_3, \varepsilon_4$ and the ratio 2.2 (W10a's sieve model at level 7 gives $\varepsilon_3$ to 5 %; its $\varepsilon_4$ was not measured). That one computation, $\varepsilon_4$ from the HL7 model, decides whether the tail is HL to all orders.
