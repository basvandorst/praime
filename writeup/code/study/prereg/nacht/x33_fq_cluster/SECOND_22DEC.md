# Second moments per family against Hardy–Littlewood, and the no-null classes (22 December 2026)

Question (after [KURTOSIS_22DEC.md](KURTOSIS_22DEC.md)): the residual $\varphi_0$ ($0.027$ at $q = 3$, odd $n$; $0.012$ at $q = 5$) is neither a phase correlation nor a kurtosis excess of the zero sums. Two candidates were left: the second moments $s_2(m) = \sum_{\chi \bmod m} |x_\chi|^2 = \Phi(m) \sum_a P(\psi_a)$ per family against the HL major-arc value, and the overlap classes $d > (n+1)/2$ where no null exists. Code: [`s2_family.py`](s2_family.py) (per modulus $m$: the characters $\psi_a$, $\sum_a P$, $\sum_a P_0$ with $P_0 = \widehat{bS}$ exact by FFT, the leading Ramanujan value $bN\,\mathrm{tail}_2/\phi(m)^2$; per conductor class: every first-order term of $\rho$; mode `fano` for $\sum E^2/Z$ alone). Outputs `s2_q_n.txt` (full) and `s2_q_n_fano.txt`.

## 1. Where each term of $\rho$ lives (proved identities, computed table)

With $\hat E = P - P_0$ and $K(g) = 2\,\mathrm{hl}_g/AHL(g)$ from `fqr`'s rows: $\sum_{g \ne 0} E^2 = \frac1N\sum_\psi \hat E^2$, $\;2\sum_g AHL\,E = \frac2N\sum_\psi P_0 \hat E$, $\;\mathrm{lin}_g = \frac1N\sum_\psi \hat E\,\overline{\hat K}$, $\;\sum_\psi \hat E = I(I-1) - Z$ (the pair sum rule). So every first-order term of $\rho = \sum E^2 + \mathrm{cross} - \mathrm{lin}_g - \mathrm{lin}_{\rm diag} - D$ splits exactly by conductor class (checked: Fourier and direct $\mathrm{lin}_g$ agree to all digits; class sums reproduce the totals). Poisson units $/Z$:

| $(q,n)$ | own-pair $2\sum P_0\hat E/N$: classes $d = 0, 1$ | $\mathrm{lin}_g$: $d = 0, 1$ | total cross | $\sum E^2$ at $d \le \lfloor n/2 \rfloor$, at $d = \lceil \frac{n+1}{2} \rceil$, no-null $d \ge \frac{n+3}{2}$ | mean power $P/P_0$ at $d \le \frac{n+1}{2}$ | $\varphi_0$ |
|---|---|---|---|---|---|---|
| (3,7) | $0.0609 + 0.0452$ of $0.0995$ | $0.0594 + 0.0443$ of $0.0981$ | $+0.0014$ | $0.043,\ 0.097,\ 0.0070$ | $1.000$–$1.004$, $0.993$ | $0.023$ |
| (3,9) | $0.0366 + 0.0272$ of $0.0595$ | $0.0365 + 0.0272$ of $0.0593$ | $+0.0001$ | $0.080,\ 0.107,\ 0.0091$ | $0.998$–$1.000$, $0.993$ | $0.029$ |
| (3,11) | $0.0248 + 0.0186$ of $0.0372$ | $0.0248 + 0.0186$ of $0.0372$ | $+0.0000$ | $0.108,\ 0.122,\ 0.0093$ | $0.995$–$1.006$ | $0.025$ |
| (5,7) | $0.0510 + 0.0159$ of $0.0602$ | $0.0510 + 0.0159$ of $0.0602$ | $+0.0000$ | $0.091,\ 0.138,\ 0.0031$ | $0.998$–$1.000$ | $0.009$ |
| (5,6) | $0.0651 + 0.0375$ of $0.1113$ | $0.0649 + 0.0372$ of $0.1111$ | $+0.0002$ | $0.244,\ 0.020,\ 0.0002$ | $1.000$–$1.002$, $0.987$ | ($0.013$) |

Readings (computed):

- The own-pair term and $\mathrm{lin}_g$ sit entirely in the two lowest conductor classes ($d = 0$: the pair sum rule $I(I-1) - Z$; $d = 1$: the three or five linear primes) and agree there class by class; $\sum E^2$ sits at $d = n/2 \pm 1$. The two sides of $\rho$ live in disjoint parts of the spectrum.
- **The second-moment route is closed at first order (proved).** A relative excess $e_m$ of the mean power in a family of HL power $w_m = \sum_a P_0^2/N$ enters $\rho$ only as $2 e_m w_m = \frac2N\sum_a P_0\hat E$, i.e. through the own-pair term, which X33's $\mathrm{lin}_g$ already matches: the total mismatch is cross $= 0.0014, 0.0001, 0.0000, 0.0000, 0.0002$. The brief's "sum of $2e_mw_m$" is $2\sum AHL\,E$ itself, not $\varphi_0$.
- The per-class first moments $\sum_{\psi \in d}\hat E/N$ are below $10^{-6}Z$ in every class: the power that HL assigns to a class is the power the irreducibles put there, to $1$ % up to $d = (n+1)/2$ (the family rows: squarefree types $(1)(1)(3)$, $(2)(3)$, $(5)$, $(1)(4)$ at $(3,9)$: $-5.7, -3.9, -1.1, +3.1$ %; at $(3,11)$, $d = 5$: $-1.5, +6.4, +2.5, +0.0$ %). Beyond it the mean power is off by $4$–$11$ % with no fixed sign ($1.02, 1.06$; $1.11, 0.90$; $0.96, 0.93$; $1.06$).
- Small non-squarefree families (HL's leading Ramanujan coefficient $0$, pure secondary-term power): $p/p_0 - 1$ is $O(1)$ but **not** stable in $n$ ($(1)(1^2)$: $+0.39, -0.32, -0.60$ at $n = 7, 9, 11$; $(1^3)$: $-0.40, +0.23, -0.45$; $(1^2)(1^2)$: $+0.34, +0.36, -0.51$), and their share of $\sum E^2$ is $\le 10^{-3}$. No rational pattern beyond KURTOSIS's $|Y|^2 = \tfrac23 q^n$ was found. For squarefree $m$ the measured power over the leading $bN/\phi(m)^2$ grows from $1.0001$ ($d \le 2$) to $1.1$–$1.5$ ($d = 3$), $1.3$–$8.7$ ($d = 4$), $2.5$–$95$ ($d = 5$): from $d = 3$ on the HL secondary terms, not the Ramanujan leading term, carry the power, and HL predicts them.

## 2. The no-null classes (computed)

$\sum E^2$ at $d \ge (n+3)/2$: $0.0070, 0.0091, 0.0093$ at $(3,7), (3,9), (3,11)$ and $0.0031$ at $(5,7)$, i.e. $0.31, 0.32, 0.37, 0.34$ of $\varphi_0$: flat in $n$ and about one third of the residual at both $q$ (at $(5,6)$, even $n$, $0.0002$). These classes have Gaussian statistics ($\langle P^2\rangle/\langle P\rangle^2 = 1.96$, `f4` tables), so their fluctuation power is ordinary; whether it is "unpaid" by the HL side cannot be decided, because $\mathrm{lin}_{\rm diag}$ and $D$ have no class decomposition (they are kernels of the four-point singular series, not of $P$). The one-third ratio is an observation, not a law (heuristic).

## 3. What the balance is (computed; reading heuristic)

$\varphi_0 Z = (\mathrm{lin}_g + \mathrm{lin}_{\rm diag} + D) - (\sum E^2 + \mathrm{cross})$: the HL-side prediction of the pair-count variance against its measurement. $\sum E^2/Z$ at $q = 3$: $0.0373, 0.1478, 0.1963, 0.2390, 0.2760$ ($n = 5..13$); at $q = 5$: $0.1373, 0.2648, 0.2321, 0.2761$ ($n = 5, 6, 7, 9$); $(7,5)$: $0.2318$. For $\ln N \ge 7.7$ this is $\sum E^2/Z = (0.0195 \pm 0.001)\ln N$ at $q = 3$ and $5$ ($(3,13)$ and $(5,9)$ coincide at $0.276$; the $q = 7$ point is $22$ % high), i.e. $\mathrm{Var}_g A(g) \approx 0.0195\,(\ln N)\,I^2/N$. The HL prediction $\sum E^2 + \varphi_0 Z$ is $0.170, 0.225, 0.264$ at $(3,7), (3,9), (3,11)$: a constant $0.026Z$ above the measurement, one unit of $n$ of the slope $0.0215$ per $n$. Whether that offset is an HL secondary constant (the function-field analogue of Montgomery–Soundararajan's $-h(\gamma + \log 2\pi)$) or a failure of HL at the level of $\mathrm{lin}_{\rm diag}$ needs the secondary terms of $\sum_{g_2} S_4(g, g_2)$ in closed form: open.

## Verdict

- Second-moment excess per family: **does not carry $\varphi_0$** (proved: it enters only through the own-pair term; computed: cross $\le 0.0014$).
- Overlap classes: carry $\sum E^2 = 0.007$–$0.009$ at $q = 3$ and $0.003$ at $q = 5$, one third of $\varphi_0$ in both rings, flat in $n$; not assignable without a class-resolved HL side (**computed**, status undecided).
- Neither, as far as the pair spectrum can say: $\varphi_0$ is the difference between a measured variance $\approx 0.0195 \ln N$ (Poisson units) and the HL secondary-term prediction, a flat $0.026Z$ at $q = 3$. Next object: the two-variable Ramanujan expansion of $S_4$ (the kernels of $\mathrm{lin}_{\rm diag}$ and $D$).
