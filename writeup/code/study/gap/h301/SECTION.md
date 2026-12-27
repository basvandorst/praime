## 346. Section 344's owed item: **the growth of median $V$ is a logarithm, not a power — $n^{0.27}$–$n^{0.30}$ was $(\ln n)^2$ read off a bending curve over one decade. Measured over six decades the local slope falls monotonically from $0.303$ to $0.113$ and lands on the $(\ln n)^2$ prediction, and median $V$ is a function of $n$ alone, scale-free in $Y$ to $4\,\%$ across three orders of magnitude** (h301, registered 19:09:03 UTC before any run, verdict hashed 19:18:30 before the held-out $Y$; [`../gap/h301/PREDICTION.txt`](../gap/h301/PREDICTION.txt), [`vlib.py`](../gap/h301/vlib.py), [`check.py`](../gap/h301/check.py), [`median.py`](../gap/h301/median.py), [`popn.py`](../gap/h301/popn.py), [`gk.py`](../gap/h301/gk.py), [`heldout.py`](../gap/h301/heldout.py), five json)

Section 344 established the exact variance of the rotation sawtooth sum and dissolved sections 337 and 342's super-cancellation into one artefact, but left one number owed: median $V$ grew as $\approx n^{0.27}$–$n^{0.30}$ where Ostrowski's theory predicts polylog, over the range $n = 20$–$500$. This settles it. **The measurement was right and the reading was wrong**, and the fault is one the project has now made three times: a power fitted over one decade to a quantity whose local slope was already falling inside that decade — 344's own three published points, median $V = 2.67, 5.75, 10.4$ at $n = 10, 10^2, 10^3$, give local slopes $0.333$ then $0.257$, and a power law is flat by definition.

### 1. What the classical theory predicts for a *median*, derived before measuring

The Ostrowski bound is a statement about **one** $\beta$: for $\beta$ with partial quotients $a_i$ and convergent denominators $q_i$, $\bigl|\sum_{h\le n}\psi(h\beta)\bigr| = O\bigl(\sum_{q_i\le n}a_{i+1}\bigr)$, which is polylogarithmic **only when the partial quotients are bounded** (Ostrowski 1922; the explicit continued-fraction formula and sharpened constants are in Brown–Shiue 1995, [`references/web`](../../../../references/web) not fetched — cited from the secondary literature and **not cleared to primary standard**). Applying "polylog" to a median over $\beta$ drawn from a smooth density is the error: the partial quotients of a typical $\beta$ have a heavy tail with **infinite mean** (Gauss–Kuzmin, $P(a\ge M) = \log_2(1+1/M)$).

Grouping the $m$-sum of $V(\beta,n) = \frac6{\pi^2}\sum_m m^{-2}|D_n(m\beta)|^2$ by the continued fraction, using $|D_n(t)|^2 \le \min(n^2, \tfrac14\|t\|^{-2})$ and $\|q_i\beta\| \approx 1/q_{i+1}$:

$$(\mathrm{S})\qquad V(\beta,n)\;\asymp\;\sum_{i<k}\frac{a_{i+1}^2}{4}\;+\;\Bigl(\frac n{q_k}\Bigr)^2\;+\;O(1),\qquad k=\#\{i: q_i\le n\},$$

dominated by $\max_{i\le k}a_i^2$. With Lévy's $k \approx \ln n/1.1866 = 0.843\ln n$ and Galambos's limit law for the maximum — equivalently, solving $k/(M\ln 2) = \ln 2$ — the median of $\max_{i\le k}a_i$ is $\approx k/(\ln 2)^2 = 2.081k$, so

$$(\mathrm{M})\qquad \text{median } V \;\asymp\; C(\ln n)^2 .$$

**The three classical inputs are not assumed but checked on the band's own density** $\tfrac12\beta^{-3/2}$, which is not the Gauss measure ([`gk.py`](../gap/h301/gk.py), 4000 $\beta$, exact integer continued fractions of $\beta = Y/x^2$): the Gauss–Kuzmin tail of $a_2,\dots,a_{14}$ matches $\log_2(1+1/M)$ with ratio $0.94$–$1.06$ over $M = 1\ldots1000$; Lévy's $\ln q_8/8$ has mean $1.114$ against $\pi^2/(12\ln2) = 1.1866$ (slow convergence at $k=8$); and median $\max a_i$ runs $5, 10, 15, 20, 24, 29$ against $2.081k = 4.86, 8.84, 12.86, 16.88, 20.88, 24.91$, i.e. **linear in $k$ with a flat $3$–$19\,\%$ excess**. The excess is the band's own doing: $\beta\in[1/4,1)$ pins $a_1\in\{1,2,3\}$ (no heavy tail there at all), while $\beta\to1$ at the band top forces a huge $a_2$.

### 2. The discrimination: six decades, and the slope falls onto the predicted curve

$\beta = Y/x^2$ is **rational**, so $\{d\beta\} = (dY \bmod x^2)/x^2$ and every quantity is integer-exact; no float $\beta$ is used. $x$ is drawn uniformly at random on $(X,2X]$, $X=\lfloor\sqrt Y\rfloor$ — **not** tiled from $X+1$, the fault 344 disclosed in its own $n=10$ row. $2000$ $\beta$ at each $n$ ($500$ at $n=10^7$), the same sample at every $n$ so the slopes are paired, bootstrap errors from $400$ resamples ([`median.py`](../gap/h301/median.py)).

| $n$ | $10$ | $10^2$ | $10^3$ | $10^4$ | $10^5$ | $10^6$ | $10^7$ |
|---|---|---|---|---|---|---|---|
| median $V$ | $2.700$ | $5.429$ | $9.935$ | $15.980$ | $23.933$ | $34.268$ | $44.432$ |
| bootstrap s.e. | $0.053$ | $0.141$ | $0.359$ | $0.603$ | $0.979$ | $1.559$ | $3.762$ |
| mean $/$ median | $2.00$ | $8.16$ | $35.9$ | $105.9$ | $208.8$ | $3132$ | $34650$ |

| decade step | $10\to10^2$ | $10^2\to10^3$ | $10^3\to10^4$ | $10^4\to10^5$ | $10^5\to10^6$ | $10^6\to10^7$ |
|---|---|---|---|---|---|---|
| slope $s$ | $0.3033$ | $0.2625$ | $0.2064$ | $0.1754$ | $0.1559$ | $0.1128$ |
| s.e. | $0.0139$ | $0.0187$ | $0.0222$ | $0.0242$ | $0.0266$ | $0.0417$ |
| $s$ if $a=2$ | $0.602$ | $0.352$ | $0.250$ | $0.194$ | $0.158$ | $0.134$ |
| $a$ implied | $1.008$ | $1.490$ | $1.652$ | $1.810$ | $\mathbf{1.969}$ | $1.685$ |

**Strictly falling at all six steps, a factor $2.7$ in all, with no inversion.** A power law has a constant local slope by construction, so this refutes the power outright; and the slope does not merely fall but **converges onto the $(\ln n)^2$ curve from below**, agreeing to within one bootstrap $\sigma$ at the last three steps ($0.1559$ against $0.158$ at $10^5\to10^6$), with $a$ implied rising to $1.969$. A control at a random non-power-of-ten $Y = 83\,910\,630\,550\,134$ reproduces it ($0.3046, 0.2607, 0.2115, 0.1634, 0.1474$).

Descriptively, $(\mathrm{S})$ predicts a quadratic in the number of continued-fraction steps, and median $V = 0.342k + 0.207k^2$ fits the six points with $R^2 = 0.9983$, within $3\,\%$ for $k\ge6$ ($n\ge10^3$) and $-29\,\%$ at $n=10$, where $k = 2.33$ is too small for an asymptotic. **Stated against myself:** a global power fit, $V\sim n^{0.2188}$, has a comparable log-residual spread ($0.112$ against $0.128$), so the power is refuted by the *structure of the local slope* and by the held-out reproduction, not by goodness of fit.

### 3. Which $\beta$ carry the growth, and the first piece

Splitting at the median of $\max_{i\le k}a_i$ ([`popn.py`](../gap/h301/popn.py)), the upper half's median $V$ exceeds the lower half's by $2.72, 3.40, 4.75, 5.77, 6.30, 7.28$ at $n=10\ldots10^6$, and **both halves fall**: slopes $0.286, 0.189, 0.180, 0.148, 0.115$ (low) against $0.383, 0.334, 0.264, 0.186, 0.178$ (high). The large-partial-quotient population carries the growth, as $(\mathrm{S})$ says it must, but the logarithm is visible in both, so the verdict does not depend on the split. Spearman $\rho(V, \max a_i^2) = 0.768, 0.728, 0.771, 0.798, 0.801, 0.823$ — $(\mathrm{S})$'s dominance claim, confirmed and not tight, as registered.

**The first piece confirms $(\mathrm{S})$ at its extreme, two decades further than 344 took it.** At $Y=10^{13}$, $x=X=3\,162\,277$, $\|\beta\| = 4\,175\,271/X^2 = 4.18\cdot10^{-7}$ with a **single** partial quotient $a_1 = 2\,395\,053$: $V/n = 9.9999, 99.99, 999.17, 9916.7, 91\,824, 339\,274$, i.e. $V\approx n^2$ while $n \lesssim \|\beta\|^{-1} = 2.4\cdot10^6$ and bending only as $n$ passes it. Relative to the band median, $V$ at the first piece is $37.0, 1842, 1.01\cdot10^5, 6.21\cdot10^6, 3.84\cdot10^8, 9.90\cdot10^9$ times larger. **The band's own endpoint is the one $\beta$ at which the rotation does not cancel at all**, which is why it is the extreme of every statistic in this project (§334) and why it must never be pooled into a median.

### 4. What it leaves for Hypothesis K

Section 328 states K as: there is $\delta>0$ such that for **every** integer $Y$, **every** top-of-band block and **every** $m\ne0$, $\bigl|\sum_{k_1<k\le K_0}\sum^{\ast}_{j\bmod k}\sum_n w_{m,k}(j;n)e(2m\sqrt{Y(nk+j)/k})\bigr| \ll |m|^{-\delta}Y^{1/3-\delta}$. **Nothing here is evidence for it, and the rotation branch is now closed.** The quantity whose behaviour looked anomalous is a logarithm in $n$ and carries no arithmetic: it is **scale-free in $Y$** — median $V$ agrees between $Y=10^{13}$ and the held-out $Y = 8\,557\,568\,411\,593\,061$ to $0.4\,\%$–$3.8\,\%$ at every $n$, across three orders of magnitude in $Y$ — so it is a function of $n$ alone, determined by the Gauss measure and not by $Y$. K asks for a power saving at every $Y$; a $Y$-independent logarithm cannot supply one, and §344's Proposition BC had already closed the block parameter at $-0.2623 > -1/2$. With this, the five closures of the elementary degrees of freedom (§§284, 324 twice, 339, 342/344) carry **no remaining owed item**.

### Clauses

**All seven hold — which is itself unusual here, so each is reported with how close it came.**

- **P1** (structural law): $\rho = 0.798$ at $n=10^4$, registered $\ge0.60$. Held with margin; the band was deliberately loose, since $(\mathrm{S})$ predicts dominance, not determination.
- **P2** (the discrimination): strictly falling at all six steps, no inversion used. This is the clause that decided the item.
- **P3** ($a$ stable where $s$ is not): $a\in[1.008, 1.969]$, registered $[1.0,3.0]$ with spread $<2$; **the spread is $1.953$ and all but passed**. Had I registered the tighter and more natural $[1.5,2.5]$ it would have failed at the first pair, where $a=1.008$. Recorded as a near miss, not a success.
- **P4** (wiring): $V = n^2$ **exactly** at the square-$Y$ first piece, $n=10,10^2,10^3$, in exact rational arithmetic.
- **P5** (population): ratio $5.77$ at $n=10^4$, registered $\ge3$; lower half slower than pooled at every step.
- **P6** (float vs exact): worst relative error $2.32\cdot10^{-11}$ over $20$ $\beta$ at $n=10^3$, registered $<10^{-9}$ **with the tolerance derived from pairwise summation beforehand** — the derivation 344 lost its own P1 for omitting.
- **P7** (held out): every decade slope within $0.05$ of the main run (worst $-0.0287$), strictly falling, and the sharper pre-stated test — median $V$ within $15\,\%$ at every $n$ — held at $0.4$–$3.8\,\%$.

**Owed by me:** the Ostrowski and Brown–Shiue statements are cited from secondary sources; neither primary text was fetched, so item 1's attribution is **not** at the standard section 341 set. The $(\ln n)^2$ law for the median over a smooth $\beta$-density is a statement about a classical object and I did **not** search for prior art, because my registration made that conditional on finding a power; with the answer being a log that condition never triggered, which in hindsight is the wrong way round — a clean asymptotic deserves the search either way.

Score **47**, unmoved: an owed number explained, no exponent moved.
