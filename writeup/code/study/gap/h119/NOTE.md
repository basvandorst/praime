# gapH119: a deterministic-difference route to the pointwise hull constant; the n-split lemma, short-window data, and why the pointwise statement is still a maximal inequality

Loops 791–796, 25 Dec 2026. Files: `NOTE.md`, `diffs.py` / `diffs.json` (2000 consecutive $Y$ at $10^8, 10^9, 10^{10}$), `longrun.py` / `V_1e9_30000.npy` (30 000 consecutive $Y$ at $10^9$), `windows.py` / `windows.json`, `spectrum.py`, `timeit.py`, `tails.py` (copied from h100, read-only there). Band $z = Y^{0.41} < x \le A = \sqrt Y$ as in h100; $V(Y)$ = vertices of the lower hull of $b^+(x) = (x, \lfloor Y/x\rfloor + 1)$; $\mu(Y) = c'Y^{1/3}\ln(A/z)$, $c' = 0.692543$; $T = Y^{1/6}$.

## 1. The n-split lemma (proved)

Every edge of a convex chain has a distinct primitive direction, so a direction $(q, -p')$ contributes at most one edge. Let $n = q^2 + p'^2$. The vertices whose incoming edge has $n \le n_0$ number at most
$$\#\{(q, p') \text{ primitive},\ q, p' \ge 1,\ q^2 + p'^2 \le n_0\} = \frac{6}{\pi^2}\cdot\frac{\pi}{4}n_0 + O(n_0^{1/2}\log n_0) = 0.4775\,n_0 + O(n_0^{1/2}\log n_0),$$
for every $Y$ (deterministic). With $n_0 = Y^{1/3 - \varepsilon}$ this is $o(\mu)$. So $V = V_{\le n_0} + V_{> n_0}$ with $V_{\le n_0} \le 0.48\,n_0 + 1$.

## 2. What window length the mean law needs after the split (derived; one step depends on the form of the indicator)

Theorem 5.1 of the locator note needs $H_Y/\sqrt{Y_0} \to \infty$. Its integer substitution: a step $Y \to Y + 1$ moves the depth value $G_v = 2\sqrt{nY}$ by $\sqrt{n/Y}$, and the sampled Riemann sum of direction $v$ over the window has discrepancy $\ll q/(h_vH) + Y^{-1/3} + 1/H_Y$ with $h_v = 2\sqrt n$, $H = H_Y/(2\sqrt Y)$, i.e. $\ll q\sqrt Y/(\sqrt n\,H_Y)$.

- **Depth phase alone.** If the vertex indicator of $v$ depended only on $\{G_v\}$ (and the fixed shift $s_v$), the window would need the total movement $\sqrt{n/Y}\,H_Y \gg 1$, i.e. $H_Y \gg \sqrt{Y/n}$; after the split ($n > n_0 = Y^{1/3-\varepsilon}$) windows of length $H_Y \gg Y^{1/3 + \varepsilon/2}$ would suffice for every remaining direction, and Theorem 5.1$'$ (mean of $V$ over integer windows of length $Y^{1/3+\varepsilon}$ equals $\mu(1 + o(1))$) would follow by the same proof with the $o(\mu)$ small-$n$ part added deterministically.
- **Floor form.** The indicator is $E_v = \sum_k\hat c_v(k)\,e(k_1G_v + k_2\lfloor G_v\rfloor\bar p'/q)$ (locator note section 7): it depends on $\lfloor G_v\rfloor \bmod q$ as well. The pair $(\{G_v\}, \lfloor G_v\rfloor \bmod q)$ equidistributes once $G_v$ moves by $\gg q$, i.e. $H_Y \gg q\sqrt{Y/n}$: this is the $q/(h_vH)$ term. For hull directions at abscissa $x \asymp X$ one has $p'/q \approx Y/X^2$ and $qp' \asymp Y^{1/3}$ (depth $\lambda = O(1)$), so $q \asymp XY^{-1/3}$, $n \asymp Y^{4/3}/X^2$ and $q\sqrt{Y/n} \asymp X^2/\sqrt Y$: at the band top $X \asymp \sqrt Y$ the requirement is $H_Y \gg \sqrt Y$, independent of $n_0$. The split removes the small-$n$ directions but not the large-$q$ modular coordinate of the typical top-of-band direction.

So Theorem 5.1$'$ with windows $Y^{1/3+\varepsilon}$ is **derived only under the depth-only form**, which the floor form contradicts; with the floor form the honest requirement for the directions at $x \in [Y^{1/2 - \eta}, Y^{1/2}]$ is $H_Y \gg Y^{1/2 - 2\eta}$, and those directions carry a share $\eta\ln Y/\ln(A/z) = \eta/0.09$ of $\mu$, not negligible unless $\eta \to 0$. **Label: open** whether the modular coordinate really needs $\gg q$ steps for the *mean* (the data below cannot separate $10\,Y^{1/3}$ from $\sqrt Y$ at $Y = 10^9$).

## 3. Data

**Unit steps** (2000 consecutive $Y$ per scale; `diffs.json`):

| $Y_0$ | mean $V$ | sd $V$ | sd$/T$ | $\max\lvert V(Y+1) - V(Y)\rvert$ | share of zero steps | sd of a unit step |
|---|---|---|---|---|---|---|
| $10^8$ | 530.5 | 11.3 | 0.52 | 8 | 0.737 | 0.85 |
| $10^9$ | 1278.3 | 24.7 | 0.78 | 9 | 0.741 | 0.86 |
| $10^{10}$ | 3093.1 | 24.5 | 0.53 | 6 | 0.737 | 0.90 |

Histogram of unit steps at $10^9$: $0$: 1482, $\pm1$: 370, $\pm2$: 98, $\pm3$: 27, $\pm4$: 17, $\ge 5$: 5. The Lipschitz constant observed is $K \le 9$; most steps are $0$ or $\pm 1$.

**Increments** $\mathrm{Var}(V(Y + k) - V(Y))$: $0.80, 2.4, 8.2, 26.6, 99.8, 297, 721, 595, 485$ at $k = 1, 3, 10, 30, 100, 300, 1000, 3000, 10^4$ ($10^9$, 30 000 values): a random walk with step variance $0.73$–$0.80$ up to $k \approx 300$, saturating at $2\,\mathrm{Var}(V) = 593$ with an overshoot at $k = 1000$ (anticorrelation). Autocorrelation of $V$ at $10^9$: $0.999, 0.985, 0.953, 0.824, 0.464, -0.284, -0.032, 0.143$ at lags $1, 10, 30, 100, 300, 1000, 3000, 10^4$. Correlation length $\approx 300$–$500 = 0.3$–$0.5\,Y^{1/3}$.

**Spectrum** of $V$ over the 30 000 stretch: $67$ % of the variance at periods $1000$–$4000$ ($26$ % in $[1000, 2000)$, $41$ % in $[2000, 4000)$), peaks at periods $2500, 2143, 3333, 2000, 1667$. A direction of norm $n$ has depth period $\sqrt{Y/n}$ in $Y$: periods $2000$–$3300$ are $n \approx 90$–$250$, i.e. $q, p' \approx 7$–$11$, slope near $-1$: the small-$n$ directions at the band top. They are few (at most $0.48 \cdot 250 \approx 120$ edges) but coherent, and they make the lag-1000 anticorrelation.

**Window means** at $Y_0 = 10^9$ ($Y^{1/3} = 1000$; 30 000 consecutive $Y$; overall mean $1293.79$, $\mu = 1291.66$, ratio $1.0017$; sd $17.2 = 0.54\,T$):

| window length $L$ | windows | sd of window means | max $\lvert\text{mean} - \mu\rvert/\mu$ | mean max excursion in window | max excursion | random-walk $\sqrt{0.73L}$ |
|---|---|---|---|---|---|---|
| 100 | 300 | 16.8 | 3.9 % | 7.3 | 26.0 | 8.5 |
| 300 | 100 | 15.8 | 3.5 % | 13.7 | 39.2 | 14.8 |
| 1000 | 30 | 10.6 | 2.8 % | 25.3 | 47.8 | 27.0 |
| 3000 | 10 | 5.7 | 0.81 % | 40.2 | 50.9 | 46.8 |
| 10 000 | 3 | 1.9 | 0.37 % | 55.2 | 61.0 | 85.4 |
| 30 000 | 1 | — | 0.17 % | 61.8 | 61.8 | 148 |

The window mean is within $1$ % of $\mu$ from $L = 3\,Y^{1/3}$ and within $0.4$ % from $L = 10\,Y^{1/3}$; the sd of window means at $L = 10^4$ ($1.9$) is below the independent-block estimate $17.2/\sqrt{20} = 3.8$, so no slow component is visible on this stretch. But $\sqrt Y = 31\,623$ is only $3\times$ the longest window: the data do not separate "$\gg Y^{1/3}$" from "$\gg \sqrt Y$". Excursions inside a window of length $Y^{1/3}$ reach $2.8\,$sd ($47.8$) and saturate at $3.6\,$sd ($61.8$) for long windows: all $30\,000$ values satisfy $|V - \mu| \le 0.048\,\mu$.

## 4. Conclusion

- **Deterministic inputs that exist:** the n-split lemma ($V_{\le n_0} \le 0.48\,n_0 + 1$, proved); the observed Lipschitz constant $K \le 9$ (not proved; a proof would bound how many vertices a unit step can create or destroy, plausible via Lemma B1-type per-direction bounds); Theorem D's deterministic exponent (sections 149–151).
- **Where the pointwise statement still needs a maximal inequality:** Lipschitz $\times$ window length is $K H_Y \ge K Y^{1/3+\varepsilon} \gg \mu/\ln$, so a window-mean law cannot be transferred to every $Y$ by continuity, whatever the window length; the increments behave like a random walk (step variance $0.75$) with a correlation length $\asymp Y^{1/3}$, and controlling the maximum of that walk over a window is exactly the moment (or sub-Gaussian) statement of Theorem E. Short windows do not lower the order of the moment: the union bound in Theorem E runs over the $Y$ integers of a dyadic block regardless of the window, so the sixth moment is still what is needed; and the short-window moments are not easier: a window of length $Y^{1/3+\varepsilon}$ in $Y$ is an $R$-window $H = Y^{-1/6+\varepsilon} < 1$, below the resolution of the depth phases of the typical direction (which move by $Y^{-1/3}H_Y = Y^\varepsilon$ only), so the cluster large sieve's frequency cells of length $1/H > 1$ cover the whole frequency range and the off-diagonal is the full pair sum: degenerate, nothing gained.
- **New structural facts (computed):** the hull count along consecutive $Y$ is a random walk of step variance $0.75$ with correlation length $0.3$–$0.5\,Y^{1/3}$, carrying a coherent quasi-periodic component from the small-$n$ top-of-band directions (periods $1$–$4\,Y^{1/3}$, two thirds of the variance); window means reach $\mu$ to $1$ % at $3\,Y^{1/3}$; the window length needed by the proof is $\sqrt Y$ for the floor-coupled modular coordinate and would be $Y^{1/3+\varepsilon}$ for a depth-only indicator; which one the mean actually needs is open and not decidable at $Y = 10^9$.
