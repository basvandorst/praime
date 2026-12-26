# gapH143: the registered Gaussian test of K_6 extended to Y_0 = 10^11 and 10^12 (loops 925-928, 26 Dec 2026)

Convention of h100/tails.py: band $z = Y^{0.41} < a \le \sqrt Y$, lower hull of $(a, \lfloor Y/a\rfloor + 1)$; $Y$ uniform (seed $100 + $ digits of $Y_0$) in $[Y_0, Y_0 + 2\sqrt{Y_0}H]$, $H = 100$; $T = Y_0^{1/6}$; $u = (V - \bar V)/\mathrm{sd}$. Hull count by the accelerated walk of h121m (`accel_walk.next_vertex`) started at $x_0 = \lfloor Y^{0.41}\rfloor + 1$; verified against the monotone chain at three $Y$ near $10^{11}$ ($7364, 7283, 7227$: identical, `check_1e11.log`). Prediction registered before the runs: `PREDICTION.txt`, sha256 in `REGISTERED.sha256` (00:33 UTC). Runs: `tails_big.py 1e11 600` (32 s), `tails_big.py 1e12 300` (31 s); data `tails_100000000000.json`, `tails_1000000000000.json`; the five-scale table `trend.json`.

## 1. Results (computed)

| $Y_0$ | $n$ | $\mathrm{Var}/T^2$ | $\mathrm{Var}/(T^2\ln(A/z))$ | $\mathrm{Var}/(T^2\ln^2(A/z))$ | kurtosis | $M_6/\mathrm{sd}^6$ | $\max\lvert u\rvert$ | mean$/\mu$ |
|---|---|---|---|---|---|---|---|---|
| $10^8$ (h100) | 2000 | 0.263 | 0.159 | 0.0958 | 3.10 | 16.3 | 4.07 | 1.0095 |
| $10^9$ (h100) | 2000 | 0.332 | 0.178 | 0.0955 | 2.89 | 13.8 | 3.75 | 1.0031 |
| $10^{10}$ (h100) | 2000 | 0.409 | 0.197 | 0.0953 | 2.89 | 13.9 | 3.42 | 1.0012 |
| $10^{11}$ (new) | 600 | $0.506 \pm 0.033$ | 0.222 | 0.0974 | 3.43 | 23.5 | 4.15 | 1.0008 |
| $10^{12}$ (new) | 300 | $0.636 \pm 0.047$ | 0.256 | 0.1029 | 2.69 | 10.7 | 2.95 | 1.0003 |

($\ln(A/z) = 0.09\ln Y_0$ for this band; $\pm$ = bootstrap standard error; sampling standard errors of the kurtosis are $0.20$ at $n = 600$ and $0.28$ at $n = 300$, of $M_6/\mathrm{sd}^6$ about $4$ and $6$.)

## 2. Registered verdicts

- K1 (kurtosis in $[2.7, 3.3]$): **fails at both scales**, in opposite directions ($3.43$, $2.2$ s.e. high; $2.69$, at the edge). K3 ($M_6/\mathrm{sd}^6 \in [11, 19]$): **fails at both scales**, again in opposite directions ($23.5$, $2$ s.e. high; $10.7$, $0.7$ s.e. low). Taken together the two scales are consistent with Gaussian tails plus sampling noise at $n = 600$ and $300$; by the pass rule the tail test is **inconclusive** at this sample size, not a failure. K2 ($\max\lvert u\rvert \le 4.5$): **holds** ($4.15$, $2.95$). K5 (mean$/\mu$ in the predicted ranges): **holds** ($1.0008$, $1.0003$; the finite-size excess keeps decaying).
- K4 ($\mathrm{Var}/T^2 \in [0.25, 0.45]$): **fails at both scales** ($0.506$, $0.636$), and this is not noise: $\mathrm{Var}/T^2$ grows monotonically across the five scales, $0.263 \to 0.636$.

## 3. The variance law (computed; the finding of this fork)

$\mathrm{Var}(V)/(T^2\ln^2(A/z)) = 0.0958, 0.0955, 0.0953, 0.0974, 0.1029$ across $10^8$–$10^{12}$: constant within the sampling errors ($8$ % relative at $n = 300$). So in this band
$$\mathrm{Var}\,V \approx 0.096\,T^2\ln^2(A/z),\qquad \frac{\mathrm{sd}\,V}{\mu} = \frac{\sqrt{0.096}}{c'}\,\frac1T = \frac{0.447}{T},$$
not $\mathrm{Var} \asymp T^2$ (as the h100 prediction K4 assumed) and not $\mathrm{Var} \asymp T^2\ln(A/z)$ (what independent octaves would give). The relative fluctuation $0.45/T$ is independent of the band's logarithmic length: the fluctuation is coherent across the band, as the long-period channel of sections 163, 168 (few small-norm directions, one chord-length oscillation felt everywhere) implies. Cross-check on the locator band $z = Y^{1/3}$ from h117's windows of 2000 consecutive $Y$: measured $\mathrm{sd}/T = 1.01, 1.48, 0.98$ at $10^8, 10^9, 10^{10}$ against the law's $\sqrt{0.096}\ln(A/z) = 0.95, 1.07, 1.19$ (consecutive windows carry drift; rough agreement, not a test). Label: computed, one band, five scales, one fit constant; a derivation is open (candidate: the response law of section 168 summed over the coherent small-$n$ directions).

## 4. What the trend means for K_6 (derived)

Theorem E (sections 133–134) needs $\mathbb E_W(V - \mathbb E_WV)^6 \le K_6T^6\ln^{5 - \varepsilon}(A/z)$, so that the exceptional count per dyadic block, $K_6(2/\delta c')^6\ln^{-1-\varepsilon}$, is summable. If $\mathrm{sd}^2 \asymp 0.096\,T^2\ln^2(A/z)$ with Gaussian tails, then $M_6 \approx 15\cdot0.096^3\,T^6\ln^6(A/z) = 0.013\,T^6\ln^6(A/z)$, which exceeds the allowed $T^6\ln^{5-\varepsilon}$ by a factor $\ln^{1+\varepsilon}(A/z)$: **K_6 as normalised in Theorem E is asymptotically false under the measured variance law** (numerically harmless up to $10^{12}$, where $0.013\ln(A/z) \approx 0.04$, but the hypothesis must not be stated with a constant $K_6$). The sixth-moment ratios themselves show no growth ($16.3, 13.8, 13.9, 23.5, 10.7$, all within noise of $15$), so the tails are Gaussian at the measured scale; the problem is only the normalisation of the scale. The repair is immediate and stronger: a sub-Gaussian hypothesis with the right scale, $\Pr(|V - \mu| > \delta\mu) \le 2\exp(-c\,\delta^2\mu^2/(T^2\ln^2(A/z))) = 2\exp(-c'\,\delta^2T^2)$ with $c' = c\,c'^2/0.096$, gives exceptions per dyadic block $\ll T^6e^{-c\delta^2T^2}$, summable with room to spare; equivalently, a $2k$-th moment bound $M_{2k} \le K_{2k}T^{2k}\ln^{2k}(A/z)$ for any fixed $k \ge 4$ (then exceptions per block $\ll K_{2k}(2/\delta c')^{2k}T^{6-2k}$, summable). So: Theorem E should be restated with the eighth moment at the scale $T\ln(A/z)$ (or with a sub-Gaussian tail at that scale); the sixth moment at the stated scale is the wrong hypothesis. Section 133's "SC** at order six" reduction then becomes an order-eight statement at the scale $T\ln$. This is a correction to sections 133–134, to be recorded by the main session.

## 5. Files
`PREDICTION.txt`, `REGISTERED.sha256`, `tails_big.py`, `accel_walk.py` (copy of h121m), `check_1e11.log`, `run_1e11.log`, `run_1e12.log`, `tails_100000000000.json`, `tails_1000000000000.json`, `trend.json`.
