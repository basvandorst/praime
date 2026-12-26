# gapH188: refutation test of the every-$Y$ constant over structured families of $Y$ near $10^9$

Loops 1143–1147. Predictions registered in `PREDICTION.txt` (sha256 in `REGISTERED.sha256`, 08:40:00 UTC) before any computation. Scripts: `fam.py` (families, three-term count, exact $\rho$), `div.py` (divisor regression, full-hull check), `hullcmp.py` (collinear check), `truecmp.py` (true hull count against the model on 180 $Y$). Data: `fam.json`, `div.json`, `hullcmp.json`, `truecmp.json`; logs `fam.log`, `div.log`.

## 1. Setting (computed)

Blocks: A $= (\sqrt Y/2, \sqrt Y]$ (top block of the band), B $= (Y^{0.46}, 2Y^{0.46}]$. $\mu_{\rm block} = c'Y^{1/3}\ln 2 \approx 480$. $\rho(\gamma)$ exact: envelope integral on a $2^{20}$ grid at $31$ values of $\gamma$, interpolated in $\log\gamma$; $\rho/\gamma^{1/3} \in [0.6921, 0.6931]$ over the range (so the asymptotic $c'\gamma^{1/3}$ would be off by at most $0.15$ % of $\sum\rho$, about $0.7$ vertices per block). Families (sizes): F1 random 300, F2 $t^2$ 400, F3 $2t^2$ 400, F4 $t^2 \pm 1$ 400, F5 smooth 227 (multiples of $720720$ and $7$-smooth numbers), F6 $ks^2$ 400, F7 $t^2 + t$ 400, F8 primes 300; families above $400$ subsampled at random.

Two counts of $V$: (i) the three-term form $L_x = (1 - a_x) + \psi(Y/x) - \psi(Y/x - a_x)$, $a_x = 1 - \min_{k \le W}(k^2\gamma_x + \lVert k\beta'_x\rVert)$ with exact $\beta'_x = (Y \bmod x^2)/x^2$ and $\{Y/x\} = (Y \bmod x)/x$ (model count $V_3$); (ii) the true count: lower hull of $(x, \lfloor Y/x\rfloor + 1)$ over the band $x \in (Y^{0.36}, \sqrt Y]$ with collinear points removed, vertices with $x$ in the block ($V_{\rm true}$).

## 2. Model count: results per family (computed; $D_3 = (V_3 - \sum\rho)/\mu_{\rm block}$)

| family | $n$ | A mean | A sd | A min | A max | B mean | B sd | B min | B max |
|---|---|---|---|---|---|---|---|---|---|
| F1 random | 300 | 0.0227 | 0.0181 | $-0.0217$ | 0.0712 | 0.0238 | 0.0188 | $-0.0318$ | 0.0734 |
| F2 $t^2$ | 400 | 0.0177 | 0.0185 | $-0.0376$ | 0.0611 | 0.0171 | 0.0187 | $-0.0465$ | 0.0612 |
| F3 $2t^2$ | 400 | 0.0157 | 0.0189 | $-0.0375$ | 0.0814 | 0.0201 | 0.0177 | $-0.0270$ | 0.0689 |
| F4 $t^2 \pm 1$ | 400 | 0.0149 | 0.0186 | $-0.0271$ | 0.0595 | 0.0149 | 0.0195 | $-0.0353$ | 0.0709 |
| F5 smooth | 227 | $-0.0156$ | 0.0291 | $-0.1022$ | 0.0461 | $-0.0142$ | 0.0282 | $-0.1089$ | 0.0574 |
| F6 $ks^2$ | 400 | 0.0156 | 0.0193 | $-0.0536$ | 0.0734 | 0.0167 | 0.0188 | $-0.0413$ | 0.0775 |
| F7 $t^2 + t$ | 400 | 0.0128 | 0.0199 | $-0.0666$ | 0.0664 | 0.0129 | 0.0191 | $-0.0726$ | 0.0753 |
| F8 primes | 300 | 0.0235 | 0.0190 | $-0.0285$ | 0.0946 | 0.0237 | 0.0187 | $-0.0292$ | 0.0906 |

Global extremes (model): A: $-0.1022$ at $Y = 1014053040 = 2^4\cdot3^3\cdot5\cdot7^2\cdot11\cdot13\cdot67$, $+0.0946$ at the prime $1003001861$; B: $-0.1089$ at $1016215200 = 2^5\cdot3^3\cdot5^2\cdot7\cdot11\cdot13\cdot47$. Regression of $V_3 - \sum\rho$ on the number of divisors of $Y$ in the block: slope $-0.42$ per divisor, correlation $-0.54$ (A), $-0.41$, $-0.53$ (B); the smooth family's shift is fully explained by it (residual $-0.07$).

## 3. The model is biased; the true count shows no family effect (computed)

The three-term count exceeds the true vertex count: on the first three random $Y$, $V_3 - V_{\rm true} = 6, 14, 8, 14, 17, 9$ (block hull and full-band hull agree to $1$–$4$). Collinear points are not the cause (counting them gives $1757$–$1876$ per block). On $60$ random, $60$ smooth and $60$ prime $Y$ (block A):

| family | $D_{\rm true}$ mean | sd | min | max | $D_3$ mean | bias $V_3 - V_{\rm true}$ mean (sd) | divisors in block |
|---|---|---|---|---|---|---|---|
| F1 random | 0.0031 | 0.0180 | $-0.0424$ | 0.0356 | 0.0245 | $10.3$ ($2.9$) | 0.7 |
| F5 smooth | 0.0027 | 0.0198 | $-0.0524$ | 0.0509 | $-0.0150$ | $-8.5$ ($14.2$) | 40.7 |
| F8 primes | 0.0021 | 0.0197 | $-0.0370$ | 0.0759 | 0.0230 | $10.1$ ($3.0$) | 0.0 |

The bias is $+10$ per block for ordinary $Y$ and $-0.48$ per divisor $x \mid Y$ in the block (correlation $-0.96$); with the true count the divisor slope is $+0.04$ (correlation $0.11$): no divisor effect. At a divisor the model's indicator is $0$ ($\alpha = 0 < a$), while the true point $(x, Y/x + 1)$, exactly one above the hyperbola, is a vertex about half the time; the constant $+10$ is a second, unexplained defect of the one-interval model at this $Y$ (about $2$ % of the block's vertices). This is outside my directive; flagged for the parent (sections 171, 206: "three-term form exact").

## 4. Verdicts on the registered predictions

- P1 (max $|D|$ per family $\le 1.5\times$ random max): **holds** for the model count in both blocks (worst ratios $1.43$ A, $1.48$ B, both the smooth family); holds for the true count on the subsample.
- P2 (family means within $2$ standard errors of random): **fails for the model count** (F5 differs by $18$ standard errors, F2–F7 by $4$–$7$; F8 agrees), and **holds for the true count** (means $0.0031$, $0.0027$, $0.0021$ with standard errors $0.0025$). The failure is the model's divisor artefact, not a property of $V$.
- P3 (max $|D| \le 4.5\,{\rm sd}_{\rm F1}$; and below $0.5$): literal form **fails** for the model ($0.109 > 0.082$, driven by the smooth family's shifted mean), **holds** centred ($(0.0946 - 0.023)/0.018 = 4.0$ sd for the prime outlier); for the true count max $|D| = 0.076$ ($4.1$ sd of $0.018$). Max $|D| < 0.5$ by a factor $5$ in every form. Measured sd$(D) = 0.018$, at the bottom of the registered range $0.05$–$0.45$: the per-block fluctuation is $\approx 9$ vertices, far below the $210$ that the coherent reading of the variance law would give.

## 5. Conclusion (computed; label for the parent: refutation test negative)

No structured family of $Y$ near $10^9$ (squares, $t^2 \pm 1$, $2t^2$, $ks^2$, $t^2 + t$, $7$-smooth and highly composite numbers, primes) moves $V - \sum\rho$ by more than $0.11\,\mu_{\rm block}$, and with the true vertex count no family mean differs from random; the per-block fluctuation is $0.018\,\mu_{\rm block}$ with Gaussian tails over $2027$ $Y$. The every-$Y$ constant is not refuted at this scale. Side finding: the three-term (one-interval) count carries a bias of $+10$ vertices per block plus $-0.48$ per divisor of $Y$ in the block at $Y \approx 10^9$, $2$ % of the count, which the earlier forks' "exact" label does not cover; any single-$Y$ statement at the $0.02\,\mu$ level must use the hull count.
