# Is the Linnik tail Hardy–Littlewood to all orders? $\varepsilon_3, \varepsilon_4$ from the HL sieve model (22 December 2026)

Follow-up to [DEEPEN_21DEC.md](DEEPEN_21DEC.md) (the fourth and fifth cumulant close the tail; open: whether HL gives them) and to the $q = 3$ finding of [x33_fq_cluster/TRIPLE_21DEC.md](../x33_fq_cluster/TRIPLE_21DEC.md) (a connected four-point term $\varphi_4 = 0.044$ of Poisson remains after HL). Post hoc. Code: [`hl4.c`](hl4.c) (bins.c's pooling on the true primes, `D0 = 0`, or on hlmodel.c's sieve model at level `D0`), [`hl4.py`](hl4.py); data `hl4_t{13,15,17}.txt` (true), `hl4_m{D}_{D0}_s{seed}.txt` (model). `hl4 13 5 0 0` reproduces [`bins_13.txt`](bins_13.txt) byte for byte (its first 189 lines, $J = 5$).

## 1. The HL prediction for the class cumulants (the exact finite formula)

Class $a$ of a prime modulus $m$ of degree $D$; $F_k(a) = \{f \equiv a \bmod m,\ \deg f = k\}$, $|F_k(a)| = 2^{k-D}$; $T = \sum_{D \le k \le n}\sum_{f \in F_k(a)} X_f$ with $X_f = 1[f \text{ irreducible}]$. The $r$-th cumulant is $\kappa_r(T) = \sum_{f_1, \dots, f_r} \kappa(X_{f_1}, \dots, X_{f_r})$ over all $r$-tuples; tuples with repeated entries reduce to lower-order joint cumulants ($X_f^2 = X_f$) and give the binomial part, so the excess $\varepsilon_r = (\kappa_r - \kappa_r^{\mathrm{bin}})/\kappa_1$ is carried by tuples of distinct points, $\kappa(X_{f_1}, \dots, X_{f_r}) = \sum_{\pi} (-1)^{|\pi|-1}(|\pi|-1)! \prod_{B \in \pi} \mathbb{E}\big[\prod_{i \in B} X_{f_i}\big]$ (sum over set partitions). Hardy–Littlewood at level $D_0$ says, for distinct $f_i$,

$$\mathbb{E}\Big[\prod_{i \in B} X_{f_i}\Big] = \prod_{i \in B} p_{k_i} \cdot 1\big[\text{every } f_i \text{ has no irreducible factor of degree} \le D_0\big], \qquad p_k = \frac{I(k)}{\#\{\text{$D_0$-rough of degree } k\}},$$

whose average over the tuples of a class is $\prod_i \delta_{k_i} \prod_{\deg P \le D_0} \frac{1 - \nu_P(B)/|P|}{(1 - 1/|P|)^{|B|}}$, the singular series truncated at $D_0$, with the exact tuple combinatorics of the class (at $k - D < \deg P$ the residues of $F_k(a)$ mod $P$ are not equidistributed, which is why the per-class means $\lambda_g$ differ and why no closed product over $P$ replaces the sum over tuples). The sieve model of hlmodel.c realises this expectation exactly: it keeps every $D_0$-rough polynomial of degree $k \ge D$ independently with probability $p_k$. So the seed average of its pooled cumulants **is** the finite HL$_{D_0}$ formula, evaluated by Monte Carlo, and the full HL prediction is the limit $D_0 \to \infty$. A level $D_0$ is a pure model only when $2 D_0 < D$ (otherwise the model's degree-$D$ set is the true primes); the usable levels are $D_0 \le 5$ at $D = 13$, $\le 6$ at $D = 15$, $\le 7$ at $D = 17$. Status: proved (the identity between model and formula), computed (the values).

## 2. Results (pooled by $\lambda_g$-bins as in bins.c; all prime moduli; $J = 5$)

$\varepsilon_3$ and $\varepsilon_4$ at $j = n - D = 3, 4, 5$; two seeds at the top level give the Monte Carlo spread.

| $D$ | source | $\varepsilon_3$ ($j = 3, 4, 5$) | $\varepsilon_4$ ($j = 3, 4, 5$) |
|---|---|---|---|
| 15 | true primes | .0220 .0344 .0492 | .0499 .0792 .1086 |
| 15 | HL$_4$ | .0202 .0264 .0309 | .0483 .0657 .0796 |
| 15 | HL$_5$ | .0210 .0310 .0414 | .0491 .0740 .0980 |
| 15 | HL$_6$ (2 seeds) | .0218/.0211 .0329/.0328 .0450/.0454 | .0502/.0484 .0775/.0770 .1041/.1037 |
| 17 | true primes | .0112 .0211 .0334 | .0294 .0570 .0889 |
| 17 | HL$_4$ | .0085 .0135 .0168 | .0228 .0388 .0515 |
| 17 | HL$_5$ | .0102 .0181 .0260 | .0271 .0503 .0734 |
| 17 | HL$_6$ | .0107 .0197 .0299 | .0284 .0541 .0816 |
| 17 | HL$_7$ (2 seeds) | .0109/.0110 .0205/.0206 .0317/.0320 | .0288/.0291 .0557/.0559 .0854/.0861 |
| 17 | HL$_8$ (degree 17 exact) | .0110 .0208 .0327 | .0291 .0565 .0874 |

($D = 13$, levels 3–5, is in the data; its levels are too low for an extrapolation.) The increments per sieve level fall geometrically: at $D = 17$, $j = 5$, $\varepsilon_4$ gains $.0219, .0082, .0041$ for $D_0 = 4 \to 5 \to 6 \to 7$ (ratios $0.37, 0.50$), $\varepsilon_3$ gains $.0092, .0039, .0019$ (ratios $0.42, 0.49$); at $D = 15$ the ratios are $0.32$–$0.41$. Summing the tail of a geometric series with ratio $0.35$–$0.5$:

| $D$, $j$ | $\varepsilon_3$: HL$_\infty$ vs true | share | $\varepsilon_4$: HL$_\infty$ vs true | share |
|---|---|---|---|---|
| 15, 4 | $.0342 \pm .0008$ vs $.0344$ | $0.99 \pm .03$ | $.0794 \pm .0012$ vs $.0792$ | $1.00 \pm .02$ |
| 15, 5 | $.0473 \pm .0012$ vs $.0492$ | $0.96 \pm .03$ | $.1067 \pm .0015$ vs $.1086$ | $0.98 \pm .02$ |
| 17, 4 | $.0214 \pm .0005$ vs $.0211$ | $1.01 \pm .03$ | $.0573 \pm .0008$ vs $.0570$ | $1.01 \pm .02$ |
| 17, 5 | $.0335 \pm .0010$ vs $.0334$ | $1.00 \pm .03$ | $.0898 \pm .0020$ vs $.0889$ | $1.01 \pm .02$ |

(Errors: seed spread plus half the extrapolated tail.) The ratio $\varepsilon_4/\varepsilon_3$ is reproduced as well, and is not a constant: $2.21$ (true) vs $2.30$ (HL$_6$) at $D = 15$, $2.66$ vs $2.69$ at $D = 17$, $j = 5$.

## 3. Comparison of the two rings

| | $\mathbb{F}_2[t]$, Linnik class counts (this note) | $\mathbb{F}_3[t]$, shifted 4-tuples (TRIPLE_21DEC) |
|---|---|---|
| statistic | cumulants of $T_n(a)$ over classes, $D = 15, 17$ | $A_4$ over shifts of degree $< n$, $n = 7, 9$ |
| HL share of the connected 3-point term | $97 \pm 3$ % | pinned by pair data (identity) |
| HL share of the connected 4-point term | $99 \pm 2$ % | $\varphi_4 = +0.044$ of Poisson remains |
| remainder, Poisson units | $\le 0.003$ (upper bound from the error) | $0.044$; residual after triples $0.027$ |

A connected remainder of the $q = 3$ size ($0.027$–$0.044$ of Poisson) would appear here as an $\varepsilon_4$ gap of $0.03$–$0.04$; the measured gap is $0.000 \pm 0.002$. The numerology $1/(q(q-1))^2$ of x33's DEEPEN would give $0.25$ at $q = 2$: excluded a hundredfold. Caveats: the two statistics weight the shift configurations differently (class counts average over all tuples inside a class, the $q = 3$ residual was measured per shift), the extrapolation in $D_0$ is geometric, not proved, and $D = 17$ is the largest degree run.

## Verdict

- The excess cumulants of the Linnik class counts in $\mathbb{F}_2[t]$ are Hardy–Littlewood: $\varepsilon_3$ to $97 \pm 3$ %, $\varepsilon_4$ to $99 \pm 2$ %, with the model-to-formula identity **proved** and the shares **computed** (geometric extrapolation in the sieve level: **heuristic**). The tail is HL to fourth order; with DEEPEN's closure, EXPERIMENTS.md item 10 needs no mechanism beyond HL.
- No connected four-point remainder of the $\mathbb{F}_3[t]$ kind exists in this $q = 2$ statistic at the $0.3$ % level. The $q = 3$ term $\varphi_4 = 0.044$ is therefore not a general $\mathbb{F}_q[t]$ feature of the irreducibles; it is specific to $q = 3$, to the shifted-tuple statistic, or to both. The next discriminating test is the same shifted-4-tuple statistic at $q = 2$ (odd $n$), with X33's code.
