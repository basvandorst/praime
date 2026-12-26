# gapH138: the pieces of $a(\beta')$ and the range of Theorem K (loops 897–902, fork, 26 Dec 2026)

Setting (h133 Lemma 1, h134 item 3): block $[X, 2X]$, $X = Y^{1/3 + \eta}$, locality scale $R = 2x^{3/2}/\sqrt Y \asymp Y^{3\eta/2}$, window $|k| \le W = 1.5R + 3$, curvature $\gamma = 4/R^2$; heights $y_k = \lfloor\alpha + c_k\rfloor$, $c_k = -k\beta' + k^2\gamma$; $\Phi(\alpha, \beta') = 1[\alpha \ge a(\beta')]$ (one-interval theorem, h134). On a piece where the binding index is $k$, $a = 1 - \{c_k\} = k\beta' + \text{const}$. $P'$ = number of maximal linear pieces of $a$ on $[0, 1)$. Theorem K's assembly (h134 item 5) pays the factor $P'$; its proved range $\eta < 1/103$ uses $P' \ll W^3$.

Files: `pieces.py` (exact $a(\beta')$ by binary search over the sorted jump thresholds, vectorised; binding index; piece count by change of binding index or wrap; binding-offset statistics), `run_small.txt`, `run_big.txt`, `pieces_R*_G*.json`.

## 1. The binding index and $a(\beta')$ as a max (proved)

Fix $\beta'$. Each $y_k$ ($k \ne 0$) rises by $1$ exactly once on $[0, 1)$, at $\alpha_k = 1 - \{c_k\}$ ($\alpha_k = 1$, i.e. never, when $\{c_k\} = 0$). The strict-vertex condition is the conjunction over $i < 0 < j$ of $C_{ij}: |i|\,y_j + j\,y_i \ge 1$, each nondecreasing in $\alpha$. With $v_{ij} = |i|\lfloor c_j\rfloor + j\lfloor c_i\rfloor$ the switch-on point of $C_{ij}$ is
$$\alpha_{ij} = \begin{cases}0 & v_{ij} \ge 1,\\ \min(\alpha_i, \alpha_j) & v_{ij} \le 0,\ v_{ij} + \min(j, |i|) \ge 1,\\ \alpha_i & v_{ij} + j \ge 1 > v_{ij} + |i|,\\ \alpha_j & v_{ij} + |i| \ge 1 > v_{ij} + j,\\ \max(\alpha_i, \alpha_j) & v_{ij} + \max(j, |i|) < 1 \le v_{ij} + j + |i|,\\ 1\ (\text{never}) & v_{ij} + j + |i| < 1,\end{cases}$$
and $a(\beta') = \max_{i < 0 < j}\alpha_{ij}(\beta')$. The binding index $k^\ast$ is the $k$ with $\alpha_k = a$: the last jump needed, and (generically unique) the endpoint of a chord that passes through or below $(0, 0)$ just before the jump. So $a$ is a maximum of sawtooth functions $1 - \{-k\beta' + k^2\gamma\}$ (slope $k$ in $\beta'$, $|k|$ wraps per unit) over a $\beta'$-dependent index set, the set changing only at the wrap points of the $c_k$ ($\sum_{|k| \le W}|k| \asymp W^2$ events). Between two wrap events $a$ is the upper envelope of at most $2W$ lines, hence has at most $2W$ pieces: $P' \ll W^3$. This is the referee's crude bound; I could not prove $P' \ll R^2$ (the Davenport–Schinzel route through the pairwise $\alpha_{ij}$ gives $\asymp W^3$ segments and no gain). **Label: $P' \ll W^3$ proved; nothing better proved.**

## 2. Why the binding offset is $\asymp R^{2/3}$ (derived) and $\mathrm{Var}(a) = \mathbb E|k^\ast|$ (proved given continuity)

The local point set is the lattice near a parabola of curvature $2\gamma$. The lower hull of lattice points under a parabola has edges of lattice direction $(q, p)$ where the slope $-\beta' + 2\gamma k$ is approximated to within $1/q^2$ over an $x$-length on which the slope changes by $2\gamma q$: the edge scale is $2\gamma q \asymp 1/q^2$, i.e. $q \asymp (2\gamma)^{-1/3} = (R^2/8)^{1/3} = R^{2/3}/2$. So the hull neighbours of a typical vertex sit at offsets $\asymp R^{2/3}$, while $R$ itself (Lemma A of h129) is only the *maximal* edge length, attained with the tail probability of Lemma 3.4 of the locator note ($p_k \sim 1.77(k + 1)^{-7/3}$ in lattice units). In band units: $R^{2/3} = 2^{2/3}x/Y^{1/3}$ against the law edge length $\langle\ell\rangle = x/(c'Y^{1/3}) = 1.444\,x/Y^{1/3}$: the same scale (ratio $1.1$). Consistency check against the binding offset (section 3): $\mathbb E|k^\ast| = 0.256\,R^{2/3}$ at all $R$ from $45$ to $2000$, i.e. about one quarter of the typical edge length: the binding chord endpoint is the nearer neighbour at a fraction of an edge.

Since $a$ is continuous across the binding switches (the two sawtooths are equal there) and every wrap of $\alpha_{k^\ast}$ coincides with a switch (after the wrap $\alpha_k \approx 0$ cannot be the maximum), the total variation of $a$ is $\int_0^1|a'(\beta')|\,d\beta' = \int_0^1|k^\ast(\beta')|\,d\beta' = \mathbb E|k^\ast|$ up to the jumps at the finitely many points where $a$ is discontinuous. Measured: $\mathrm{Var}(a) = 3.30, 6.46, 12.96, 16.06, 25.46, 38.7$ against $\mathbb E|k^\ast| = 3.30, 6.63, 13.02, 16.11, 25.59, 40.63$ at $R = 45, 128, 362, 500, 1000, 2000$ (grid $4\cdot10^5$ at the last two; $\mathrm{Var}(a) = 40.1$ at $2000$). So $\mathrm{Var}(a) \approx 0.256\,R^{2/3}$, the number h133 measured ($0.25R^{2/3}$), now with a reason: it is the mean binding offset.

## 3. The exponent of $P'$: $4/3$, not $1.2$ (computed, two grid sizes each)

| $R$ | $W$ | grid $G$ | $P'$ | $P'/R^{4/3}$ | $\mathbb E\lvert k^\ast\rvert$ | $\mathbb E\lvert k^\ast\rvert/R^{2/3}$ | median | max $\lvert k^\ast\rvert$ | share $\lvert k^\ast\rvert > R^{2/3}$ |
|---|---|---|---|---|---|---|---|---|---|
| 45 | 70 | 32000 | 50 | 0.318 | 3.30 | 0.261 | 3 | 8 | 0 |
| 100 | 153 | 32000 / 128000 | 132 / 132 | 0.284 | 5.55 | 0.258 | 5 | 14 | 0 |
| 128 | 195 | 32000 | 275 | 0.428 | 6.63 | 0.261 | 6 | 190 | 0.0013 |
| 362 | 546 | 128000 | 726 | 0.280 | 13.02 | 0.256 | 12 | 34 | 0 |
| 500 | 753 | 256000 | 1114 | 0.281 | 16.11 | 0.256 | 15 | 43 | 0 |
| 1000 | 1503 | 400000 | 2820 | 0.282 | 25.59 | 0.256 | 24 | 1335 | $\le 10^{-4}$ |
| 2000 | 3003 | 100000 / 400000 | 6927 / 7005 | 0.278 | 40.6 | 0.256 | 38 | 2595 | $\le 10^{-3}$ |

Grid convergence: $P'$ changes by $2$ % between $G = 32000$ and $128000$ at $R = 362$, by $1$ % between $64000$ and $256000$ at $R = 500$, by $1$ % between $10^5$ and $4\cdot10^5$ at $R = 1000$, by $1.1$ % at $R = 2000$. Fit over $R = 100$–$2000$: $P' = 0.28\,R^{1.33}$ ($P'/R^{4/3} = 0.284, 0.280, 0.281, 0.282, 0.278$ at $R = 100, 362, 500, 1000, 2000$; the $R = 45$ and $128$ values $0.32$, $0.43$ are small-$R$ effects); the exponent between $362$ and $2000$ is $1.326$. The referee's $1.2$ came from grids of $3000$–$8000$ points at $R = 362$ (undersampled; its "jumps + slope changes" also double counts). **So $P' \asymp R^{4/3}$.** This is exactly the Farey count at the binding scale: the pieces are the $\beta'$-intervals on which the binding best approximation is constant, i.e. Farey intervals of order $Q \asymp R^{2/3}$, whose number is $3Q^2/\pi^2$; with $Q = R^{2/3}$ this is $0.304\,R^{4/3}$, against the measured $0.28\,R^{4/3}$ (effective $Q = 0.96\,R^{2/3}$). The constant and the exponent both fit the Farey reading. Label: $P' \asymp 0.28\,R^{4/3}$ computed; the Farey mechanism derived, not proved.

The binding offset itself is sharply concentrated: median $\approx 0.24\,R^{2/3}$, essentially never above $0.7\,R^{2/3}$ except for a set of measure $\le 10^{-3}$ where $|k^\ast|$ jumps to $\asymp W$ (the configurations where only the far end of the window decides; these contribute the rare long edges of the $k^{-7/3}$ tail). So the slopes of $a$ are $\le 0.7R^{2/3}$ on all but a $10^{-3}$ fraction of the circle.

## 4. Assembly inequality and the range of Theorem K (Task B)

On a piece $J$ with binding $k$, $\Phi = \{Y/x\} + \{c_k(x)\} - \{Y/x + c_k(x)\}$ exactly (carry identity, h134), where $c_k(x) = -kY/x^2 + k^2Y/x^3$ is smooth in $x$; the restriction $x \in \{x : \{Y/x^2\} \in J\}$ is a union of $\asymp Y/X^2 = Y^{1/3 - 2\eta}$ short $x$-intervals and is handled by Vaaler majorants of $1_J$ in the variable $Y/x^2$ (modes $e(jY/x^2)$, which save $Y^{-1/6 + \eta}$ by the first-derivative test, more than needed). Each of the three sawtooth sums over the block is bounded by the one-dimensional Erdős–Turán inequality with the Weyl sums $S_{h, -hk}$, $S_{0, j}$, $S_{h, j - hk}$ of h133 section 3, all with the same saving $Y^{-\delta(\eta) + \varepsilon}$, $\delta = 1/21 + 4\eta/7$ for the pair $(1/6, 2/3)$. Summing over the $P'$ pieces (including those where $\Phi \equiv 0$ or $1$, which cost only the Vaaler term):
$$\Bigl|\sum_{X < x \le 2X}L_x(Y) - N\rho(\gamma)\Bigr| \ll P'\,N\,Y^{-\delta(\eta) + \varepsilon} + N\,Y^{5\eta/2 - \delta(\eta) + \varepsilon}\ (\text{exceptional set, h134 item 1}).$$
The block mean is $N\rho \asymp N Y^{-\eta}$, so a power saving needs $\log_Y P' + \eta < \delta(\eta)$:
- $P' \ll W^3 = Y^{9\eta/2}$ (proved): $\eta < 1/103.5$ (referee);
- $P' \ll R^2 = Y^{3\eta}$ (not proved): $\eta < 1/72$;
- $P' \asymp R^{4/3} = Y^{2\eta}$ (this note, computed to $R = 2000$): $3\eta < 1/21 + 4\eta/7$, $\eta < 7/357 = 1/51$; with Bourgain's pair ($\delta = 0.05499 + 0.567\eta$): $\eta < 0.0226 = 1/44$;
- ceiling under the exponent-pair conjecture ($\delta = 1/6 + \eta/2$): $\eta < 1/15$, $X \le Y^{0.400}$ (the referee's $0.406$ used the exponent $1.2$).

The proved range of Theorem K therefore stays $\eta < 1/103$; the range on the measured piece count is $\eta < 1/51$ (replacing the referee's $1/47$, which rested on an undersampled exponent); the route's conjectural ceiling is $X \le Y^{2/5}$.

## 5. What would prove $P' \ll R^{4/3 + \varepsilon}$

The pieces are indexed by the binding best approximation of the local slope. A proof needs two lemmas: (i) **concentration:** outside a set of $\beta'$ of measure $\ll R^{-c}$, the binding index satisfies $|k^\ast| \le CR^{2/3}$ (measured: share $\le 10^{-3}$ above $0.7R^{2/3}$ at $R \le 2000$); the exceptional set contributes at most its own wrap count $\ll W^2 \cdot$ measure; (ii) **Farey structure:** on the complement, the binding index is a denominator of a best approximation of $\beta'$ of order $\le CR^{2/3}$, so switches happen only at Farey points of order $CR^{2/3}$ and their neighbours: $\ll R^{4/3}$ switches. Lemma (ii) is the hull-of-a-parabola statement that the neighbours of a vertex are convergent denominators of the local slope at the scale where $2\gamma q^3 \asymp 1$; Lemma (i) is the tail of Lemma 3.4 in the locality model. Both are within reach of the vertex manuscript's Section 4 machinery but are not proved here. With them, Theorem K would hold for $\eta < 1/51$ modulo the pair $(1/6, 2/3)$.

## 6. Labels

| statement | label |
|---|---|
| $a(\beta') = \max_{ij}\alpha_{ij}$ with the six-case table; binding index = last needed jump | proved |
| $P' \ll W^3$ | proved (crude) |
| $\mathrm{Var}(a) = \mathbb E\lvert k^\ast\rvert$ | proved given continuity of $a$ at switches; measured equality to $1$ % |
| binding offset $\asymp R^{2/3}$, constant $0.256$ | derived (parabola edge scale $(2\gamma)^{-1/3}$); constant computed |
| $P' \asymp 0.28\,R^{4/3}$ | computed ($R = 45$–$2000$, grid-converged to $1$–$2$ %); Farey mechanism derived |
| Theorem K range $\eta < 1/51$ | conditional on $P' \ll R^{4/3 + \varepsilon}$ |
| Theorem K range $\eta < 1/103$ | proved modulo $(1/6, 2/3)$ (unchanged) |
