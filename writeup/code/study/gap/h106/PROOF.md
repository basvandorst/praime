# gapH106: the same-inverse family is harmless by size (Lemma A, proved); the bulk of the mixed pairs has no smooth parameter (Lemmas B–C); van der Corput gives nothing; the sharp open sub-problem restated (loops 721–726, fork)

Files: `fibres.py` (+ `fibres_1000000000000_20.json`, `fibres_1000000000000_100.json`), `progressions.py` (+ `progressions_1000000000000_20.json`). Notation of [h101](../h101/PROOF.md): directions $v = (q, p')$, $n = qp'$, $\sigma_v = p'/q$, inverse $a = \bar p' \in [1, q)$, mixed mode $k = (0, 1)$ with frequency $\xi_v = 2a\sqrt{\sigma_v}$ and weight $c_v = \hat c_v(0, 1)$; window $r \in [R, R + H]$, $R = \sqrt Y$, $T = Y^{1/6}$; $Y = 10^{12}$, $D = 27\,182$, diagonal $\sum|c_v|^2 = 629.5$. Threshold of (V$'$) for this mode: $(T/H)^{1-\delta}\sum|c_v|^2$ (the brief's "$(T/H)D$" is the same statement in indicator units; for one Fourier mode the diagonal is $0.023\,D$, so the comparison must be made with the mode's own diagonal).

## 1. Lemma A: the same-inverse Farey family is harmless (proved)

**Lemma A.** Let $v = (q, p')$ with inverse $a$, and let $w = (q', p'')$ be a Farey neighbour, $p'q' - p''q = \varepsilon = \pm1$. Then the inverse of $p''$ modulo $q'$ is $a' \equiv -\varepsilon q \pmod{q'}$. Hence $a' = a$ forces $q' \mid q + \varepsilon a$, and the number of same-inverse Farey partners of $v$ is at most $d(q + a) + d(q - a) \ll T^{\varepsilon}$.

*Proof.* Reduce $p'q' - p''q = \varepsilon$ modulo $q'$: $-p''q \equiv \varepsilon$, so $p'' \equiv -\varepsilon\bar q$ and $\overline{p''} \equiv -\varepsilon q \pmod{q'}$. If this equals $a \in [1, q)$ then $q' \mid q + \varepsilon a$, and $0 < q + \varepsilon a < 2q$, so $q'$ is a divisor of one of two positive integers below $2q$. $\square$

Checked: for all 22 984 ordered family pairs at $Y = 10^{12}$ the partner modulus divides $q + a$ or $q - a$ (22 984 of 22 984); the maximal number of partners per direction is 2, the mean $0.85$.

**Corollary A.** The family's trivial bound is $\sum_{\rm fam}2|c_vc_w| \le 2\max_v\#\{\text{partners}\}\cdot\sum_v|c_v|^2 \ll T^{\varepsilon}\sum|c_v|^2$, i.e. of the order of the diagonal and independent of $H$. Against the threshold $(T/H)^{1-\delta}\sum|c_v|^2$ it is a share $\ll (H/T)^{1-\delta}T^{\varepsilon} \to 0$ for every $H = o(T^{1-\varepsilon'})$. Measured: family trivial $443$ ($H = 20$) and $370$ ($H = 100$), i.e. $0.70$ and $0.59$ of the diagonal; $14$ % of the threshold at $H = 20$, $59$ % at $H = 100$ where $T/H = 1$ and (V$'$) has no content.

So the "structured sub-statement" of h101 section 4.5 (cancellation in the family's two-dimensional exponential sum) is **not needed**: the family is below the threshold by the factor $H/T$ without any cancellation. It is also the whole set of pairs with $|M| = c^2$ at small $c$ only in part: the top fibres $|M| = 1, 4, 9, 16, 25, 49$ (4373, 3322, 3886, 2552, 3322, 2383 pairs) are the squares, i.e. same-inverse pairs with $|p'q' - p''q| = c$, not only Farey neighbours; the same divisor argument ($q' \mid cq \pm a\cdot(\ldots)$) bounds them by $\ll T^{\varepsilon}D$ per $c$. The brief's analysis of the family's phase (regimes in $q^2t^{3/2}$ against $R$) is therefore moot; the "doubly subcritical corner" is $O(T)$ pairs against a diagonal of $\asymp D = T^2$ terms, harmless as the brief itself concluded.

## 2. Lemma B: fibre structure of the bulk (proved; counts computed)

Near-resonant mixed pairs at $H = 20$: 194 326 ($1.43\,(T/H)D$ in direction units; trivial bound $5308 = 1.69\times$ the threshold $3147$); at $H = 100$: 112 925 (trivial $5.3\times$ the threshold $629$). Distinct $|M|$: 12 293 ($H = 20$), 1825 ($H = 100$); median $|M|$ 157 and 31; $|M| \le 100$ holds 87 338 and 84 915 pairs; the largest $|M|$ is 87 903. The phase $R\,\Delta\xi$ at the window's start is $10^3$–$4\cdot10^4$ turns (deciles $1002$, $6988$, $41\,790$ at $H = 20$); over the window it moves by $H\Delta\xi \le 1$, so every near-resonant pair contributes a **fixed** sign over the whole window (the 16 values of $R$ in h101 and here average nothing: the fibre sums have $S_{\rm mean} = S_{\rm rms}$).

**Lemma B.** Fix $(q, q', a, a')$ and write $p' = \bar a + jq$, $p'' = \bar a' + j'q'$ ($\bar a$ the inverse of $a$ modulo $q$). Then $M = M_0 + qq'(a^2j - a'^2j')$ with $M_0 = a^2q'\bar a - a'^2q\bar a'$. Hence the fibre $\{M = {\rm const}\}$ inside the key $(q, q', a, a')$ is one arithmetic progression $a^2j - a'^2j' = L$, of step $(qa'^2/g, q'a^2/g)$ in $(p', p'')$, $g = \gcd(a^2, a'^2)$, and of length at most $1 + (n_{\rm hi} - n_{\rm lo})g/(q^2a'^2)$; in particular it has a second member only if $qa' \ll \sqrt{(n_{\rm hi} - n_{\rm lo})g} \approx 134\sqrt g$. For fixed $(q, q', M)$ the admissible $(a, a')$ satisfy one congruence modulo $qq'$, so a fibre $(q, q', M)$ carries $O(1)$ progressions on average. $\square$

Counts ($H = 20$): 136 804 keys $(q, q', a, a', M)$ for 194 326 pairs; $62.1$ % of the pairs are singletons (no second member in their progression); progressions of length $\ge 4$ hold 49 377 pairs (25 %) and have $\max(a, a')$ with deciles $1, 3, 15$: the long progressions are the small-inverse pairs, the family's relatives. Coarse keys $(q, q', M)$: 134 732, $1.44$ pairs per key, $60.6$ % singletons, maximal $121$. At $H = 100$: $40$ % singletons.

## 3. Lemma C: along a progression the phase is supercritical with large second differences (computed; derivative formula derived)

Along a progression the phase $f(u) = 2RM/(qq'S(u))$, $S = a\sqrt{\sigma_v} + a'\sqrt{\sigma_w}$, has
$$f'(u) = -\frac{2RM}{qq'S^2}\Bigl(\frac{a\,a'^2}{2g\sqrt{\sigma_v}} + \frac{a'a^2}{2g\sqrt{\sigma_w}}\Bigr) \asymp \frac{RMaa'}{qq'S^2g}\Bigl(\frac{a'}{\sqrt{\sigma_v}} + \frac{a}{\sqrt{\sigma_w}}\Bigr),$$
since $\sigma_v$ increases by $a'^2/g$ and $\sigma_w$ by $a^2/g$ per step. Measured over the 5470 progressions of length $\ge 4$ (sorted by $p'$): first differences of the phase $18$, $117$, $530$ turns (deciles), second differences $0.43$, $12$, $160$ turns; the fractional parts of the steps are equidistributed (mean $|{\rm frac}| = 0.2496$, Weyl sum $0.003$). So the one-dimensional sums along progressions are in the regime $f'' \gg 1$ per step: the first-derivative test needs $\|f'\|$ bounded away from zero uniformly, which fails pseudo-randomly; the second-derivative test gives $N\sqrt{f''} + 1/\sqrt{f''} \gg N$, nothing; Poisson summation (B-process) produces a dual sum of length $Nf'' \gg N$, worse. **Van der Corput has no regime inside a fibre.**

The two-variable form. Inside one frequency cell $c$ (length $1/H$) and one fibre $M$ the phase is $2RM/(PS)$ with $P = qq' \in [200, 4400]$ (deciles) and $S \in c$ up to the constants; its variation over the cell, $2R|M|/(PS^2H)$, has deciles $1.3$, $9.4$, $35$ turns, and its derivative in the integer $P$, $2R|M|/(P^2S)$, has deciles $0.51$, $8.8$, $83$ turns per unit: in neither variable is the phase slowly varying over the point set, and the weights (which $(q, q', a, a')$ with $qq' = P$ carry a pair of this $M$ in this cell) are determined by the congruence $M \equiv a^2q'\bar a - a'^2q\bar a' \pmod{qq'}$: an arithmetic, Kloosterman-type weight. Groups (cell, $M$) with at least two pairs hold $49$ % of the pairs, the largest has 109.

## 4. The data: the phase form holds with the full saving at $H = 20$ (computed)

Direct cell test, cells of length $1/H$, $\sum_c|A_c|^2$ with $A_c = \sum_{\xi_v \in c}c_ve(R\xi_v)$, mean over 16 values of $R$ in the window (the fluctuation over $R$ is $0.9$ and $2.5$):

| $H$ | cells | directions per cell | $\sum_c\lvert A_c\rvert^2$ | diagonal | ratio | threshold $(T/H)\cdot$diag |
|---|---|---|---|---|---|---|
| 20 | 4756 | 5.7 | $634.6$ | $629.5$ | $1.008$ | $3147$ |
| 100 | 11 365 | 2.4 | $633.5$ | $629.5$ | $1.006$ | $629.5$ |

The off-diagonal part is $+0.8$ % and $+0.6$ % of the diagonal (h101's "$+1$ % bias", here resolved by $|M|$-bin: $-1.8, +3.3, +4.7, +10.1, -15.7, +5.9, +1.0, -1.4$ for the bins $|M| = 1$, $2$–$4$, $5$–$10$, $11$–$30$, $31$–$100$, $101$–$300$, $301$–$1000$, $> 1000$ at $H = 20$, each within $0.4$–$2.2$ times its square-root scale $4$–$8$ and far below its trivial bound $228$–$1142$). Unweighted Weyl sums $|\sum e(R\Delta\xi)|/\sqrt N$ per bin: $0.57, 1.98, 0.82, 1.58, 1.34, 0.84, 0.44, 0.45$ (random expectation $0.89$); the bins $2$–$4$ and $11$–$30$ sit at $2$, a mild structured excess from the long progressions, still square-root size. (V$'$) for the mixed mode holds in the data with the complete saving: the off-diagonal is $o(1)$ of the diagonal, against the allowed $(T/H)^{1-\delta} = 5^{1-\delta}$.

## 5. What is proved and what is open

| statement | label |
|---|---|
| Lemma A: same-inverse Farey partners of $v$ have modulus dividing $q \pm a$; $\ll T^{\varepsilon}$ per direction | proved; 22 984/22 984 |
| Corollary A: the family is $\ll T^{\varepsilon}\times$ diagonal, a share $(H/T)^{1-\delta}T^\varepsilon$ of the threshold; no cancellation needed | proved |
| the "structured sub-statement" of h101 §4.5 is not a bottleneck | proved (Corollary A) |
| Lemma B: fibres are unions of arithmetic progressions in $(p', p'')$ of step $(qa'^2/g, q'a^2/g)$; length $> 1$ only for $qa' \ll 134\sqrt g$; $62$ % singletons | proved; counts computed |
| Lemma C: along progressions $f'' \gg 1$ per step; no van der Corput regime; two-variable form $2RM/(PS)$ with arithmetic weights | derived; measured |
| phase form of $M_R^{\rm hyp}$ at $Y = 10^{12}$: off-diagonal $0.8$ % of the diagonal at $H = 20$ | computed |
| $M_R^{\rm hyp}$ (phase form) | open |

**The sharp open sub-problem, restated.** For a cell $c$ of length $1/H$ and an integer $M \ne 0$, with $\mathcal P_{c,M}$ the set of ordered pairs $(v, w)$ of directions with $\xi_v, \xi_w \in c$ and $a_v^2p'_vq_w - a_w^2p'_wq_v = M$:
$$\Sigma_{c,M}(R) = \sum_{(v,w) \in \mathcal P_{c,M}}c_v\overline{c_w}\,e\Bigl(\frac{2RM}{q_vq_w(a_v\sqrt{\sigma_v} + a_w\sqrt{\sigma_w})}\Bigr), \qquad \sum_c\sum_{M}|\Sigma_{c,M}| \le (T/H)^{1-\delta}\sum_v|c_v|^2 .$$
The pairs of $\mathcal P_{c,M}$ are isolated Diophantine points (no arithmetic progression of length $> 1$ for $62$ % of them, Lemma B) whose phases differ by $\gg 1$ turns with equidistributed fractional parts (Lemma C); the only smooth parameters are $P = q_vq_w$ and $S \in c$, and the multiplicity of $P$ is the Kloosterman-type weight $\#\{(q, q', a, a') : qq' = P,\ M \equiv a^2q'\bar a - a'^2q\bar a' \ (\mathrm{mod}\ qq')\}$. What is needed is the equidistribution of $2RM/(PS) \bmod 1$ over this point set for each $(c, M)$ on average: a sum over the modular hyperbolas $\{(p', \bar p')\}$ of two moduli, of a smooth phase of size $R|M|/(PS) \asymp 10^3$–$10^4$ turns in the inverses, which is far above the modulus and so outside the reach of Weil's completion (the phase is not a function of $\bar p' \bmod q$). The same-$R$ identity $R\xi_v = s_vG_v/2$ (shift times half the depth) shows the problem is the joint equidistribution of (shift, depth) along the cell at the scale $1/R$: nothing in the repository's toolbox (Lemma 5 of the vertex manuscript handles scale $1/q$, not $1/R$) applies. Size of what is open: all of $M_R^{\rm hyp}$ except the family; the data say the answer is yes with the full saving.
