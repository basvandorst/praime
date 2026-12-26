# h187: the rank-two first spacing problem for the family $hY/x + RY/x^2$

Fork h187, loops 1148–1155, 26 Dec 2026. Inputs: GAP_25DEC.md sections 197, 200, 225; gap/h185/NOTE.md (whole); gap/h168/NOTE.md, gap/h170/REPORT.md. Scripts: `spacing2.py` (direct pair count by sorting against the closed-form count; the inflation factor over 60 intervals of the block), `spacing.json`.

## 0. Result

The first spacing problem of Huxley's method, posed for the two-parameter family, is the rank-one problem inflated by a **constant** (in $\varepsilon$, independent of $Y$ and $X$), not by a power of $Y$. Exactly: with $m = \delta/(2\gamma_I)$ the cluster size and $|B| = (2N+1)(2N^{\prime}+1)$,
$$N_1^{(2)}(I;\delta) \le |B|(2m+1)\Big[1 + 2\sum_{\Delta h \ne 0}\Big(1 - \frac{|\Delta h|}{2N+1}\Big)\mathbf 1\big[\|\Delta hL_I\| \le 4N^{\prime}\gamma_I + \delta\big]\Big]$$
(Lemma A, proved, elementary), and on average over $L_I$ (or over the intervals of a block, since $L_I = Y/x_I^2$ sweeps at least $0.75$ of a period) the bracket is $1 + 8NN^{\prime}\gamma + 8N\delta = 1 + 28.6/\varepsilon^2 + 8N/M^{\prime}$, with $8NN^{\prime}\gamma = 12K_0N^2\gamma = 28.6/\varepsilon^2$ scale-free. Measured at $Y = 10^{12}$, $X = 10^6$, $\varepsilon = 0.25$ ($N = 578$, $N^{\prime} = 99\,245$): bracket $59$–$445$ over $60$ intervals, mean $173$, median $138$ (prediction with the $\Delta R$-weights $460$, upper bound $920$). The factor $2m+1$ is the within-cluster coincidence, which h185 Section 3 removes on average by Parseval along the $L_I$ sweep. So the first spacing problem is not where the rank-two program fails; h185's factor $\tau M^{\prime} \approx 2.5Y^{1/9}\varepsilon^{-2/3}$ compared the rank-two off-diagonal with the rank-one off-diagonal $4N\delta < 1$, which is below the diagonal anyway; against the diagonal the inflation is $O(1/\varepsilon^2)$. The second spacing problem (stationary points displaced by $R/h$) remains the open count, and the ceiling $X \le Y^{4/9}$ of h185 Section 5 is untouched. Conditional yield unchanged: $\eta < 77/1017 = 0.0757$.

## 1. Objects (as in h185 Section 1)

Block $X < x \le 2X$; $\gamma = Y/X^3$; $K_0 = 1.1447\gamma^{-1/3}$; $\rho = 0.6925\gamma^{1/3}$; $N = 1/(\varepsilon\rho)$; $N^{\prime} = 1.5K_0N$; $|B| = (2N+1)(2N^{\prime}+1)$. Huxley interval $I$ around $x_I$ of length $M^{\prime} = (x_I/(6h\gamma_I))^{1/3}$ (here taken at $h = 1$ for one tolerance $\delta = 1/M^{\prime}$; per-$h$ tolerances change constants only). First-derivative coordinate of $\nu = (h, R)$ on $I$: $\theta_I(\nu) = hL_I + 2R\gamma_I \bmod 1$, $L_I = Y/x_I^2$, $\gamma_I = Y/x_I^3$. Cluster size $m = \delta/(2\gamma_I)$.

Numbers at $Y = 10^{12}$, $X = 10^6$, $x_I = 1.3\cdot10^6$: $L_I = 0.5917$, $\gamma_I = 4.55\cdot10^{-7}$, $M^{\prime} = 5503$, $\delta = 1.82\cdot10^{-4}$, $m = 200$; $K_0 = 114.5$; realistic box $N = 578$, $N^{\prime} = 99\,245$, $4N^{\prime}\gamma = 0.40$.

## 2. Lemma A (rank-two first spacing count, pairs) — proved

Definition. $N_1^{(2)}(I;\delta) = \#\{(\nu, \nu^{\prime}) \in B^2 : \|\theta_I(\nu) - \theta_I(\nu^{\prime})\| \le \delta\}$ (ordered pairs, diagonal included).

Identity (exact): writing $\Delta h = h - h^{\prime}$, $\Delta R = R - R^{\prime}$ and $\mathrm{mult}(\Delta h, \Delta R) = (2N+1-|\Delta h|)(2N^{\prime}+1-|\Delta R|)$,
$$N_1^{(2)} = \sum_{|\Delta h| \le 2N}\ \sum_{|\Delta R| \le 2N^{\prime}}\mathrm{mult}(\Delta h, \Delta R)\,\mathbf 1\big[\|\Delta hL_I + 2\Delta R\gamma_I\| \le \delta\big].$$
Checked: direct count by sorting the $|B| = 1\,112\,697$ frequencies of the test box ($N = 40$, $N^{\prime} = 6868$) and the identity agree exactly, $631\,427\,595$ (`spacing.json`, `test`).

Bound. Fix $\Delta h$ and put $u = \Delta hL_I \bmod 1 \in (-1/2, 1/2]$. The condition $\|u + 2\Delta R\gamma_I\| \le \delta$ means $2\Delta R\gamma_I \in [k - u - \delta, k - u + \delta]$ for some integer $k$; for each $k$ the admissible $\Delta R$ form an interval of length $\delta/\gamma_I = 2m$, i.e. at most $2m+1$ integers, and since $|2\Delta R\gamma_I| \le 4N^{\prime}\gamma_I$, only $k$ with $|k - u| \le 4N^{\prime}\gamma_I + \delta$ occur: for $4N^{\prime}\gamma_I + \delta < 1/2$ at most one $k$, and it exists only if $\|u\| = \|\Delta hL_I\| \le 4N^{\prime}\gamma_I + \delta$; in general at most $2$ values of $k$. With $\mathrm{mult} \le (2N+1-|\Delta h|)(2N^{\prime}+1)$:
$$N_1^{(2)} \le (2N+1)(2N^{\prime}+1)(2m+1) + 2\sum_{\Delta h \ne 0}(2N+1-|\Delta h|)(2N^{\prime}+1)(2m+1)\,\mathbf 1[\|\Delta hL_I\| \le 4N^{\prime}\gamma_I + \delta],$$
which is the display of Section 0. (For $\Delta h = 0$ the admissible $\Delta R$ are $|\Delta R| \le m$, exactly the cluster diagonal.) $\square$

Average. If $L_I$ is uniform modulo $1$, $\mathbb P(\|\Delta hL_I\| \le \tau) = 2\tau$ for every $\Delta h \ne 0$ and $\sum_{\Delta h \ne 0}(1 - |\Delta h|/(2N+1)) = 2N$, so the expected bracket is $1 + 2 \cdot 2N \cdot 2\tau = 1 + 8N\tau$ with $\tau = 4N^{\prime}\gamma + \delta$: $1 + 32NN^{\prime}\gamma + 8N\delta$ for the upper bound; with the true $\Delta R$-multiplicity $(2N^{\prime}+1-|\Delta R_0|)$, $|\Delta R_0| = \|u\|/(2\gamma)$, averaging to one half, and one $k$, the expected count is $1 + 8NN^{\prime}\gamma + \dots$. Scale-free: $8NN^{\prime}\gamma = 12K_0N^2\gamma = 12 \cdot 1.1447\gamma^{-1/3}\gamma/(\varepsilon^2 \cdot 0.4796\gamma^{2/3}) = 28.6/\varepsilon^2$. The term $8N\delta = 8N/M^{\prime}$ is the rank-one off-diagonal, $0.84$ at the top of the band.

The actual sequence $L_I = Y/x_I^2$: over a block it is monotone and sweeps $0.75Y/X^2 \ge 0.75$ of a period, so the average over intervals of $\mathbf 1[\|\Delta hL_I\| \le \tau]$ is $2\tau(1 + O(1/(\tau \cdot \#I)))$ for each fixed $\Delta h$ as long as $\Delta h \cdot 0.75Y/X^2 \ge 1$ (the multiples $\Delta hL_I$ sweep at least once): true for all $\Delta h \ge 2$ on the band, and for $\Delta h = 1$ at the top the sweep is $0.75$ of a period, a constant. So the average over the intervals of a block of the bracket is $1 + O(1/\varepsilon^2)$ with no Diophantine spikes: the spikes (intervals where $L_I$ is near $a/q$ with small $q$) are inside the average, which is exact for each $\Delta h$ separately. Label: proved for the uniform average; derived for the block average (the sweep argument).

Measured (realistic box, $60$ intervals $x_I \in [1.01X, 1.98X]$): bracket $\min 59$, median $138$, mean $173$, $\max 445$; the admissible $\Delta h$ per interval are $0.3$–$0.5$ of all $|\Delta h| \le 2N$, as $2\tau = 0.8$ predicts in order. The mean is $0.38$ of the weighted prediction $460$; the difference is the $\Delta R$-edge weights and the non-uniform $u$ for small $\Delta h$; the order $10^2$ and the absence of any $Y$-dependence are what matter.

Test box: bracket $1.43$ against the prediction $1 + 8NN^{\prime}\gamma = 2.0$; $4$ admissible $\Delta h$ out of $160$, exactly the expected $160 \cdot 2\tau = 4.0$.

## 3. The other coordinates and the quadruple form (derived)

Second coordinate (quadratic coefficient, tolerance $1/M^{\prime 2}$): $h\gamma_I + 3R\gamma_I/x_I$; the $R$-part over the box is at most $2.3\varepsilon^{-1}h^{-2/3}$ tolerance units at the top of the band (h185 Section 2), a bounded number: the coincidence condition in coordinate $2$ is relaxed by a constant factor, multiplying the count by $O(1 + 2.3/\varepsilon)$. Third coordinate: the $R$-part is $O(R\gamma/x^2) \cdot M^{\prime 3} \ll 1$, nothing changes. Quadruples $\nu_1 + \nu_2 - \nu_3 - \nu_4$ (Huxley's form after the Cauchy–Schwarz step): the same analysis with $|\Delta h| \le 4N$, $|\Delta R| \le 4N^{\prime}$ gives the bracket $1 + 4 \cdot 8NN^{\prime}\gamma + \dots$, again a constant. Label: derived.

## 4. What enters the method, and the bookkeeping (recalled; confidence stated)

Recalled (Huxley, *Area, Lattice Points and Exponential Sums*, 1996, Part III, and *Exponential sums and lattice points III*, 2003; no web): the discrete Hardy–Littlewood method bounds $\sum_{h \sim H}\big|\sum_{x \sim M}e(hTF(x/M))\big|$ by splitting $x$ into intervals $I$ of length $M^{\prime}$, approximating the phase on $I$ by a quadratic with rational coefficient $a/q$, applying Poisson summation on each interval (the "second spacing problem" concerns the resulting rational approximations across intervals), and a large-sieve/Hölder step over the pairs $(h, I)$ whose cost is controlled by the "first spacing problem", the count of near-coincident coefficient vectors $h\mathbf c_I$ at the tolerances $(1/M^{\prime}, 1/M^{\prime 2}, 1/M^{\prime 3})$. The first spacing count is shown to be $\ll$ its diagonal times logarithms under the conditions of the theorem (confidence $0.7$ that this is the form of the result; the exact exponents $K = 131/208$ and the conditions I cannot reproduce). Both counts enter the final bound through a fractional power (in the standard form of the method as I recall it, through a fourth root after two Cauchy–Schwarz steps; confidence $0.6$).

Rank two, with Lemma A and h185 Section 3: the first spacing count is $N_1^{(1)}\cdot C_1(\varepsilon)$ with $C_1(\varepsilon) \le 1 + 57/\varepsilon^2$ (upper bound), measured $60$–$450$ at $\varepsilon = 0.25$, after the cluster factor $2m+1$ is absorbed by the $\ell^2$ cluster weights $W(h, c, I)$ averaged over $I$. Entering at the fourth root this costs a factor $C_1^{1/4} \approx 3$–$5$: a constant, acceptable since the requirement is $\le \varepsilon \cdot 0.69Y^{1/3}$ with $\varepsilon$ a fixed small constant and $Y \to \infty$ (the loss is $\varepsilon^{-1/2}$ against the $\varepsilon$ on the right: the optimisation of $\varepsilon$ moves by a constant, not by a power).

Resulting exponent (conditional, heuristic in the transfer of Huxley's averaged exponent to a per-frequency saving, as in h185 Section 5.4): if the rank-one second spacing bound transfers with a constant, the method gives $|T| \ll C(\varepsilon)\,K_0 X^{131/208}$ at the top scale, and the range formula $\eta < (1 - l)/(3(1 + l))$ with $l = 131/208$ gives
$$\eta^{\ast} = \frac{77/208}{3 \cdot 339/208} = \frac{77}{1017} = 0.0757,\qquad X \le Y^{0.409},$$
$45$ % of the band in log measure; the same number as h185 Section 5.4, now with the first spacing problem settled up to constants. The ceiling $X \le Y^{4/9}$ (h185 Section 5: every frequency-by-frequency bound pays $K_0X^{1/2}$ by the scale-free $\ell^p$ profile) is unchanged and is above $Y^{0.409}$, so it does not bind here.

## 5. Status and the conditional theorem

- Lemma A (rank-two first spacing count for pairs, with the explicit bracket): **proved**, elementary; identity checked against a direct count exactly.
- Average of the bracket over intervals: $1 + O(1/\varepsilon^2)$, scale-free: proved for a uniform $L_I$, derived for the block (sweep argument); measured mean $173$ at $\varepsilon = 0.25$.
- Coordinates 2–3 and the quadruple form: constant inflation, derived.
- Removal of the cluster factor $2m+1$: h185 Section 3 (derived there; the condition that $L_I$ sweeps a period holds on the band).
- Second spacing problem for the displaced stationary points: open (stated in h185 Section 4).
- Transfer of Huxley's assembly and of the averaged exponent: recalled, confidence $0.6$–$0.7$; heuristic.

Conditional theorem (statement, no claim). *Assume (i) the rank-one second spacing bound of Huxley's method holds for the family of stationary points displaced by $R_c/h$ with a constant loss, and (ii) the assembly of the method transfers with $\ell^2$ cluster weights (h185 Section 3). Then, for every integer $Y$, the block law of Theorem K holds for $X = Y^{1/3 + \eta}$ with $\eta < 77/1017 = 0.0757$, i.e. the exact vertex-law constant at every $Y$ on $45$ % of the band in log measure, with no exponent pair.* What this note adds: hypothesis (i) is now the only counting problem left; the first spacing problem is settled up to the constant $C_1(\varepsilon) \le 1 + 57/\varepsilon^2$.

Not in scope, noted: the top third of the band is untouched by any of this (h185 Section 5.3); Theorem N (section 216) remains the statement for 48.
