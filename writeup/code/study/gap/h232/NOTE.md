# h232 — the reassembly pattern as a theorem, and the $1/\ell$ sign-bias constant

Registered `PREDICTION.txt` 00:06:52 UTC 27 Dec 2026, addendum `PREDICTION2.txt` 00:22 UTC before the
held-out $10^{13}$ run; `REGISTERED.sha256` covers both. Scales $10^{10}, 10^{12}$ (150 random $Y$ each,
20 % window, seed 2027 — independent of h231's) and the held-out $10^{13}$ (50 $Y$). Reference minimiser
`h213/core.minim`; cross-checked against h224's `minim_mine` at $10^{10}$ and $10^{12}$: identical
fragment counts and $\max|\Delta B| = 0$.

## 1. Objects

Top octave $X < x \le 2X$, $X = \lfloor\sqrt Y\rfloor/2$. With $a_x$ the minimiser offset,
$\psi_x = \{\alpha_x - a_x\} - \tfrac12$, narrow $= \{k_x > 0.44\gamma_x^{-1/6}\}$, runs the maximal
blocks of consecutive narrow $x$, $B_r = \sum_{x\in r}\psi_x$, and a run with exactly one $(k,n,j)$
passage a *fragment*. For a partition of the runs into $A, A^c$:

$$S_A(Y) = \sum_{r\in A}B_r,\quad Q_A(Y) = \sum_{r\in A}B_r^2,\quad
T_A^2 = \frac{\sum_Y S_A^2}{\sum_Y Q_A},\quad w_A = \frac{\sum_Y Q_A}{\sum_Y Q},\quad
P = \frac{\sum_Y S_AS_{A^c}}{\sum_Y Q}.$$

$T_A^2 = 1$ under independent random signs. Bars: 400 bootstrap resamples over $Y$.

**Estimator correspondence (settles an apparent conflict with 274).** The pooled $T^2$ is comparable to
the *square* of 274's per-$Y$ statistic $\mathrm{rms}_Y(S/\sqrt Q)$, not to the statistic itself. On the
same data: per-$Y$ rms (all runs) $= 1.0676, 1.1279, 1.0220$, reproducing 274's $1.0428, 1.0641$ with a
different seed; per-$Y$ rms (fragments) $= 0.5080, 0.3487, 0.2872$ against 274's $0.5222, 0.3902$; and
$0.5080^2 = 0.2581$ against the pooled $0.2487$, $0.3487^2 = 0.1216$ against $0.1234$,
$0.2872^2 = 0.0825$ against $0.0825$. **Everything in 274 reproduces independently.**

## 2. Theorem C (the compensation identity) — proved, and vacuous

For every partition and every sample of $Y$,

$$w_A\,(T_A^2-1) \;+\; w_{A^c}(T_{A^c}^2-1) \;+\; 2P \;=\; T^2-1 .$$

*Proof.* $S = S_A + S_{A^c}$ gives $\sum_Y S^2 = \sum_Y S_A^2 + \sum_Y S_{A^c}^2 + 2\sum_Y S_AS_{A^c}$;
$Q = Q_A + Q_{A^c}$ gives $\sum_Y Q = \sum_Y Q_A + \sum_Y Q_{A^c}$. Divide the first by the second and
subtract $1 = w_A + w_{A^c}$. $\square$

Verified as a check on the code: the residual is $\le 4.4\cdot10^{-16}$ at all five cuts and all three
scales (`analyse.py`, column *identity resid*) — P1 holds.

**What it does and does not say.** If the whole sits at the null, $T^2 = 1 + o(1)$, then *every* cut has
its parts' deviations cancelling in exactly this weighted sense: the conjecture "no cut can expose
cancellation the whole does not show" is **true**, and it is **a tautology given the null of the whole**,
not a property of cutting. It constrains the triple $(w_AT_A^2,\,w_{A^c}T_{A^c}^2,\,2P)$ and never a
member; in particular it says nothing about the sign of $P$, so it does not imply the mechanism 262
proved (a cut through a run leaving pieces with opposite deviations) and does not forbid any
decomposition. What is forbidden is *inferring* a bound on the whole from a sub-population — which was
never a valid inference.

## 3. The strong, mechanistic form is refuted: the compensation is in the weights

| cut | $w_A$ | $T_A^2$ | $T_{A^c}^2$ | $2P$ | $w_A(T_A^2{-}1)$ | $w_{A^c}(T_{A^c}^2{-}1)$ | $\frac{\|2P\|}{\|{\rm deficit}\|}$ |
|---|---|---|---|---|---|---|---|
| C1 frag, $10^{10}$ | 0.106 | $0.2487\pm0.0308$ | $1.4445\pm0.1458$ | $-0.0005$ | $-0.0798$ | $+0.3973$ | **0.006** |
| C1 frag, $10^{12}$ | 0.155 | $0.1234\pm0.0132$ | $1.6334\pm0.1716$ | $-0.0200$ | $-0.1361$ | $+0.5350$ | **0.147** |
| C1 frag, $10^{13}$ | 0.190 | $0.0825\pm0.0142$ | $1.4441\pm0.2317$ | $-0.0498$ | $-0.1740$ | $+0.3599$ | **0.286** |
| C5 short, $10^{13}$ | 0.079 | $0.0973\pm0.0157$ | $1.2756\pm0.2030$ | $-0.0470$ | $-0.0709$ | $+0.2539$ | 0.663 |

P3's decisive clause holds at every scale, and Q3 held out at $10^{13}$ ($0.286 < 0.30$). **The cross term
carries at most a quarter of the compensation and at $10^{10}$ essentially none.** So 274's reading —
"the fragment/bulk cut manufactures two anti-correlated halves out of one null sum" — is wrong in
mechanism: $\mathrm{corr}(S_{\rm frag},S_{\rm bulk}) = -0.19, -0.08$ translates into a negligible $2P$.
The fragment deficit is a **genuine internal property of the fragment population**; the bulk excess is
genuine too; the two are tied only by Theorem C and by the fragments' small weight. The honest statement
is *real and unusable*, not *manufactured*.

## 4. Controls: the non-structural cuts behave as random halves, exactly as derived

A random half samples the diagonal at rate $\tfrac12$ and the off-diagonal at $\tfrac14$, so
$T_A^2 \approx 1 + \tfrac12(T^2-1)$ and $2P \approx \tfrac12(T^2-1)$.

| scale | $T^2$ | $1+\frac{T^2-1}{2}$ | C3 hash halves | C3 $2P$ | C2 parity halves | C2 $2P$ | C4 phase halves | C4 $2P$ |
|---|---|---|---|---|---|---|---|---|
| $10^{10}$ | 1.3170 | 1.1585 | 1.2080, 1.1435 | $+0.1414$ | 1.2392, 0.9588 | $+0.2060$ | 1.3837, 1.0214 | $+0.1013$ |
| $10^{12}$ | 1.3789 | 1.1895 | 1.2364, 1.1375 | $+0.1915$ | 1.1384, 1.0770 | $+0.2713$ | 1.4665, 1.3071 | $-0.0085$ |
| $10^{13}$ | 1.1361 | 1.0681 | 0.9661, 1.0712 | $+0.1168$ | 1.0275, 0.8029 | $+0.2228$ | 1.4273, 1.4266 | $-0.2909$ |

Q4 holds on all clauses out of sample. So the estimator is sound and the C1/C5 deviations are properties
of those populations, not of cutting as such. **P5 fails on its sign clause**: I predicted $P<0$ for the
parity cut from 274's within-fragment adjacency $-0.1556$, but adjacency over *all* runs is only
$-0.0208, -0.0231, -0.0271$, and the parity cut behaves like a random half ($2P$ positive, near
$\tfrac12(T^2-1)$). **P2 fails too**: the whole is not at the null but $4$–$38$ % above it
($T^2 = 1.3170\pm0.1313$, $1.3789\pm0.1436$, $1.1361\pm0.1918$; per-$Y$ squares $1.14, 1.27, 1.04$;
sign-flip surrogates $0.971, 1.139, 1.020$) — the narrow runs are mildly *positively* correlated.
Theorem C is unaffected; only the premise "$T^2=1$" is weaker than stated.

## 5. The sign bias: an exact symmetry, a 13 % term, and no constant to identify

**Lemma S (proved).** Let $g_{\theta,\gamma}(c) = \sum_{h=0}^{\ell-1}\psi(c+h\theta+\gamma h^2)$. Writing
$A = c+(\ell-1)\theta+\gamma(\ell-1)^2$ and $\Theta = \theta+2\gamma(\ell-1)$, the substitution
$h \mapsto \ell-1-h$ gives $c+h'\theta+\gamma h'^2 = A - h\Theta + \gamma h^2$, so by $\psi(-t)=-\psi(t)$
(a.e.) $g_{\theta,\gamma}(c) = -g_{\Theta,-\gamma}(-A)$. With $c$ uniform mod 1, $-A$ is uniform mod 1,
hence **the law of $g_{\theta,\gamma}$ is minus the law of $g_{\theta+2\gamma(\ell-1),-\gamma}$**. At
$\gamma = 0$ the law is symmetric and $p(+) = \tfrac12$ *identically*; in general the bias is odd in
$\gamma$ up to the $O(\gamma\ell)$ shift of $\theta$. Since $\gamma_x = Y/x^3 > 0$ always, curvature is
the only sign-symmetry breaking available to the model of 258. $\square$

Tested with the exact Taylor coefficients $\theta = -\{Y/x_0^2\}$, $\gamma = Y/x_0^3$ of the fragment's
first column — no fitting — and $c$ uniform (`signlaw.py`, $2.8\cdot10^5$ and $6.2\cdot10^5$ draws):

| $(p(+)-\frac12)\ell$ | $10^{10}$ | $10^{12}$ | $10^{13}$ (held out) |
|---|---|---|---|
| data | $+0.1528\pm0.0564$ | $+0.2169\pm0.0692$ | $+0.3016\pm0.1377$ |
| model $M(0)$ | $+0.0089\pm0.0089$ | $+0.0032\pm0.0141$ | — |
| model $M(+\gamma)$ | $+0.0202\pm0.0089$ | $+0.0279\pm0.0141$ | — |
| model $M(-\gamma)$ | $-0.0011\pm0.0089$ | $-0.0199\pm0.0141$ | — |
| frozen-$a$ $B$ | $+0.0720\pm0.0564$ | $+0.0133\pm0.0692$ | $+0.0504\pm0.1378$ |

$M(0)$ is unbiased as proved ($1.0\sigma$, $0.2\sigma$); $M(\pm\gamma)$ confirms the oddness
($0.0279$ vs $-0.0199$, difference $2.4\sigma$); and **$M(+\gamma)$ reproduces $13$ % of the data at both
scales** ($0.0202/0.1528$, $0.0279/0.2169$). P7's middle clause therefore fails: curvature is not the
source. **The source is the motion of $a_x$ inside the fragment** — exactly the term 274 found was not
frozen: holding $a$ at the run's first column leaves a bias consistent with zero at all three scales
(Q5 held out: $0.37\,\mathrm{SE}$, against the true $+0.3016$). It is **not** an endpoint term:
$\overline{\psi_{\rm first}} = +0.00262\pm0.00344,\ -0.00123\pm0.00179,\ -0.00158\pm0.00235$ and
$\overline{\psi_{\rm last}} = -0.00047,\ -0.00015,\ +0.00305$, all consistent with zero, while dropping
either endpoint *reverses* the bias (a single column is a $\sim50$ % perturbation of $|B|\sim0.35\sqrt\ell$).

**There is no constant $0.137$ to identify (P9 in its strong form, Q6 held out).** Within one scale the
product $(p(+)-\frac12)\ell$ varies by more than an order of magnitude across $\ell$-bins —
$-0.008, +0.158, +0.466$ at $10^{10}$; $+0.020, +0.038, +0.055, +0.687$ at $10^{12}$;
$-0.018, +0.056, -0.079, +0.782$ at $10^{13}$ — with the whole effect carried by $\ell \ge 24$
($p(+) = 0.51645\pm0.00517$, $3.2\sigma$, the three shorter bins consistent with $\tfrac12$). Across
scales my independent seed gives $0.153, 0.217, 0.302$ where 274 gives $0.1296, 0.1439, 0.1362$:
consistent within bars of $\pm40$ %, which is also the honest verdict on 274's "constant to $\pm5$ %" —
the bars were never quoted. $4/\pi^3$ is irrelevant. **P8 dies with it**: $\kappa = (p(+)-\frac12)\ell/
\langle\gamma\ell^2\rangle = 34, 92, 198$ at the three scales. The skewness of $B$ over fragments is
$-0.135, -0.060, -0.046$: more positives, larger negatives, mean unmoved — skew, not a sign bias, is
the right description.

## 6. What this means for 48

No decomposition is excluded *in principle* by Theorem C. What the measurement adds is the constraint
that matters: a sub-population helps only in proportion to its weight $w_A$. Fragments carry
$w = 0.106, 0.155, 0.190$ of $\sum B^2$ — rising, roughly $Y^{0.084}$ — with $T_{\rm frag}^2 =
0.249, 0.123, 0.083$ falling, while the bulk carries $0.81$–$0.89$ and is super-null at $1.44$–$1.63$.
So the honest statement of the elementary side is: **the strongest cancellation in the problem sits on
the population carrying the least weight, and the question for 48 is whether $w_{\rm frag} \to 1$.** On
the measured trend it reaches $1$ only near $Y \approx 10^{21}$, so this is a question to *derive* from
269's proved caps ($N_{\rm frag} = O(Y^{1/4})$, $\ell_{\rm frag} = \Theta(Y^{1/6})$) and the per-fragment
law of 269/271, not to measure. Nothing in the chain is left that is not a cut of this kind: C1 (passage
count), C5 (length), 262's $\ell/k$ and 263's $k$-bands are all cuts on the same geometry, and the three
non-geometric controls sit where the derivation puts them.

## 7. Own errors and what is owed

- My P2 was wrong about the whole (it is super-null by $4$–$38$ %), which also made P4's numeric clause
  fail although its mechanism held exactly; I had conditioned the control on the premise.
- My P5 imported 274's *within-fragment* adjacency ($-0.1556$) as if it were the all-runs adjacency
  ($-0.021$) and predicted the wrong sign for the parity cut.
- My P8 assumed the bias was first order in $\gamma$ with $\langle\gamma\ell^2\rangle$ the right scale;
  both halves of that are wrong, since curvature carries only 13 %.
- Owed: the $a_x$-motion mechanism is identified but not quantified — a derivation of the bias from the
  drift of $a$ along a fragment is open, and the concentration in $\ell\ge24$ (fragments nearest the cell
  scale, where $a$ moves most) is the place to start. The $\ell \ge 24$ bin's $3.2\sigma$ rests on one
  scale.
