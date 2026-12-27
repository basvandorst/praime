# CHECKS4 — what revision 4 re-derives, and what it quotes

Everything revision 4 **newly asserts** is re-derived here in exact arithmetic by
[`chk4.py`](chk4.py); run `python3 -I chk4.py`. Fourteen checks, **14 OK**. Anything quoted from a
section without rebuilding is labelled as that section's, in the paper and below.

## Rebuilt here (exact)

| # | claim | check | result |
|---|---|---|---|
| F1 | Corollary B's three moments on the band: $\mathbb E\beta = 1/2$, $\mathbb E\beta^2 = 7/24$, $\mathbb E\,r(1) = -1/4$ | integrated from $x$ uniform on $(X,2X]$ via $u = x/X$, $\beta = u^{-2}$ — **not** read off §342 | exact, all three |
| F2 | Proposition BC: $g(c) = 1-4/c+2/c^2+2/c^3$ | derived independently from the same measure; symbolic difference to the claimed form | $0$ |
| F2 | $c^{\ast} = \tfrac12(1+\sqrt7)$ | `solve(diff(g,c))`, real root $>1$ | exact match |
| F2 | the minimum's **exact** value $\tfrac{67}{27}-\tfrac{28\sqrt7}{27} = -0.2622606\ldots$ | symbolic difference | $0$. §344 reports this numerically only; the closed form is new here |
| F2 | **no block reaches $-1/2$** | `solve(g + 1/2 < 0, c)` | `False` — no $c$ at all, not merely no $c>1$ |
| F3 | the interval-count constant $4\zeta(-\tfrac12)(2^{-1/2}-2)+2-2\sqrt2$ | re-derived as $\tfrac12\int_1^\infty\lVert g\rVert g^{-3/2}dg$ from the band's own measure, summed with **exact antiderivatives** per unit interval ($N = 10^6$ plus the $\tfrac14\cdot2/\sqrt N$ tail) | agrees to all **12** digits: $0.246671637486$ |
| F4 | the exponent-pair table | one rule, $\delta = (1-(2p+q))/6$, against **four independent published pairs** | reproduces $1/84$, $1/336$, $13/2460$, $1/168$ **exactly**, in rationals |
| F5 | the $A/B$ closure's $\delta$ | $(1-1515/1639)/6$ | $62/4917 = 0.0126093\ldots$, matching §343's $\approx0.012609$ |

F4 is the strongest of these: a single formula predicting four numbers from four pairs taken from
the literature is a real falsifier for §343's convention, and it passes. It also fixes the
convention independently of §343's own argument, since the rival normalisation $F^pM^q$ cannot
reproduce any of the four.

## A caution recorded against my own first attempt (F3)

My first evaluation of $\tfrac12\int_1^\infty\lVert g\rVert g^{-3/2}dg$ used `mpmath.nsum` over
`quad` on each unit interval and returned $0.2450$, then $0.2446$ on a re-run — a disagreement with
§345 of $2\cdot10^{-3}$ that looked like a finding. It was not: the integrand is positive with a
slowly decaying $\asymp N^{-1/2}$ tail, on which `nsum`'s Richardson extrapolation is unreliable,
and the two runs differing already showed the quadrature and not the constant was at fault. With
exact antiderivatives the agreement is to 12 digits. **A numerical disagreement is not evidence
until the numerics are the part you trust least.**

## The run count $K_1$: convention pinned

§340's $K_1$ is the **greedy partition into maximal runs of constant first difference**, in which
the difference spanning two consecutive runs belongs to neither. I reproduce $K_1 = 2685$ at
$Y = 10^8$ **exactly**, and get $25\,856$ at $10^{10}$ against §340's $25\,855$ — a one-off
difference at the last run, which does not touch the ratios.

A second, natural convention — counting positions where the first difference *changes* — gives
$5180$ and $50\,808$, i.e. **twice** §340's figure, because it charges the cross-boundary
differences the partition skips. It is not §340's statistic and the paper does not use it. Recorded
because it is an easy and silent way to double this count.

## Quoted, not rebuilt (labelled as such in the paper)

- §343's measurements: $f^{(r)}k^{r+1}$ admissibility ($0$ of $108$ blocks, $0$ of $36$ held out) and
  the total-variation table ($\mathrm{TV}/\mathrm{mean}\lvert w\rvert = 18.78 \ldots 166.28$, hump
  counts $2, 6, 13, 34$). I rebuilt the **arithmetic** that turns pairs into $\delta$, not the sums.
- §342's measured $r(1) = -0.2504, -0.2497, -0.2501$ and lags $1$–$10$; §344's mean/median table and
  $Q = 0.21, 0.20, 0.13$; §345's held-out $8.1\cdot10^{-7}$ and the $K_1$, $K_2$, $K_3$ table.
- §341's source statements (Jutila TIFR Theorem 1.7 via Ernvall-Hytönen; Coppersmith Theorem 4;
  Cohn–Heninger Theorem 5; Shanks; Hafner–McCurley under ERH) and its error-term figures
  ($397, 1069, 2763$; $k \le 3.54, 4.29, 5.20$ against $15.59, 21.92, 31.77$).
- §340's exponents $0.492$–$0.499$ and $K_1/V(Y) = 12.1 \ldots 83.4$.

## Inherited gaps, restated so they are not lost

1. $K_1/\sum\lVert\gamma\rVert\to1$ is **measured** ($1.0906$, $1.0481$, from above), not proved, so
   $K_1/\sqrt Y\to0.2467$ inherits that gap (§345's own Owed). The **exponent** $\Theta_d(\sqrt Y)$
   does not depend on it.
2. §345 disclosed that its held-out $Y$ was not held out for two of its nine objections; its O7
   verdict (that $\sqrt2$ is about right) stands on four training scales.
3. Hypothesis K's measured evidence rests on §328's passage machinery, rebuilt by neither revision 3
   nor this one.
