# Re-derivations for revision 2 of the barrier paper (h286, 27 December 2026)

Every number I **re-derived myself** for [`PAPER_BARRIER_REV2.md`](PAPER_BARRIER_REV2.md) is listed
below, with the result I got rather than the result I was quoting. Nothing here was copied from the
section that first reported it; where a section's number is reproduced that is stated as a
reproduction. Scripts: [`chk1.py`](chk1.py) (symbolic and exact rationals, `sympy` plus
`fractions.Fraction`) and [`chk2.py`](chk2.py) (exact integers and exact rationals on real pieces,
own seed $286286$, no floating point in any membership test). Run with

```
(ulimit -v 1500000; timeout 580 nice /home/bas/praime/.venv/bin/python -I chk1.py)
```

Revision 1's own re-derivations are in [`../h279/CHECKS.md`](../h279/CHECKS.md) and are not repeated:
items 1–15 there (Li's curvature law, the row, $R = 4$, ND3, $H^{\ast}$, the taper constant, Theorem
BR on 12 pieces, $N_{\rm sub}/\ell$, the residue congruence, $\pi/\ln2$, $\zeta(2)/2\pi^2$,
$2+\sqrt2$) were spot-re-run where revision 2 changes the surrounding claim and agreed each time.

## Checked and reproduced

| # | claim | where it is used | result |
|---|---|---|---|
| 1 | **the Theorem BR threshold is $2\sqrt\ell$, by proof** — $\lvert E\rvert \le \lvert S\rvert/M$ with $\lvert S\rvert = 2\ell/M$ gives $2\ell/M^2 \le 1/2 \iff M \ge 2\sqrt\ell$ | §7.1, table row 13, Corrections | `solve(2*l/M**2 = 1/2, M)` returns **exactly $2\sqrt\ell$**, and the bound at $M = 4\sqrt\ell$ is **exactly $1/8$**, free of $\ell$. §326's strengthening is confirmed: the $100$ % of $127$ pairs is a corollary, not evidence |
| 2 | **Proposition BR2's closed form** $P_d - Q = (-1)^d\,Yt^{d+1}/(x_0^{d+1}(x_0+t))$ | §2 Prop 3, §7.1, table row 17 | symbolic Taylor expansion at $t = 0$ minus the claim simplifies to **$0$ at $d = 1,2,3,4,5,6$** — six for six, so the constant sign $(-1)^d$ is a theorem at every degree checked, not a measurement |
| 3 | the taper constant: $(2H+2H\ln(A/2H))/(2A/M)$ at $H = A/M$ | §6 (ii) | simplifies to **exactly $\ln(M/2)+1$**. Reproduces `../h279/CHECKS.md` item 8; the symbolic identity is not what §325 disputes — the disputed object is the expectation it sits inside |
| 4 | **§327's exponent against $T(d,C)$** | §2 Prop 3, §6 | $T(d,\tfrac12) - (d+3)/(2(2d+3)) = 0$ symbolically; §327's own exponent $\tfrac12 + d(C-1)/(2(d+1+C))$ differs from $T(d,C)$ by $d(-2C^2+3C-1)/(2(-C^2+C+d^2+3d+2))$, which vanishes **at $C = 1/2$ and at $C = 1$ and nowhere between** — matching §327's stated discrepancy to the sign. $T(d,1) = 1/2$ for every $d$ |
| 5 | **BR2 on real degree-$2$ pieces, exact rationals** | §2 Prop 3, §7.1 | $8$ pieces at $Y\approx10^8, 10^{10}$, $11\,806$ points: jump set is **exactly $\{-1,0\}$** (i.e. $\{0,(-1)^{d+1}\}$ at $d = 2$) and $\sum_t(\lfloor Q\rfloor - \lfloor P_2\rfloor) = -\lvert F\rvert$ in **$8$ of $8$ pieces, $0$ failures**. Independent of §327's seed and implementation |
| 6 | **Theorem SS (ii) is an average over $Y$** — the pointwise scatter | §6 (ii), the limits section's fourth axis | $8$ random $Y$ per cell: at $M = 100$ (window $2A/M = 200$) the ratio to $1+\ln(M/2)$ has **median $1.0540$, range $0.9754$–$1.1577$**; at $M = 1000$ (window $20$) **median $0.8008$, range $0.5279$–$1.4113$**. §325's two causes are both visible and separable in one table: the median moves with the window size, the spread with it too |
| 7 | **Proposition R1, exact integers** | §6, table row 18 | $\mathrm{ND}(Y,M) = \sum_{\lvert n\rvert\le A/M}\#\{x : x\mid Y+n,\ M\lvert n\rvert<x\le A\}$ at six $(Y,M)$ with $Y$ random: $288 = 288$, $224 = 224$ ($M = 100$), $96 = 96$, $104 = 104$ ($M = 316$), $32 = 32$, $22 = 22$ ($M = 500$). **$0$ failures of $6$**, different $Y$ and different $M$ from §325's six |
| 8 | **Hypothesis K's sufficiency: $\delta = 1/12$** from $S_1 \asymp Y^{1/3}$, $S_2 \asymp Y^{1/4}$ | §5.2 | exact: $1/3 - 1/4 = \mathbf{1/12}$, so square-root cancellation in $k$ alone meets the hypothesis, and §328's measured $Y^{0.0928}$ clears it |
| 9 | **van der Corput returns $Y^{1/4}$** for $\lambda \asymp Y^{1/6}$ over $K_0 \asymp Y^{1/6}$ | §5.2 | $K_0\lambda^{1/2} = Y^{1/6}\cdot Y^{1/12} = \mathbf{Y^{1/4}}$ and $\lambda^{-1/2} = Y^{-1/12}$: the second-derivative test is **worse than the trivial $Y^{1/6}$ by exactly $Y^{1/12}$** — the saving the hypothesis needs, lost rather than gained |
| 10 | the $m$-weight constant $\zeta(1+\delta)/\pi$ at $\delta = 0.09$ | §5.2 | $\mathbf{3.72258}$, confirming §328's $3.72$ and the $\asymp 1/\delta$ degradation |
| 11 | the row, $c^{\ast\ast}(d)$, and the two degree caps | §2, table row 16 | row $2/5, 5/14, 1/3, 7/22, 4/13, 3/10, 5/17, 11/38, 2/7$; $c^{\ast\ast} = 0, 2/5, 1/2, 6/11, 4/7, 10/17, 3/5, 14/23$ (degree $2$ impossible, degree $3$ the exact knife-edge, degree-$4$ slack $1/22$); $\max$ of the two caps $= 5/14, 1/3, \mathbf{10/31}, 15/46, 21/64, 28/85, 36/109$ at $R = 2\ldots8$, **uniquely minimised at $R = 4$**; $7/22 < 9/28 < 1/3$ exactly. Reproduces `../h279/CHECKS.md` items 2–5 in a second implementation |
| 12 | Proposition 2's mismatch fraction $1/(d+2)$ | §7.1 | $1/4$ at $d = 2$, $1/5$ at $d = 3$, against §327's measured $\lvert F\rvert/\ell = 0.2497, 0.2506, 0.2512, 0.2504$ at four scales — three decimals, four $Y$, one of them held out |

## Reproduced earlier in the main session, not in these scripts

These belong to revision 2's claims and were re-derived by me today with independent code, before this
drafting pass, and are cited here rather than re-run:

- **§311's pointwise deficit under ND3**, on the full integer $M$-grid: median $0.9838, 0.9865,
  1.0191$ and $27/40$, $23/40$, $4/12$ below $2\sqrt2\,Y^{1/4}$ at $10^8, 10^{10}, 10^{12}$; minima
  $0.7867, 0.8792, 0.9409$; min-deficit ratio $0.566$ per factor $100$ against $100^{-1/8} = 0.5623$.
  This is the measurement the limits section's "averaged over $Y$" entry rests on.
- **§322's characteristic-$2$ spectrum**, with exact cyclotomic reduction: $\{0{:}3, 16{:}1\}$,
  $\{16{:}4, 0{:}4\}$, $\mathbf{\{64{:}4, 0{:}12\}}$ at $n = 2, 3, 4$ — confirming §322's O6 and
  refuting §319's published value at $(2,4)$, which is what §10 now says.
- **bentness** $\lvert W\rvert^2 = q^n$ with a single distinct value and $0$ failures at $(q,n) =
  (3,3), (5,2), (3,4), (7,2), (3,5)$, and $P_3, P_4, P_5$ reproduced at three $n$ each
  ($n$-independence confirmed) — the content §10 now credits to §322's fixes.
- **§314's taper ratio** measured at $4.750, 7.039, 6.116$ against $1+\ln(M/2) = 4.912, 7.215, 6.011$:
  $2$–$3$ % with the residual traced to the integer rounding of $H = A//M$. Consistent with item 6
  here and with §325: the constant is good where the counts are large.

## Not re-checked here, and why

- The **measured** statistics of §§312, 317, 320, 324, 325, 328 — harmonic-count slopes with their
  bootstrap errors, the bulk decay exponent, the fragment orders, the $2350$-fold variation of the
  blind bound's target, the clustering ratios $1.60$/$1.89$, the $r_2$ and $r_1$ medians and the
  sign-shuffle percentiles — need the full tilings or the full passage machinery and are cited to
  their sections. Item 6 above is the one of these I could rebuild in minutes, and I did.
- Theorem SS's clause counts ($0$ of $2\,879\,964$, $0$ of $13\,032\,582$), §316's Fourier statistics
  and §321's convergence failures at divisor-aligned cut points are cited, not reproduced.
- Proposition 7's class-number identity (h234, 156 pairs) and Theorem S's two-line proof are
  unchanged from revision 1 and were not re-run.

## Claims of revision 1 that the new sections contradict, and one the directive did not list

Items 1–4 were in the brief I was given; item 5 landed while I was drafting; **item 6 is this pass's
own finding** and is the one place where revision 2 says something no section has yet said.

1. §325: Theorem SS (ii), ND3 and the per-piece floor are **average-over-$Y$** statements; (iii) is
   definitional; part (v)'s Poisson claim is wrong (clustered); part (i) and the size formulas are
   §293 item 3's.
2. §326: the abstract kept the withdrawn output-size justification sixteen lines from its own
   withdrawal; the thesis was stated without its model qualifier; "corroborated from outside the
   project" overstates a coinciding closed form; the $4\sqrt\ell$ threshold should be $2\sqrt\ell$
   with its proof; `CHECKS.md` item 2 mis-attributes a constant to line 172; two labelling defects in
   the limits grading.
3. §327: "the entire contribution of **the exceptional set** is one integer" covered one of
   Proposition 3's two $\Theta(\ell/M)$ terms; the other collapses too, by Proposition BR2, at both
   cuts and every degree — **a wider withdrawal, not a narrower one**.
4. §§324, 328: point 48 rests on **Hypothesis K**, which is a reduction rather than a standard
   hypothesis, is measured true at its square-root value, and is reachable by nothing known; §284's
   $\partial_k^2 g \asymp Y^{1/3}$ is the derivative of $k\,f(k)$, not of the phase.
5. **§§329 and 331, which landed mid-draft, each retire a claim revision 2 had already made.** §329:
   ND3 and the per-piece floor have a **direction** error, not the quantifier error §§311 and 325
   together suggest — both evaluate the balance at the *mean* count and $\min_M$ is concave — and by
   Lemma IO an average floor would have sufficed anyway. §331: $\lvert F\rvert$ is **not** a second
   unknown beside $\Delta$, which is what this revision's own first draft said; by Proposition F1 it
   *is* the piece modulo (H1), so the case is reduced rather than widened. I did not re-derive
   either — Lemma CC's concavity and Proposition F1's one-line proof from BR2's constant sign are
   both checkable by inspection and both follow from item 2 above, which I did verify at six degrees,
   but the measured CVs ($0.1498, 0.1297, 0.0627$), the $87$-piece F1 census and the $\lvert E\rvert$
   statistics are their sections'.
6. **The §8 randomness table's second row survives the withdrawal that §7.1 performs, and should
   not.** Revision 1 withdrew the output-size reading of the per-piece floor in §7.1 and left that
   same floor in the §8 table classified as "information / output size", binding Monte Carlo. The two
   sit nine pages apart and contradict each other exactly as §326's O1 found the abstract and §7.1
   doing. Once the reading is withdrawn — and §327 withdraws it for both terms — the floor is an
   **enumeration** charge, which is a per-execution charge in Proposition R's own sense, so it binds
   Las Vegas and **not** Monte Carlo. **The consequence is against the project:** after the
   withdrawal the barrier case retains **no Monte-Carlo-proof cost floor at all** except Theorem S,
   which constrains the representation rather than the computation. No section has drawn this; §326's
   O1 found the abstract's copy of the contradiction and stopped there. Revision 2 strikes the row
   and says what it costs, in §8 and in the Corrections table.

## One thing I could not verify

**Hypothesis K's statement itself, as quantified.** I re-derived its sufficiency ($\delta = 1/12$),
its reduction constant ($\zeta(1+\delta)/\pi$) and the van der Corput price that defeats it, all
exactly — but the measured evidence that the $k$-sum *sits* at its square-root value ($r_2$ medians
$0.36$, $1.13$, $0.56$; the exponents $Y^{0.2137}$ and $Y^{0.3065}$) rests on §328's passage machinery
at three scales, with only four $Y$ at the held-out scale, and I did not rebuild it. Revision 2 quotes
those figures as §328's and labels the hypothesis a conjecture; a reader should treat the exponent fit
as three points two decades apart, which is §328's own stated limit.
