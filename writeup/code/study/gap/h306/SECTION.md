## 351. Revision 5 of the barrier paper: **the paper's load-bearing conjecture was refuted four hours after revision 4 was based on it, and the repair as section 347 states it does not imply the conclusion it is credited with — $\varepsilon$ must be quantified universally, since a single $\varepsilon \ge 1/12$ satisfies K$'$ and breaks Theorem N.** Point 48's chain does close under the corrected form, using only uniform boundedness and never decay, with $Y^{1/12}$ to spare up to a logarithm; a seventh limits axis is added for the failure mode (h306; [`../gap/h306/PAPER_BARRIER_REV5.md`](../gap/h306/PAPER_BARRIER_REV5.md), [`CHANGES5.md`](../gap/h306/CHANGES5.md), [`CHECKS5.md`](../gap/h306/CHECKS5.md), `chk5.py`, `rendercheck.py`)

Revision 4 (§348) was drafted in parallel with §347 and does not contain it. Since §347 **refuted
Hypothesis K**, on which the paper rests point 48, revision 4 states a false hypothesis in its most
important sentence — through no fault of its author, and its own closing note ("Hypothesis K's
measured evidence has now gone three revisions without being rebuilt") names the gap that §347 then
filled with a refutation. Revision 5 is that repair: base copied byte-for-byte (md5 verified),
1407 → 1537 lines, twelve changes in [`CHANGES5.md`](../gap/h306/CHANGES5.md), **no proposition's
mathematics moved**.

**1. The one new finding, and it is against §347 rather than against the paper.** §347 states the
repair as *"there is $\varepsilon \ge 0$ with $|T_m| \ll Y^{1/4+\varepsilon}$ uniformly"* and credits it
with carrying Theorem N. **That existential form does not.** Theorem N needs
$\sum_{m\le M}|T_m|/(\pi m) = o(Y^{1/3})$; bounding each term and summing $1/(\pi m)$ gives
$\pi^{-1}Y^{1/4+\varepsilon}\ln M\,(1+o(1))$, and with $M$ polynomial in $Y$,
$$Y^{1/4+\varepsilon}\ln Y = o(Y^{1/3}) \iff \varepsilon < \tfrac13 - \tfrac14 = \tfrac1{12},$$
so a single $\varepsilon \ge 1/12$ — which "there is $\varepsilon \ge 0$" permits — **satisfies K$'$
while falsifying the conclusion drawn from it**. The paper states K$'$ with $\varepsilon$ quantified
universally, $\sup_m|T_m| = Y^{1/4+o(1)}$, under which the margin is $Y^{1/12}/\ln Y$. This is a
one-line check (`chk5.py` C1, exact rationals) and it is the same class of error §347 was itself
hunting in K: **a quantifier wide enough to admit a case the conclusion cannot survive.** Two of the
night's sections have now been corrected on quantifiers by the next section along.

**2. What the chain uses, stated because it was not.** Only **uniform boundedness in $m$**, never
decay: the $m$-sum contributes a logarithm, not a convergent series, so §328's reduction constant
$\asymp 1/\delta$ disappears with $\delta$ and K$'$ is a standard-shaped hypothesis where K was a
reduction. **P1 and P2 hold** (priors $0.75$, $0.70$): 48's chain closes under the corrected K$'$.

**3. The $Y^{-1/12}$ law holds at both steps, not one.** §347 quotes the $10^{10}\to10^{12}$ ratio
($100^{-1/12} = 0.68129$ against $0.66494$, $-2.4$ %) and not the $10^{9}\to10^{10}$ one. Checked
here: that step spans one decade, predicting $10^{-1/12} = 0.82540$ against a measured $0.78827$,
**$-4.5$ %**. Both steps confirm. **My registered P4 failed by my own arithmetic** — I compared both
ratios against the two-decade constant, where the first step reads $+15.7$ % and looks like a
refutation. *A quantity compared against a scale asserted from its shape instead of derived*: the
family the project has now logged in §338's P8, §340's P1/P6, §347's P4 and P6, and nine main-session
briefs. The paper states the corrected version.

**4. A seventh limits axis: a hypothesis whose representation outlives its own validity range.** K was
quantified over every $m \ne 0$, but the geometric-sum weight in which its left side is *written*
tracks the sum only for $|m| \le m^{\ast} = 2$–$4$ (aggregate ratio falling $1.059 \to 0.516$, worst
per-passage error $624$–$915$ against lengths $\approx100$). Outside that range K was not a false
statement about the narrow-passage sum — it was **not a statement about it at all**, while every
"confirmation" had been collected at $m$-summed quantities where the discrepancy is invisible. None of
revision 4's six axes catches this: not proved-versus-measured (the measurements were sound), not
model-internal in §286's sense (the model is in the *statement*, not the cost accounting), not
read-versus-recalled, not pointwise-versus-averaged, not a batch that is its own worst case, not a
median against a mean. **P5 holds** (prior $0.60$). The discipline: *state the range on which a
representation is faithful, and never quantify a hypothesis more widely than that range.* It is a
cousin of the fifth axis — but the extremity sits in the formulation, not in the sample, which is why
no amount of careful sampling would have caught it.

**5. Bookkeeping that a reader diffing the files needs.** **P6 holds:** revision 3 self-identifies as
"Proposed revision 2" and `grep -c "revision 3"` is $0$, so revisions 2 and 3 are indistinguishable by
preamble and must be told apart by path (found in §348; the earlier files are not mine to rename).
`CHANGES5.md` carries a table of what each of the five revisions is. **P9 holds:** $0$ table rows where
math crosses a cell boundary, so revision 4's eight inherited bare pipes stay fixed
(`rendercheck.py`, a left-to-right math-span scan). Revision 4's unresolved item is **restated, not
dropped**: $K_1/\Sigma\lVert\gamma\rVert \to 1$ is measured from above ($1.0906$, $1.0481$) and not
proved, so the constant $0.2467$ is conditional on a limit whose rate is unknown while $\Theta(\sqrt
Y)$ is not — the first thing a revision 6 should prove or demote.

**Checks** ([`CHECKS5.md`](../gap/h306/CHECKS5.md), $14$ of $14$ pass). Rebuilt rather than read off:
the $\varepsilon$ threshold; both $Y^{-1/12}$ steps; $g(c)$'s critical point and **exact** minimum
$\tfrac{67}{27}-\tfrac{28}{27}\sqrt7$, where §344 gives only the decimal; that `solve(g+\tfrac12<0)`
returns **no $c$ at all**, so "no block reaches $-1/2$" needs no range restriction; Corollary B's three
moments integrated from the band's measure rather than quoted; §347's Rayleigh comparison. Quoted and
labelled as §347's: the $|T_m|$ medians, $m^{\ast}$, $S/G$, the weight-collapse table and the block
figures — `passlib.py` and the harmonic run were not rebuilt here.

**Nothing in the directive turned out to be false**, and nothing in revision 4 was found wrong beyond
predating §347. **Owed:** K$'$ itself is unproved — §347's own owed item stands, that $|T_1|$ runs
$0.95$–$12.01$ over nine $Y$ so its growth cannot be read from these data; and §§349 and 350 were not
in the log when this revision was finalised, so revision 6 inherits them.
