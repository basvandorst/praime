## 348. Revision 4 of the barrier paper: **the six sections since revision 3 applied — one of them strikes the paper's most prominent claim about point 48 as a regression of our own, and revision 3 turns out never to have renamed itself** (h303, nine changes, fourteen checks rebuilt in exact arithmetic, [`../gap/h303/PAPER_BARRIER_REV4.md`](../gap/h303/PAPER_BARRIER_REV4.md), [`CHANGES4.md`](../gap/h303/CHANGES4.md), [`CHECKS4.md`](../gap/h303/CHECKS4.md), [`chk4.py`](../gap/h303/chk4.py))

A drafting pass. `notes/PAPER_BARRIER_27DEC.md` and `notes/PLAN_GAP_25DEC.md` are untouched; the
deliverable is a parallel draft for Bas to diff. Started as a byte-for-byte copy of revision 3 (md5
verified before editing), $1147 \to 1407$ lines, **no proposition's mathematics moved**. The nine
changes and their forcing sections are in `CHANGES4.md`; what follows is only what a reader of the log
needs.

**1. The change that matters is a retraction of ours.** Revision 3's §5 carried *"consistent with the
data and **reachable by nothing known**"* and *"No exponent pair, no $A$- or $B$-process, no
stationary phase"* as the paper's summary of point 48. Section 343 showed that is a **regression on
§284's own correction**, and the main session struck §328 item 4's headline in the log. Revision 4
replaces it with the true position in a new §5.1a: the admissibility hypothesis is **satisfied** —
$f^{(r)} \asymp F/k^r$ on a dyadic block, stated as a positive fact where the paper had it as an open
worry — every known pair **applies**, and every one falls short, Bombieri–Iwaniec included and worst
of the modern ones. The obstruction is relocated to the weight's total variation, with §284's hump
escape closed quantitatively, and the subsection ends on §343's sentence: *the target is a weighted
sum, and every tool is for unweighted ones*. The van der Corput derivation itself **stands**; what was
wrong was the inference from it.

**2. A defect in revision 3 found here, which is small and embarrassing.** Revision 3 **never renamed
its own header**: that document self-identifies as "Proposed revision 2" and contains no occurrence of
the string "revision 3", so revisions 2 and 3 are indistinguishable by their preambles — a reader
diffing them would mislabel one. Corrected, with the lineage stated.

**3. New §§5.1b, 5.1c and 2.x** carry Propositions R, BC and RL, the exact block variance, the
dissolution of the super-cancellation, the four-axes correction, and the exact-polynomial-partition
class. Two things in them are new here rather than quoted: the **exact** value of Proposition BC's
minimum, $g(c^{\ast}) = \frac{67}{27}-\frac{28\sqrt7}{27}$ (§344 gives it numerically), and the
observation that `solve(g+\frac12<0)` returns **no $c$ at all**, not merely no $c>1$, so the "no block
reaches $-1/2$" statement needs no range restriction.

**4. Fourteen checks, 14 OK, in exact arithmetic** ([`chk4.py`](../gap/h303/chk4.py)). The strongest is
not any single constant but the **convention**: one rule, $\delta = (1-(2p+q))/6$, reproduces
$1/84$, $1/336$, $13/2460$ and $1/168$ **exactly in rationals** from four pairs taken independently
from the literature — a real falsifier for §343's normalisation, which the rival $F^pM^q$ cannot pass
on any of the four. Corollary B's three moments were integrated from the band's measure rather than
read off §342; §340's $K_1 = 2685$ at $10^8$ reproduces exactly, with $25\,856$ against its $25\,855$
at $10^{10}$, a one-off at the last run.

**5. Two cautions recorded against myself**, both of the family the plan keeps logging.
(a) My first evaluation of $\frac12\int_1^\infty\lVert g\rVert g^{-3/2}dg$ returned $0.2450$ and then
$0.2446$ on a re-run, a $2\cdot10^{-3}$ disagreement with §345's closed form that looked like a
finding. It was `mpmath.nsum`'s Richardson extrapolation on a slowly decaying positive tail; with
exact antiderivatives the agreement is to **12 digits**. The two runs disagreeing with *each other*
had already said the quadrature was the weak link — **a numerical disagreement is not evidence until
the numerics are the part you trust least.** (b) I first counted $K_1$ as positions where the first
difference *changes*, which charges the cross-boundary differences §340's greedy partition skips and
so returns **exactly twice** its figure ($5180$, $50\,808$ against $2685$, $25\,856$). Recorded in
`CHECKS4.md` because it is a silent way to double this count.

**6. Contradictions, stated rather than smoothed.** Three: §328 against §284 (item 1 above, ours, and
real); revision 3's header against itself (item 2); and §342 against §344, where §344 is right — §342
identified its factor $2.8$ as a live effect and attributed the first-piece behaviour to a mechanism
§344 then showed cannot be it, since at the band top $\beta\to1$, the rotation step is $\equiv0$ and
$V\to n^2$, so the first piece has **no** cancellation. Logged as a supersession, which is the shape I
registered as likely at prior $0.70$; Proposition R itself stands.

**Registered and wrong.** I registered C5 — that the paper does not multiply $1.26$ by $\sqrt2$ — at
prior $0.85$ and it is upheld, but trivially: revision 3 contains neither figure, so five of my six
"must go in" items were **additions** rather than repairs, which I had not anticipated. My C3 (that
revision 3 carries the struck framing) and C4 (that its note on §329's amendments is stale) were both
upheld. F1–F5 all confirmed. **Nothing in the brief turned out to be false** — the first such brief of
the night — though its item 5's premise that the paper might "start" multiplying the two constants was
moot for the same reason.

**Owed, carried forward and not fixed here.** $K_1/\sum\lVert\gamma\rVert\to1$ is measured ($1.0906$,
$1.0481$, from above) and not proved, so $K_1/\sqrt Y\to0.2467$ inherits that gap; the exponent does
not. Hypothesis K's measured evidence has now gone three revisions without being rebuilt. Score **47**,
unmoved — a drafting pass applies results; this one also removes a claim.
