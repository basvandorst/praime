## 356. Revision 6 of the barrier paper: **the hypothesis revision 5 installed four hours ago is not the one the proof consumes — Theorem N uses a mean square per octave, not a pointwise bound — and the part of it that is a theorem was never in the paper: the full interval satisfies the bound provably, so the whole difficulty is the indicator $1_N$.** Both siblings landed during drafting and both are folded in: K$''$ survives every attack but its $M_0$ was undefined, its constant is a genuine off-diagonal excess and not the Rayleigh restatement §350 gave for it — withdrawing a sentence of my own first draft — and no counting argument can prove it (h311; [`../gap/h311/PAPER_BARRIER_REV6.md`](../gap/h311/PAPER_BARRIER_REV6.md), [`CHANGES6.md`](../gap/h311/CHANGES6.md), [`CHECKS6.md`](../gap/h311/CHECKS6.md), `chk6.py`, `chk6.out`, `im.py`, `k1.py`, `rendercheck.py`)

Base: revision 5 (§351), copied byte-for-byte (md5 `203969d2d47a77fd5ebd866153d58ec5`, verified before
editing), $1539 \to 1913$ lines, **eleven changes, no proposition's mathematics moved**
([`CHANGES6.md`](../gap/h311/CHANGES6.md), which opens with a one-line statement of what each of
revisions 1–6 is, since revision 3 still self-identifies as "Proposed revision 2").

**1. The central change (§350).** Revision 5 rests point 48 on the pointwise K$'$. But $W$ is spread
uniformly across dyadic octaves — the eleven shares at $10^{10}$ sum to $100.02\%$ with $99.09\%$ at
$m>3$ — so Cauchy–Schwarz per octave suffices and what the proof consumes is a **mean square**,
K$''$. The paper now states the chain explicitly, each arrow in exact rationals
([`CHECKS6.md`](../gap/h311/CHECKS6.md) C1–C3): K$' \Rightarrow$ K$'' \Rightarrow$ Theorem N
$\Rightarrow$ point 48. **New here: K$''$'s own $Y^{\varepsilon}$ is not free either.** Per octave the
bound gives $Y^{1/4+\varepsilon/2}\log Y$, so it is $o(Y^{1/3})$ **iff $\varepsilon < 1/6$** —
*exactly twice* K$'$'s $1/12$, because the exponent enters through a square root. §350 leaves it
unquantified, which is the defect revision 5 corrected in §347's K$'$; the paper quantifies it
universally.

**2. A theorem the paper never contained (§350).** Dropping the narrow restriction, $|f''| \asymp
mY^{-1/2}$ for $f = mY/x$ on $x\asymp\sqrt Y$, so the second-derivative test gives
$|f''|^{1/2}X + |f''|^{-1/2} \ll (\sqrt m + 1/\sqrt m)Y^{1/4}$ (C4, both terms in closed form):
**K$''$ restricted to the interval is a theorem for $m = Y^{o(1)}$**, by van der Corput alone. The
reason §5.1a's pairs fail and this succeeds is a change of *parameter*, not of method — the
first-derivative size is $y = m$, not $Y^{1/3}$, so the pair $(1/2,1/2)$ that §343's table calls
"worse than trivial" is the right tool. I reproduced the measured side independently from exact
residues: $I_1/Y^{1/4} = 0.35396$ at $10^{12}$, matching §350's held-out value to all five digits, and
$\mathbf{0.35368}$ at $10^{14}$, a scale it did not use — **five decades, stable to $1.0\%$, and flat
in $m$ where the proof allows $\sqrt m$.** So revision 5's "every pair applies and falls short" splits:
they fall short **on $N$** and succeed on the interval, and the whole difficulty is $1_N$.

**3. Three corrections to §350, none touching its verdict** (C5, C8). (i) Its displayed horn-(a) bound
pairs the *unsummed* first term ($2.913\sqrt m\,Y^{-1/12}$, per passage) with the *summed* second
($0.316\,Y^{7/12}/\sqrt m$); summed over $P = 0.447Y^{1/3}$ passages the first is
$1.302\sqrt m\,Y^{1/4}$, and the endpoint term dominates for $m < 0.243\,Y^{1/3}$. (ii) "Exceeds the
trivial $Y^{1/2}$ for all $m<Y^{1/6}$" drops its constant: the exact threshold is
$m < 0.0999\,Y^{1/6}$, and at $m = Y^{1/6}$ the term is $0.316\,Y^{1/2}$, *below* trivial — so the
claim fails at its own stated endpoint, while the same constant is kept correctly in its other
threshold. (iii) Its large-sieve threshold $M\gtrsim Y^{5/6}$ is not reproducible from its own measured
$\delta^{-1}\asymp|N|^2\asymp Y$, which gives $M\gtrsim Y^{1-o(1)}$; the paper states the figure I can
derive and the verdict is strengthened, both being hopeless against $M = 2000$.

**4. §353's withdrawal, carried because it concerns our own refutation.** §347's clause that K's left
side *is* $T_m$ **does not hold** — the identification needs $u_x$ linear on a passage, and the
true/model ratio is $0.998, 1.001, 1.004$ at $m = 1,2,3$ then collapses to $0.32$–$0.49$ out to
$m = 100$ at three independent $Y$. So its flatness measurement at $m\le2000$ lies wholly outside the
range where the objects agree; **item 3, the weight's collapse, is the refutation and suffices alone**,
and the paper now rests it there. Also folded in: the phase $2\sqrt{YL}$ is *correct* to $0.0176$ turns
yet randomises at the same $m\approx5.7$ at which the weight collapses (the mechanism's third face),
and K$'$ is supported at the **maximum** as well as the median
($\sup_m|T_m|/\sqrt{|N|\ln M} = 1.19$–$1.33$ over nine $Y$, no trend).

**5. §352's grid audit (new §5.3), which mostly removes doubt.** $0\le c\le 2x_0$ for every $Y$, so
$1/\lVert\beta\rVert \ge x_0/2 \gg \ell$ **universally** and §5.1b's band-top findings need no side
condition. The exposed family is $g = \mathrm{dist}(c,x_0\mathbb Z) < x_0/M$, of which §334's
$c = o(x_0)$ is the $k=0$ case; outside it the first-piece excess vanishes (median $0.93$ over nine
$Y$). The grid's fault is **even** powers of ten. The paper adopts the reporting convention — random
$Y$, with $g/(x_0/M)$ beside every first-piece figure — and states why it is necessary: **$13.5\%$ of
random $Y$ land in the family**, so a random grid is diagnosable, not safe. The fifth limits axis is
**sharpened into its two faces** (a batch extreme at one endpoint within a $Y$; a grid of test points
sharing an arithmetic accident across $Y$) rather than an eighth being invented, and §353's own failure
mode is explicitly the seventh axis.

**6. Both siblings landed during drafting and are folded in (changes 10 and 11).** My registered P1d
— prior $0.60$ that one of them would force a substantive change to the central section — **holds, and
against my own draft as much as against §350.**
- **§355: K$''$ survives every attack**, including its own registered refutation hypothesis. But
  **$M_0$ was never defined** and the bound is *false* above $M\approx2|N|$ ($R_{\rm oct}$ falls from
  $1.4$ to $1$ once $M\gtrsim2|N|$, as the diagonal expansion demands), so the paper fixes $M_0$ to the
  cutoff of Theorem N's harmonic expansion. And **the constant is a genuine $+40\%$ off-diagonal
  excess**: the diagonal alone gives exactly $M|N|$, so the null is $1$, not $1.4427$. §350's Rayleigh
  computation is true but *a restatement of the measurement, not a mechanism* — **and my own first
  draft repeated it as "a prediction, not an excess", which is withdrawn in five places** (§5.1d,
  C6, the *measured with no proof* list, row 19, Corrections).
- **§354: no counting argument can prove K$''$.** Lemma PC reduces it to a pair count *exactly*, and
  that is what kills the route — bounding the pair sum by absolute values **is** the large sieve and
  loses by $|N|(1+\ln M)/M$, since $|N|$ points in $[0,1)$ put $|N|^2/M-|N|$ pairs within $1/M$ **by
  pigeonhole alone**, whatever the arithmetic of $N$. New row 28 and new §5.1e(v): *every proof of
  K$''$ must exhibit cancellation inside a Dirichlet kernel.* It also **locates** the excess §355 left
  open — carried entirely by **cross-passage pairs at $d^{\ast} = 0.74\,\ell \asymp Y^{1/6}$**, the
  Farey-cell scale, same-passage pairs contributing $-0.03$ to $+0.01$ — leaving only *why*
  $d^{\ast} = 0.74\ell$. With §5.1e(ii)'s dichotomy the open problem is bounded on **both** sides: not
  by cutting $N$ up, not by expanding its indicator, not by counting its pairs.

**7. Conjecture RL1, named and its rate measured.** Revision 5 called $K_1/\sum\lVert\gamma\rVert\to1$
"the first thing a revision 6 should either prove or restate as a conjecture". I cannot prove it, so it
is **named as Conjecture RL1** — but its rate is no longer unknown. A third scale, computed here (C9),
gives ratios $1.0906, 1.0481, \mathbf{1.0216}$ at $10^8, 10^{10}, 10^{12}$, so the excess over $1$
decays like a **power**: $0.0906, 0.0481, 0.0216$, consecutive ratios $0.531, 0.449$ against
$100^{-1/8} = 0.5623$ and $100^{-1/6} = 0.4642$. **No exponent is claimed from two ratios** — this
project's own repeated lesson — only that the approach is a power and not a logarithm or a stall.

**Tables and checks.** Row 19 rewritten onto K$''$; rows 26, 27, 28 added (the interval theorem; the
dichotomy; Lemma PC). Ten rows added to Corrections, five against revision 5 or its sources and five
against §350 or this revision's own draft. **9 of 9 checks pass** in exact arithmetic; `mpmath.nsum`
is not used on a slowly decaying positive tail (revision 4's spurious $2\cdot10^{-3}$ came from exactly
that), and numerical figures are computed from integer residues. Renderer: **0 rows where math crosses
a cell boundary**, so revision 4's eight inherited bare pipes stay fixed and the five tables added here
introduce none.

**My directive was wrong on one item, predicted in advance.** It said revision 5 "inherited revision
3's identification problem"; **it did not** — revision 5 names itself correctly and sets out the
lineage (registered as P5, prior $0.75$). Its seven other items all check out, with two refinements it
omitted: §350 states the interval theorem for K$'$ (K$''$ following, being weaker) and restricts it to
$m \le Y^{\varepsilon}$, a restriction the paper now carries. **P1a was wrong in the useful
direction**: I gave $0.15$ to §354 returning a proof that stands, and it returned an *impossibility
for a whole family of proofs*, an outcome I had not listed.

**Owed.** K$''$ is unproved and verified only for $M\le2000 \lll M_0$ (with §355's one sweep above);
why $d^{\ast} = 0.74\ell$ is open; Conjecture RL1 is unproved; Montgomery's inequality is still cited
from its textbook form, not fetched, so not at §341's standard (§350's own item (v), repeated not
removed); §347's $|T_1|$ item stands. A proof keeping the kernel's oscillation is **not** excluded.
`notes/PAPER_BARRIER_27DEC.md` and `notes/PLAN_GAP_25DEC.md` are untouched, as in every revision.

Score **47**, unmoved — a drafting pass applies results and does not make bounds. What moved is the
*statement* of the open problem: one hypothesis weaker, one piece of it proved, and its failure routes
bounded on both sides.
