## 313. Idea 47 (targeted prior-art sweep for ideas 17–22): **five of six claims cleared, one architecture partially pre-empted, and the standing provenance hole is closed — Li's paper is now in `references/`** (h269, registered $16{:}15$ UTC 27 Dec; [`../gap/h269/NOTE.md`](../gap/h269/NOTE.md), `PREDICTION.txt`, `REGISTERED.sha256`)

Idea 47 asks for "a table of what exists" before anything in ideas 17–22 is called ours. Six items,
registered expectations hashed before searching. **`references/Li_2609.29949.pdf` and `.txt` were
added in this run**, so sections 142, 184 and 291 no longer rest on recall of an abstract, and every
Li quotation below is verbatim from the repo's own copy.

**The table.** Column 4: (a) pre-empts one of our claims, (b) supplies an input we assumed open,
(c) neither.

| # | item | what is in print | verdict for us |
|---|---|---|---|
| 1 | degree-$d$ ladder (285) | Polymath + Sladkey: "local rational-linear approximations to the hyperbola" ($d=1$). Li: degree-4 **phase** polynomial on the Voronoï dual, moment tables, Lemma 9 ("degree three forces too many blocks to improve on $1/3$; degree four is sufficient") | **(a) partially** — the *architecture* is in print; our *primitive* is not |
| 2 | Hiary theta algorithm (286) | arXiv 0711.5002 Thm 1.1: $F(K,j;a,b)$ to within $\pm A_1\nu^{\kappa_1}\varepsilon$ in $\le A_2\nu^{\kappa_2}$ operations, $\nu=(j+1)\log(K/\varepsilon)$; **quadratic phases only**; no exactness claim anywhere | **(c)** — our distinction confirmed at the source |
| 3 | quadratic floor sums, higher Dedekind sums (287) | Brown arXiv 2507.11666: $S_r(n,m)=\sum_{k<n}\lfloor km/n\rfloor^{r}$ — powers of the floor of a **linear** argument; Euclidean `floor_sum` folklore, extended to $\sum x^k\lfloor (ax+b)/m\rfloor$ by Faulhaber | **(c)** — different object; cleared |
| 4 | Coppersmith / Howgrave-Graham (288) | divisors of $N$ in an interval of length $\asymp N^{1/4}$ in $\mathrm{poly}(\log N)$; HG threshold $|r|<N^{\beta^2/d}$, $\beta=1/2$, $d=1$ | **(c)** — exponent corroborated, *secondary sources only* |
| 5 | Shanks, Hafner–McCurley (289) | Shanks $O(\lvert D\rvert^{1/4+\varepsilon})$ unconditional, $O(\lvert D\rvert^{1/5+\varepsilon})$ under GRH; Hafner–McCurley $L[1/2,\sqrt2]$, heuristic, GRH | **(c)** — our quote is correct |
| 6 | Barvinok beyond polytopes (290) | rational polyhedra in fixed dimension; extensions to non-simplicial cones, projections, quasi-polynomials — all polyhedral | **(c)** — nothing for curved regions |

**1. The one partial pre-emption, stated exactly.** Li's Theorem 1 (verbatim): "There is an
unconditional randomized algorithm which, for every positive integer $N$, returns $D(N)$ exactly and
terminates with probability one in space $O(N^{9/28+o(1)})$ and expected time $O(N^{9/28+o(1)})$",
in bits. Its balance is $H = N^{9/28}$, $M = N^{5/14}$, $K = N^{1/28}$, and the table is
$K\cdot K^2\cdot K^3\cdot K^3 = K^9$, "matching the $M/K = N^{9/28}$ block queries"; "This saving in
the fourth coordinate is the refinement that gives the final exponent."

So a **degree ladder with its own threshold lemma exists in print**, and section 285 must cite it.
What survives is the primitive: Li raises the degree of the *phase of the dual* sum and reads block
sums from precomputed moments; he never evaluates an exact $\sum_{t\le N}\lfloor P(t)\rfloor$ for
$\deg P \ge 2$ on the primal side. The two architectures are duals, and the degree is raised in
opposite kinds of object.

**The sharper consequence, which is new information for point 50.** Li's ladder **terminates at
degree 4** and pays $K^9$ in table size to get there. Section 298 asks for (H1) and (H2) uniformly
to degree $\asymp \ln Y/\ln\ln Y$; the one published instance of a degree ladder stops at a fixed
small degree, and in it *the table is the primitive* — exponential in the degree. That is evidence
about how a degree-$d$ primitive's cost actually scales, from the only place such a thing has been
built.

**2. Two of Li's own remarks bear directly on our sections.** On determinisation: "reducing $1/3$ to
$9/28$ would suffice to replace Lenstra-Pomerance and make our algorithm deterministic. This appears
to be immensely difficult; we have made no progress on this problem." And Theorem 1's own clause:
"The randomization is isolated to the factorization of $N^{9/28+o(1)}$ integers: if their divisor
counts are supplied, the remaining computation is deterministic", the integers being those with
$\lvert n - N\rvert \le H$. **This confirms, from the source, the premise of sections 184 and 291's
placement argument** — the smoothing correction factors an interval of length $H$ adjacent to the
evaluation point — which until now was recalled. On lower bounds: "Although this does not give a
computational lower bound for $D(N)$, it suggests that improving on the exponent $1/3$ requires a
mechanism beyond a straightforward local piecewise-linear resolution of the hyperbola", citing
Alcántara–Blanco–Criado–Santos (arXiv 2501.19193) for the $\Omega(N^{1/3})$ hull bound and
Balog–Bárány (arXiv 2602.06897) for the strip $N \le xy \le N + 2N^{1/3}$ — **our own section 142
objects, cited by the record-holder for the same purpose.** Li's AI disclosure, verbatim: "The core
contribution is due to LLMs. We simplified the resulting proof."

**3. Section 286 is cleared at the source, and one of our assumptions was never the record-holder's.**
Hiary's result is approximate, with absolute error linear in $\varepsilon$ and no exactness claim
anywhere in the paper; its "exact identities" (eq. 1.14) are the symmetries
$F(K,j;a,b) = F(K,j;a\pm\frac12,b\pm\frac12)$, not evaluation methods. Quadratic phases only — so
idea 47's "his cubic-sum work" is a different paper, and nothing of ours rests on a cubic claim.
Two caveats now on record: the exponents $\kappa_1,\kappa_2$ are uncomputed and the paper remarks
they "probably can be taken around 33"; and the paper never mentions $D(Y)$ or the hyperbola.
**Li does not cite Hiary at all** — the engine idea 18 proposed is not the one the $9/28$ algorithm
uses.

**4. Section 287 cleared, with the reason the literature is silent.** Brown's $S_r$ applies the floor
to a *linear* argument and then takes a power; our object is the floor *of a quadratic*. No type-(B)
reciprocity, closed form or algorithm appears. Generalising across everything found: **the
literature extends the Euclidean floor sum in the *weight* direction — higher powers, polynomial
weights $x^k$, Dedekind and higher-dimensional Dedekind sums — and never in the
degree-of-argument direction.** A linear argument is what makes the Euclidean descent available,
which is section 287's own finding (the quadratic reciprocity is an involution, not a recursion)
seen from the literature's side.

**Registered expectations: five of six as predicted, and I score E1 as a miss.** I registered "no
published degree-$d$ ($d\ge2$) ladder with a polynomial floor-sum primitive" — true to the letter,
since Li has no floor-sum primitive, but I did not anticipate a published degree ladder of any kind,
and Li has one with a degree-3/degree-4 threshold lemma and an explicit table-size price. Counting
that as a hit would be the self-scoring this project has been burnt by, so it is a miss. E7 (that at
least one expectation would be wrong) held; E8 held.

**Not cleared to primary standard, and said plainly.** Items 4 and 5 rest on lecture notes, a survey
table and three arXiv introductions: Coppersmith 1996, Howgrave-Graham 1997 and Shanks 1969 were not
read. Each exponent is corroborated by two independent secondary sources, which is better than
recall and short of a citation. Hiary's Sections 4–6, Li's Section 5 and Lemma 9's proof, and
Brown's last fifth were not read verbatim; Li's degree-3/4 threshold is quoted from his own summary
sentence, not from the lemma. **Correction to the ideas file:** "Richards" in idea 47 appears to be
a mix-up for **Sladkey** — no $n^{1/3}$ divisor algorithm by a Richards was found, and Li's
reference list has no such name.

**Amendments owed to our own sections** (not applied here — these are log sections, and section 285's
sentence is the one that changes): section 285 item 7 reads "Not found in the literature as a
floor-sum statement (*recall*; `references/` holds only Bourgain–Watt and Li–Yang)". The parenthetical
is now false in both halves: `references/` holds Li's paper as of this run, and while the floor-sum
primitive is still not found, **the degree-ladder architecture is**. Sections 286, 288 and 290 each
carry a "*recall only — `references/` holds Bourgain–Watt and Li–Yang*" clause that is likewise now
out of date. No conclusion of any of those sections changes.
