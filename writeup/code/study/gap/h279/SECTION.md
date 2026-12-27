## 323. The barrier paper revised against 27 December: **proposed text only**, with the thesis changed to *the wall is a property of rounding*, one sentence of Proposition 3 withdrawn, and the case's single hole named in the paper for the first time (h279; [`../gap/h279/PAPER_BARRIER_REV.md`](../gap/h279/PAPER_BARRIER_REV.md), [`../gap/h279/CHECKS.md`](../gap/h279/CHECKS.md), `chk1.py`, `chk2.py`)

[`PAPER_BARRIER_27DEC.md`](PAPER_BARRIER_27DEC.md) was written from sections 247–276 and predates
everything after. Three amendments have been owed since 01:00 UTC and the day added more. The full
revision is drafted as a **parallel document** — that file is Bas's and was not edited, so this is a
diff-and-adopt draft, not a replacement. Every claim in it cites its section; the load-bearing numbers
were re-derived from the definitions rather than copied, with results in `CHECKS.md` (15 items, all
reproduced; scripts `chk1.py`, `chk2.py`, exact rationals and exact integers, no floating point in any
identity).

**What the revision claims that the paper did not.**

1. **A new thesis.** Theorem SS (314) replaces section 6's heuristic: the exceptional set of an
   $M$-truncated method is the *tapered* shell of a longer window, half-length $x/M$ at $x$, and the
   one escape the theorem permits is exactness, not finer approximation — **the wall is a property of
   rounding, not of the hyperbola**. Re-derived here: the taper constant $1+\ln(M/2)$ symbolically from
   the two densities; the fixed point $H^{\ast} = A/M^{\ast} = Y^{1/4}/\sqrt2$ with $M^{\ast}H^{\ast} =
   \sqrt Y$ exactly.
2. **A framing section (§0) before the barriers**, because three sections now agree that the
   $x^{1/3}$ wall is a wall *relative to the no-testing rule*, not a cost wall (305 in both $\mathbb
   F_q[t]$ and $\mathbb Z$, 306's $(2+\sqrt2)p^{0.2625}$ Grover bisection, 311's floors that stop at
   the no-gambling clause). A reader who takes the barriers for statements about the difficulty of the
   problem misreads all of them.
3. **Proposition 11**: Li's published curvature requirement $(R+3)/(4R+6)$ and our output-size row
   $(d+3)/(2(2d+3))$ are the **same rational function** — symbolic difference exactly $0$, since
   $4R+6 = 2(2R+3)$ — so the nine-entry agreement of 315 is an identity, and the content is that a dual
   constraint and our primal one produce the same cap. His $9/28$ sits inside our degree-4 window
   ($7/22 < 9/28 < 1/3$, exact), his table exponent is triangular so $h = T_R/(3T_R+1)$ returns to
   $1/3$, and $R = 4$ is the unique integer optimum ($10/31$ against $1/3$ and $15/46$). **No floor of
   this project is contradicted by a published algorithm** — checked in exact rationals because a
   contradiction would have been the day's most important finding.
4. **Theorem BR and the hole.** Bulk repair above the balance point is the single integer $\Delta$
   (re-verified here on 12 pieces at three $Y$ in exact rationals: 0 failures, max $|E| = 0.082$), the
   linearisation price is $8\sqrt Y/x_0 \ge 8$ with equality at the band top (reproduced to $0.2$ %),
   the residue congruence $(x_0+t)r_t \equiv Yt^3 \pmod{x_0^3}$ holds (0 of 3600 here), and **no lower
   bound forbids a non-enumerative $\Delta$**. The revision states this as the one gap on which points
   49 and 50 rest, with 318's correction that $\Delta$ is the class-number object only at the $M = 1$
   end.
5. **Proposition R, Theorem S and the decision form, and point 48's localisation** (311, 302, 304,
   284): randomness cannot move a charge indexed by the input, Yao is redundant rather than
   inapplicable, and a perfect $j$-side hypothesis buys $1.42$ — the deficit is entirely in the
   $k$-sum.
6. **A closing "limits" section** grading every statement as unconditional, model-internal (all inside
   286 Prop 3, which is exactly what the hole touches), measured-without-proof, or still-recall.

**Retractions now visible in the paper** (five from 26 Dec unchanged, six added): the factoring barrier
(294); $\Delta$ as the class-number object at fixed $M$ (316, by 318); the $-3.28\sigma$ sign bias as a
naive-SE artefact (316, by 318 — both its own explanation and 318's registered one refuted); 312's
"divisor-aligned $x_0$ drives the harmonic tail" (by 317: near-divisors, not exact divisors); 276's
bulk constant $0.617 \pm 0.014$ and "flat to $2.2$ %" (by 320: $0.667 \pm 0.012$, and $3.8$ % or
$7.8$ %); and the paper's own closing line. Plus one reconciliation rather than a retraction: 286's
$0.981$ against 312's $1.1053$ is two estimands and a discreteness floor (317), and the barrier case
should quote **exponent 1, linear**, with the tail as a separate level.

**Three findings of the drafting pass itself, beyond the brief.**

- **The paper contains no factoring barrier to withdraw.** Checked by grep: its only mentions of
  factoring are line 3's descriptive clause — which 315 *verified at the source*, with the correction
  that the factored interval is **centred on** the evaluation point — and an unrelated "batch factor".
  The barrier lived in the plan and in sections 142/184. The revision records the withdrawal so it
  cannot be reintroduced rather than removing anything.
- **The paper's closing line is now false in three of four items and in its premise** ("no network;
  `references/` holds nothing on them"): `references/Li_2609.29949.pdf` is in the repository and read
  verbatim, Hiary's Theorem 1.1 was read at the source and *confirms* 286's distinction, and the
  class-number exponents are corroborated twice. Only Coppersmith, Howgrave-Graham, Shanks and
  Hafner–McCurley remain genuinely unread.
- **Theorem BR withdraws one sentence of Proposition 3.** Prop 3 justifies the floor $C \ge 1/2$ by
  calling $\ell/M$ *the size of the output*; above the balance point the output is one integer, so the
  floor survives as an **enumeration** floor and not as an information-theoretic one. The table's
  numbers are unaffected. Joining Theorem BR to Proposition 3 this way is the drafting pass's own
  reading and should be refereed.

**Sections 321 and 322 landed during drafting and are both incorporated.** 321 prices the three
routes to $\Delta$ that 318 had named and all three fail, so §7.3 of the draft gained a fourth
subsection rather than a correction: the Gauss-sum completion needs $\Theta(\ell)$ frequencies
(governed by the closest approach to a window edge, $\mathrm{corr} = 0.9106$, and the registered
$\ln D$ does not exist because the Gibbs errors cancel across $t$), it **fails outright at a
divisor-aligned cut point** where no finite frequency count returns $\Delta$ exactly — the same
adversarial $x_0$ as 286 item 3, 312 and 317, from a third direction — lattice methods face $D/M$
targets and a rank-$1$ form with root multiplicities up to $1000$, and the $\varepsilon$-accurate
engine is circular. The hole therefore stands with four routes priced and none excluding a fifth, and
the draft says so in those words. 322's referee verdict on Theorem B is recorded in the draft's §10.

**Status and limits.** This is proposed text, not a result: no new mathematics, and the score is
unmoved at **47**. The measured quantities of 312, 317 and 320 are cited to their sections rather than
re-measured, which was out of scope for a drafting pass; `CHECKS.md` says so explicitly and lists what
it did not check. The draft is 9000 words against the paper's 222 lines, so it is a revision to diff,
not a patch to apply blind.
