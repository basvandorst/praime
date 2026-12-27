# h299 — section 344

**Task.** Resolve section 337's super-cancellation (factor 2.2) and section 342's owed
over-prediction (factor 2.8) against the exact autocovariance r(h) = 6 B_2({h beta}).

**Answer.** Both dissolve. They are one artefact: a *median* statistic read against a
*mean*-scaled null sqrt(n/12). The rotation variance V(beta,n) is heavy-tailed over
beta — median V/n collapses like n^-0.7 while mean V/n stays O(1) — so
sqrt(mean/median) is 2.33–2.44 at n = 47 (342's median run length) and 2.99–3.24 at
n = 100, bracketing its 2.8. Section 337's "sum rho = -0.39" is invalid: for a rotation
sum_d r(d) does not converge, and V is not n(1 + 2 sum rho).

**New.** Proposition BC: for a block x in (X, cX], E r(1) = g(c) = 1 - 4/c + 2/c^2 + 2/c^3,
min at c* = (1+sqrt7)/2 with g(c*) = -0.2622606. No block reaches -1/2, so the block
parameter cannot give a power saving. Closes 342's "scale-free but not universal".

**Correction to 342.** Its identification of its 2.8 with 337's 2.2 as the same effect is
false. At the band top beta -> 1 exactly (1.0000000, 1.0000482, 1.0000491 at three Y), so
the first piece has V -> n^2 — *no* cancellation, 37.9 to 99979 times the band median.
337's effect is measured at the first piece on the quadratic sequence (t^2+c) mod x0.
Both sequences are heavy-tailed, which is why one statistic reads the same on both; they
are not the same mechanism.

**Files.** `exact.py` (Parseval identity + g(c)), `conv.py` (the 1/M truncation),
`tail.py` + `tail.json` (heavy tail on the real band), `heldout.py` + `heldout.json`
(Y = 1e12, K, first piece), `quad.py` + `quad.json` (337's actual sequence),
`ratio.py` + `ratio.json` (the 2.8).
Registered 18:55:53 UTC, verdict hashed 18:57:54 UTC, both in `REGISTERED.sha256`.
Seed 20261227 throughout. Held-out scale Y = 1e12.

**Clauses.** P2, P5, P8 hold. P1 (tolerance not derived), P3 (registered convergence my
own argument denies), P4 (monotonicity, 31 windows), P7 (wrong direction by 10^4-10^5)
fail. P6 untested — its premise dissolved before the test could discriminate.
Two of four held-out ranges miss narrowly, both toward more cancellation.
