# Revision 5 against revision 4 — change list

Base: `../h303/PAPER_BARRIER_REV4.md` (§348), copied byte-for-byte (md5 verified identical before
editing). 1407 → 1537 lines. **No proposition's mathematics moves.** One hypothesis is refuted, one
replaces it, one quantifier in the replacement is corrected, one limits axis is added.

## What each revision was, since the headers do not say

| file | section | self-identifies as |
|---|---|---|
| `../h279/PAPER_BARRIER_REV.md` | 323 | revision 1 |
| `../h286/PAPER_BARRIER_REV2.md` | 330 | revision 2 |
| `../h292/PAPER_BARRIER_REV3.md` | 336 | **"Proposed revision 2"** — never renamed; `grep -c "revision 3"` = 0 |
| `../h303/PAPER_BARRIER_REV4.md` | 348 | revision 4 |
| `PAPER_BARRIER_REV5.md` (this) | 351 | revision 5 |

Revision 3's header was found by revision 4's author and reported in §348; it is restated here in both
the preamble and the lineage note because a reader diffing the files cannot otherwise tell 2 from 3.
The earlier files are not mine to rename.

## Changes

1. **Preamble, "why this revision" (forced by §347).** Replaces revision 4's "exists because six
   sections landed" with revision 5's reason: §347 refuted the hypothesis the paper rests point 48 on.
   Revision 4's own closing note — "Hypothesis K's measured evidence has now gone three revisions
   without being rebuilt" — is answered: it was rebuilt and the hypothesis did not survive. Revision
   4's paragraph is kept, re-tensed, immediately below.
2. **Preamble, lineage.** Adds revision 4 to the chain and records revision 3's unrenamed header.
3. **Preamble, pointers.** `CHANGES5.md` / `CHECKS5.md` for this revision; revision 4's now
   path-qualified to `../h303/`.
4. **§5.1, the statement of Hypothesis K (§347).** Labelled *refuted 27 December 2026*, and **kept in
   place with its statement intact** — the refutation is ours and the paper's value is that its
   retractions are visible. The reduction paragraph (the $\zeta(1+\delta)$ weight, constant
   $\asymp1/\delta$) is kept as the record of what the old route claimed.
5. **§5.1, the refutation itself (new, §347).** Two independent failures, with the figures: no decay
   in $m$ (median $|T_m|/\sqrt{|N|}$ = 1.015, 0.994, 0.997 at $10^9,10^{10}$, held-out $10^{12}$;
   flat to $m=2000$; $\sup_{m\le M}|T_m|\asymp\sqrt{|N|\ln M}$, growth 1.318 against Rayleigh's
   1.2847); and the weight representing the object only for $|m|\le m^{\ast}=2$–4 (aggregate ratio
   collapsing from 1.059 to 0.516, worst per-passage error 624–915). Includes the non-spike at
   $k\mid m$ ($S/G$ = 0.791, 0.776, 0.807 — *smaller*, not larger) and the $|T_1|$ suppression whose
   range equals $m^{\ast}$ at 6 of 6 $Y$. Records that neither quantifier is at fault (square,
   square+1, highly composite all 0.631–0.779 of random, *below*).
6. **§5.1d, the repair (new, §347 + this revision).** States **Hypothesis K$'$** and re-derives
   point 48's chain under it. **The correction is this revision's:** §347 writes "there is
   $\varepsilon \ge 0$", and that existential form does **not** imply Theorem N, since
   $Y^{1/4+\varepsilon}\ln Y = o(Y^{1/3})$ iff $\varepsilon < 1/12$ — a single $\varepsilon \ge 1/12$
   satisfies §347's statement while falsifying its conclusion. K$'$ is restated with $\varepsilon$
   quantified universally ($\sup_m|T_m| = Y^{1/4+o(1)}$). Also records that the chain uses **only
   uniform boundedness, never decay**: the $m$-sum contributes $\ln M$, not a convergent series.
7. **§5.1, the paragraph after K.** Re-pointed: §5.1a's exponent-pair pricing is unchanged in
   arithmetic and changed in target — the pairs now fall short of $Y^{1/4+o(1)}$, not of
   $|m|^{-\delta}Y^{1/3-\delta}$.
8. **Row 19 of "What is proved".** "point 48 reduces to Hypothesis K" → reduces to **K$'$**, with K
   marked refuted.
9. **"The project's three square-root demands are two".** Restated for K$'$, and strengthened: under
   K$'$ both demands are square-root cancellation of a signed sum over its own index, where under K
   one of them was a decay in a transform variable.
10. **"Measured, with no proof" list.** Hypothesis K → K$'$, predecessor marked refuted, with the
    floor figures as the evidence of the right shape.
11. **The limits of this paper — a seventh axis (new, §347).** *A hypothesis whose representation
    outlives its own validity range.* Argued to be new in kind against all six existing axes, with
    the discipline it implies and its relation to the fifth axis (the extremity is in the
    formulation, not the sample).
12. **§5.1's $K_1$ owed item.** Revision 4's unresolved item restated rather than dropped:
    $K_1/\Sigma\lVert\gamma\rVert\to1$ is measured from above (1.0906, 1.0481) and not proved, so the
    constant 0.2467 is conditional while $\Theta(\sqrt Y)$ is not.

## Not changed, deliberately

- Every proposition, every proof, every exponent.
- Revision 4's six limits axes, its Corrections table, its §5.1a/b/c and §2.x.
- `notes/PAPER_BARRIER_27DEC.md` and `notes/PLAN_GAP_25DEC.md` — Bas's, untouched.
- §§349 and 350 were not in the log when this revision was finalised; a sibling was writing each.
