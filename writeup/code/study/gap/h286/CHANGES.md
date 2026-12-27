# Revision 2 against revision 1 — every change, with the section that forced it

Revision 2 ([`PAPER_BARRIER_REV2.md`](PAPER_BARRIER_REV2.md)) **began as a byte-for-byte copy of**
[`../h279/PAPER_BARRIER_REV.md`](../h279/PAPER_BARRIER_REV.md) (§323) and was edited in place; every
change is listed here. Nothing was changed for style. Sections 324–328 of
[`../../notes/GAP_25DEC.md`](../../notes/GAP_25DEC.md) are the sources;
`notes/PAPER_BARRIER_27DEC.md` (Bas's file), `notes/PLAN_GAP_25DEC.md` and `gap/h279/` were **not**
edited.

## A. Changes forced by a referee's finding

| # | where | change | forced by |
|---|---|---|---|
| 1 | **In short**, para 1 | "the per-piece exponent is forced to $\ge 1/2$ **by the size of the answer**" → "by the cost of **enumerating** the exceptional points — an output-size reading of this floor is withdrawn in §7.1" | **326, O1**: the abstract kept the withdrawn justification sixteen lines above its own withdrawal. The single internal contradiction of revision 1 |
| 2 | **In short**, para 2 | "now **corroborated from outside the project**" / "published corroboration" → "**reached independently from the dual side**", with the clause that makes it informative: two unrelated routes reaching the same cap shows the cap is not an artefact of one route's modelling | **326, O3**: Li constrains a dual phase's curvature, we constrain a primal piece count; coincidence of closed forms is not evidence for either derivation |
| 3 | **In short**, para 3 (rewritten as para 3–4) | the thesis split into an **unconditional** half (`ND(Y,M)` is *defined* by the rounding tolerance, so an exact primitive has no exceptional set) and a **model-internal** half (the exclusivity: "the only escape is exactness"), the latter qualified with "within the approximate-and-round model, and for a polylogarithmic target cost" | **326, O2** and **325, O3** |
| 4 | **In short**, para 3–4 | "the hole … is now a **single named integer**" → **two** named integers, $\Delta$ and $(-1)^{d+1}\lvert F\rvert$; and a new sentence that several floors are averages over $Y$ | **327** (the second term), **325** (the averaging) |
| 5 | table *What is proved*, row 3 | status rewritten: the floor is an **enumeration** floor, withdrawn for **both** $\Theta(\ell/M)$ terms, at both cuts and every degree | **316, 326 (O10a), 327** |
| 6 | table, row 12 | Theorem SS graded part by part: (i) proved **and is §293 item 3's ND2**; (ii) **proved only in the mean over $Y$**; (iii) **definitional**; (iv) balance point **sharp pointwise**; (v) **clustered, not Poisson** | **325** (O7, O8, O1, O2, O5) |
| 7 | table, row 13 | threshold $2\sqrt\ell$ named in the statement, "near-integer repair" in place of "a bulk repair" | **326**, strengthening 1 |
| 8 | table, row 16 | "published corroboration" → "reached independently from the dual side, so the cap is not an artefact of one route's modelling" | **326, O3** |
| 9 | table, **new rows 17–19** | Proposition BR2; Proposition R1; point 48's reduction to Hypothesis K | **327**, **325**, **324 + 328** |
| 10 | §2, the Proposition 3 qualification | rewritten and roughly tripled: the withdrawal now covers **both** terms, with Proposition BR2 displayed and proved in one line from the constant sign of the Taylor error; "no entry of the table moves" kept, with §327's reason (at the error-$1$ cut Proposition 2 independently forces exponent $1$, so the table's cut is the $1/M$ cut); closes by stating that the correction runs **against** this project | **326, O10(b)** and **327** |
| 11 | §6, part (i) | credited to **§293 item 3's Theorem ND2** "stated there in the same words"; §314's genuine additions named separately | **325, O7** |
| 12 | §6, part (ii) | $\mathbb E \to \mathbb E_Y$, the boxed "**exactly**" removed, the pointwise scatter tabulated ($0.79$–$1.03$), the two causes separated (finite window, divisor-richness) | **325, O1** |
| 13 | §6, **new** sub-item after (ii) | **Proposition R1** stated and proved, with the consequence that (ii) is *not a fixable gap*: the lower bound is pointwise equivalent to equidistribution of $Y \bmod x$. Also corrects revision 1's filing of this constant against "$t(x)/x$ behaving uniformly, which is itself what Theorem N is about" — the wrong object | **325, O8** |
| 14 | §6, part (iii) | relabelled **definitional** given the coupling $H = A/M$; the "resolving a window requires $M \ge \sqrt Y/h$" sentence qualified "within the model" | **326, O8(b)** and **325, O4** |
| 15 | §6, part (iv) | added: the balance point is **sharp pointwise**, with §325's IQRs and its exact cost comparison at the boundaries, plus the tie caveat (up to four minimisers) | **325, O2** (withdrawn against the referee's own expectation) |
| 16 | §6, "What it forbids / permits" | exclusivity qualified at the second of its two prominent places; the two routes that sit *outside* the theorem (decision form §304, parity form §136) named | **326, O2** and **325, O3** |
| 17 | §6, "Honest limit of the analogy" | the Poisson claim **retracted**: constant intensity, **clustered** spacings, with the octave gradient and the held-out $1.60$/$1.89$; scope limited to part (v) | **325, O5** |
| 18 | §7.1 | the threshold restated as $2\sqrt\ell$ **with its proof**, and revision 1's "$100$ % of $127$ pairs" demoted from evidence for the threshold to a check of the identity | **326**, strengthening 1 |
| 19 | §7.1, **new paragraph** | Proposition BR2 for the second term, with the two cuts' set relation ($\lvert F\setminus S\rvert$ is $96$ % of $\lvert F\rvert$ at the error-$1$ cut, $F \subseteq S_-$ at the $1/M$ cut) and the conclusion that **the hole is two integers** | **327** |
| 20 | §7.3, "Consequence, stated plainly" | "one gap" → "one gap, now in two instances" | **327** |
| 21 | §7.4 | a fourth column, **expensive or circular**: exactly one route is circular outright, the Gauss-sum route circular **only at a divisor-aligned cut point**; with the reason the distinction matters | **326**, strengthening 2 |
| 22 | §10 | odd **prime powers** included in the scope, with the reason; the characteristic-$2$ spectrum at $(2,4)$ corrected to $\{0,64\}$ support $4$ of $16$; the bridge to §239 relabelled **observed, not proved** | **322** (O4/O5 withdrawn, O6 and O7 upheld) |
| 23 | §5.2, **new passage** | point 48's status: the non-blind input exists and is not computable from the index; **Hypothesis K** stated with its quantifiers; its sufficiency ($\delta = 1/12$), its measured value ($Y^{0.093}$), its unreachability (van der Corput returns $Y^{1/4}$), the corrected $\lvert f''\rvert \asymp Y^{1/6}$, the failed sign-shuffle control, and the collapse of three square-root demands into two | **324** and **328** |
| 24 | breakage table | rows for Proposition 3 (two integers, both terms), Theorem SS (model and averaging qualifiers), Theorem BR (now "Theorem BR, Proposition BR2"), Proposition 9 (Hypothesis K) | **325, 327, 328** |
| 25 | Corrections | a **new block of seven rows**, all against revision 1 or its sources: SS (ii)/(iii); the Poisson claim; the $4\sqrt\ell$ threshold quoted as evidence; "the exceptional set is one integer"; the §8 table row (see B); §284's $Y^{1/3}$ derivative; §319's char-$2$ spectrum and its bridge | **322, 325, 326, 327, 328** |
| 26 | limits section | **a fourth axis** — *pointwise or averaged over $Y$* — with both lists populated, and an explicit statement of what the averaging costs (the exponents survive as $1-O(Y^{-1/8})$; the **constants** do not, so no "every $Y$ costs at least $2\sqrt2\,Y^{1/4}$" is available). Theorem SS (iii) removed from the unconditional list, the dangling "Theorem BR (i)" label dropped, Proposition R1 and BR2 added | **325** (the axis), **326, O8** (the two labelling defects), **311** (the measurement) |
| 27 | limits, "Measured, with no proof" | Hypothesis K added as the same law one variable up; the SS (ii) constants re-filed against Proposition R1's object; the clustering ratio added with its one-scale caveat | **325, 328** |
| 28 | limits, closing | "**Two** things a reader should not take" → three; the third is that the floors are pointwise where they are quoted with constants | **325** |
| 29 | Validation | points to `CHECKS2.md` and this folder's scripts, with revision 1's and h234's as the earlier layers | — |
| 30 | header note; fork-folder list | revision 2's provenance ("began as a copy of revision 1"), the five sections folded in, the one left out; h280–h284 and this folder added | — |

## B. The one change no section asked for

| # | where | change | why |
|---|---|---|---|
| 31 | **§8, the Proposition R table, row 2** | "output size $\ge\ell^{1/2}$ (§286.4) \| information / output size \| yes \| **yes**" → "per-piece $\ge\ell^{1/2}$ \| ~~information / output size~~ **enumeration charge** \| yes \| ~~yes~~ **no**", with a new paragraph stating the consequence | Revision 1 withdrew the output-size reading in §7.1 and kept its consequence in §8, nine pages apart — the same contradiction §326's O1 found between the abstract and §7.1, in a second place that O1 did not reach. An enumeration charge is a **per-execution** charge in Proposition R's own sense, so it binds Las Vegas and **not** Monte Carlo. **Against this project:** after the withdrawal the barrier case keeps no Monte-Carlo-proof cost floor but Theorem S, which constrains the representation rather than the computation. Recorded in `CHECKS2.md` item 6 of the contradictions list as this pass's own finding |

## C. What was deliberately **not** changed

- **`CHECKS.md` item 2's mis-attribution** (§326, O7): revision 1's own check file says "line 172's
  bulk constant and flatness are wrong" where line 172 carries only the flatness. That file belongs to
  h279 and was not edited; the correction is recorded here and in `CHECKS2.md` instead. The paper's
  Corrections table already attributes the constant to §276 correctly.
- **No proposition's mathematics.** Every one of the 31 changes is to wording, scope, labelling,
  grading or an added statement. No cost-table entry, exponent or constant of revision 1 changes value
  except the two the Corrections table retires ($4\sqrt\ell \to 2\sqrt\ell$ as a threshold, the
  $Y^{1/3}$ derivative as a normalisation).
- **§0**, which §326's O6 withdrew its objection to, keeping only the nuance revision 1 already
  handles (that §306 relaxes testing *and* gambling together, so each clause's load-bearing status
  rests on §§305 and 311 separately).

## D. Changes forced by the two sections that landed mid-draft

Sections 329 and 331 were committed while this document was being written. Both were folded in, and
both **changed a claim revision 2 had already made**, so they are listed apart.

| # | where | change | forced by |
|---|---|---|---|
| 32 | limits, the fourth axis (change 26, rewritten) | the axis survives but its diagnosis is replaced. Three statements are now separated: SS (ii) is a **genuine** average over $Y$; ND3 and §288.3 have a **direction** error — both evaluate the balance at the *mean* count and $\min_M$ is concave, so as derived each bounds the mean cost from **above** (Lemma CC); and averaging would not have been a defect anyway, since a barrier against polylog-at-every-$Y$ needs the floor at **infinitely many** $Y$ only (Lemma IO). Concentration repairs items 1–2: measured $\mathrm{CV} = 0.1498, 0.1297, 0.0627$, fitted decay $-0.095$ against $-1/8$ at $\approx1.5\sigma$, so ND3 holds pointwise as $(1-O(Y^{-1/8}))\,2\sqrt2\,Y^{1/4}$ | **329** |
| 33 | limits, same place | added §329's reversal: the **per-piece** floor is the *less* concentrated of the two ($\mathrm{CV} = 0.2441$ over pieces against $0.1498$ for $\mathrm{ND}$), because a piece averages over $\ell$ points and $\mathrm{ND}$ over $\sqrt Y$ | **329** |
| 34 | **In short**, para 3; §7.1; §7.3; the breakage table | "the hole is **two named integers**" → "**two objects rather than four**". $\lvert F\rvert$ is not a second unknown: Proposition F1 displays it as the quadratic floor sum minus the piece, so modulo (H1) it *is* the piece, and the open edge is $\Delta$ together with (H1)/(H2). Its main term is free and *derives* Proposition 2's $1/(d+2)$; the remainder is a difference of two sawtooth sums in a $\Theta(\sqrt\ell)$ window, which is §288's floor from the opposite direction | **331** |
| 35 | table *What is proved*, **new rows 20–21** | Proposition F1; Lemmas IO and CC | **331**, **329** |
| 36 | Corrections | two more rows: ND3 and §288.3 *as derived* (direction error); and "$\lvert F\rvert$ is the same open question as $\Delta$ one term over", which **this revision's own first draft asserted** and §331 retires | **329**, **331** |
| 37 | limits, closing paragraph | the third caution rewritten: the floors are not pointwise **with their constants**, the exponents are pointwise throughout, and by Lemma IO an average floor would have sufficed — so it is a caution about quotation, not a weakening | **329** |

**Change 34 is the one to notice.** Revision 2 was drafted around "the hole is now two integers", which
strengthened revision 1's "a single named integer" by adding $\lvert F\rvert$. Section 331 shows that
was the wrong direction: $\lvert F\rvert$ collapses onto a primitive the paper already names, so the
correct statement is **narrower than revision 2's first draft and than revision 1's**, in the sense
that fewer independent objects are open. The document now says so in all four places.

## E. Still outstanding

- **§329's four proposed amendments to §§293 and 288 are not applied here** — they belong to those
  sections, not to this document. Revision 2 states Lemma CC's consequence in its limits section but
  does not restate ND3 or the per-piece floor in a repaired form; a revision 3 should either carry the
  repaired statements or cite §329 at the point where each floor is first used (§§2, 6, 7.1), not only
  in the limits.
- **§331's "Owed" items** are not reflected: the $\lvert E\rvert$ exponent rests on one decade with a
  bootstrap interval spanning $[-0.045, 0.956]$, $\max\lvert E\rvert/\sqrt\ell$ *decreases* across the
  four scales ($0.738 \to 0.400$) so the $\Theta(\sqrt\ell)$ window is a reading of 87 pieces rather
  than a law, and mean $E$ is negative at every scale with no explanation. §7.1 quotes the window as
  $\Theta(\sqrt\ell)$ without these caveats and should carry them.
- **`CHECKS.md` item 2's mis-attribution** (§326, O7) is recorded, not fixed — see section C.
