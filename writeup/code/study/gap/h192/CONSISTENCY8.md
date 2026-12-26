# CONSISTENCY8: eighth consistency pass (h192, loops 1177–1180, 08:57 UTC, 26 Dec 2026)

Scope: `GAP_25DEC.md` sections 221–229 against 199–220, the three synthesis notes (`WINDOW_PARITY_25DEC.md`, `LOCATOR_THEOREMS_25DEC.md`, `PLAN_GAP_25DEC.md`), the two manuscripts (`THEOREM_K_26DEC.md`, `THEOREM_N_26DEC.md`). Paths of all `File:` lines are relative to `writeup/code/study/notes/`. Every `Old:` string was checked to occur exactly once in its file at 08:57 UTC (script in the main session's hand; counts all 1).

Format: blocks **A** contradictions, **B** stale labels, **C** arithmetic, **D** synthesis additions, **E** checks with no edit. Each block has `File:`, `Old:`, `New:` fenced pairs for the applier.

## What the pass found

- Four contradictions (A1–A4): section 217 still carries the "$k \le K_0^{3/4}$ negligible" sentence withdrawn in 223; section 225 still states the cluster widening $C_h \approx 2.5Y^{1/9}$ that Lemma A (227) replaced by a constant; section 226's $+10$ bias flag is resolved by 228 but not marked; sections 206 and 215 still say "exact" without the divisor-tie clause that 228 prescribes for them.
- Nine stale labels (B1–B9): Theorem S is still "unrefereed" in five places of `THEOREM_N_26DEC.md` (Section 0, Section 5 header, two status-table rows, open item 1) although 224 refereed it; and in `THEOREM_K_26DEC.md` line 27, `LOCATOR_THEOREMS_25DEC.md` (two places), `PLAN_GAP_25DEC.md`, `WINDOW_PARITY_25DEC.md` (two places).
- No arithmetic mismatch in 221–229. Checked: $D = 0.63h^{1/3}Y^{2/9 - \eta/3}$ (229) equals $0.63h^{1/3}(Y/X)^{1/3}$ with $X = Y^{1/3 + \eta}$; $\eta^{\ast}(0) = 77/1017 = 0.07571$ (227) matches "$0.0757$, $45$ %" in 225 and 229 ($0.0757/(1/6) = 0.454$); $0.0439/(1/6) = 0.263$ ("$26$ %"); Farey $1/27 = 0.0370 < 0.0423 = 8/189 < 0.0439$ as 229 orders them; $8NN^{\prime}\gamma = 28.6/\varepsilon^2$ at $\varepsilon = 0.25$ gives $458$, matching the "weighted prediction $460$" of 227; $\max|D| = 0.076$ against sd $0.018$–$0.020$ is $3.8$–$4.2$ sd over $2027 \times 2$ draws, consistent with Gaussian tails (expected max about $3.5$–$3.9$ sd), so 226's "no family refutes" needs no caveat.
- Five synthesis additions (D1–D5): the "Added since 47" paragraph stops at [225]; the three notes and both manuscripts say nothing of 226–229 (refutation test, Lemma A, divisor ties, translated second spacing, the merge as the open point); `THEOREM_N_26DEC.md` Section 1 lacks the identification of its exceptional set (228); Theorem R's conditionality on Lemma E can be localised to the top block (224).
- Links: every `../gap/hNNN/` path cited in 221–229 exists under `writeup/code/study/gap/` (h182, h183, h185, h186, h187, h188, h189, h190 checked by `ls`); no new link is introduced below except `../gap/h182/REPORT.md`, which exists.

## A. Contradictions

**A1.** Section 217 states the negligibility of $k \le K_0^{3/4}$, refuted in 223 (h186: mid range $\sum|B| = 156$ against top $301$).

File: `GAP_25DEC.md`
Old:
```
The part $k \le K_0^{3/4} = Y^{1/8}$ is negligible: the resolved passages
```
New:
```
*(The next sentence is withdrawn in section 223: the range $k_1 < k \le K_0^{3/4}$ carries half as much as the top range, so Theorem N is over all $k \in (k_1, K_0]$.)* The part $k \le K_0^{3/4} = Y^{1/8}$ was claimed negligible: the resolved passages
```

**A2.** Section 225 says the rank-two first spacing tolerance is widened by $C_h \approx 2.5Y^{1/9}\varepsilon^{-2/3}$ clusters; Lemma A (227) shows the widening is the constant $28.6/\varepsilon^2$ on average.

File: `GAP_25DEC.md`
Old:
```
the rank-two first spacing problem has its tolerance widened by the number of clusters $C_h \approx 2.5Y^{1/9}\varepsilon^{-2/3}$;
```
New:
```
the rank-two first spacing problem has its tolerance widened by the number of clusters $C_h \approx 2.5Y^{1/9}\varepsilon^{-2/3}$ *(superseded by Lemma A, section 227: on average over the block the widening is the constant $28.6/\varepsilon^2$, not a power of $Y$; h185 compared off-diagonal with diagonal)*;
```

**A3.** Section 226's flag ($+10$ per block model bias) is resolved in 228 as a bug in h188's code; the divisor deficit stands. Mark it where 226 hands over.

File: `GAP_25DEC.md`
Old:
```
Referee h189 on the model bias. Score **47**.
```
New:
```
Referee h189 on the model bias: section 228 finds the $+10$ per block to be a bug in h188's code (one $W$ for the whole block); the divisor deficit ($-0.48$ per divisor) is real, so $V - \sum\Phi = O(d(Y))$ and the conclusion of this section stands. Score **47**.
```

**A4.** Section 228 prescribes the clause "exact for the model sum; $V - \sum\Phi = O(d(Y))$ by divisor ties" for the labels of 206 and 215; neither header carries it.

File: `GAP_25DEC.md`
Old:
```
(proved, checked to $10^{-12}$); on each minimiser cell
```
New:
```
(proved, checked to $10^{-12}$; exact for the model sum $\sum\Phi$, and $V - \sum\Phi = O(d(Y))$ by divisor ties, section 228); on each minimiser cell
```

File: `GAP_25DEC.md`
Old:
```
exact partition of the block into Farey cell passages $(k, n, j)$ (proved, $10^{-9}$);
```
New:
```
exact partition of the block into Farey cell passages $(k, n, j)$ (proved, $10^{-9}$, for the model indicator; the true vertex indicator differs at divisor ties only, $O(d(Y))$ over the band, section 228);
```

## B. Stale labels (Theorem S refereed in 224, h182)

**B1.** File: `THEOREM_N_26DEC.md`
Old:
```
Theorem S, *proved modulo Lemma E* (two computed envelope constants), *unrefereed* (Section 5)
```
New:
```
Theorem S, *proved modulo Lemma E* (sharp form $|A_\gamma(\beta)| \le (\rho - \gamma)^2/2$, extremal value proved, sup computed), *refereed* (h182, section 224 of the log; Section 5), with the unconditional form $|S| \le 3.4X^2Y^{-2/3} + 1.0(\tfrac34Y/X^2 + 5) + 3T_0$, which is $o(\mu_{\rm block})$ for $\eta < 1/6$, so Lemma E is needed on the top block only
```

**B2.** File: `THEOREM_N_26DEC.md`
Old:
```
## 5. Theorem S: the smooth-cell piece (proved modulo Lemma E; unrefereed)
```
New:
```
## 5. Theorem S: the smooth-cell piece (proved modulo Lemma E; refereed h182, section 224 of the log: Lemma J repaired by periodicity, $J \le 1.22/\gamma$ asymptotically and $2/\gamma$ unconditionally; the summation-by-parts constant is $1.31c_AK_0 \le 1.6K_0$; unconditional form $|S| \le 3.4X^2Y^{-2/3} + 1.0(\tfrac34Y/X^2 + 5) + 3T_0$)
```

**B3.** File: `THEOREM_N_26DEC.md`
Old:
```
proved modulo Lemma E; unrefereed h181 |
```
New:
```
proved modulo Lemma E; refereed h182 (section 224); unconditional form $3.4X^2Y^{-2/3} + 1.0(\tfrac34Y/X^2 + 5) + 3T_0$, $o(\mu_{\rm block})$ for $\eta < 1/6$ |
```

**B4.** File: `THEOREM_N_26DEC.md`
Old:
```
proved modulo Lemma E ([h181](../gap/h181/PROOF.md)); unrefereed; Lemma J proved |
```
New:
```
proved modulo Lemma E ([h181](../gap/h181/PROOF.md), refereed [h182](../gap/h182/REPORT.md)); Lemma J repaired ($J \le 1.22/\gamma$ asymptotically, $2/\gamma$ unconditionally, measured $0.89/\gamma$); Lemma E in the sharp form $\lvert A_\gamma(\beta)\rvert \le (\rho - \gamma)^2/2$, extremal value proved, sup computed |
```

**B5.** File: `THEOREM_N_26DEC.md`
Old:
```
1. *Referee Theorem S and Lemma E* (h181). Lemma E is a statement about one explicit function per $\gamma$; a proof from the Farey structure of the envelope would make Theorem S unconditional.
```
New:
```
1. *Referee Theorem S and Lemma E* (h181): done, h182 (section 224 of the log). Theorem S holds with one constant corrected and Lemma J repaired; Lemma E is the clean statement $\lvert A_\gamma(\beta)\rvert \le (\rho - \gamma)^2/2$ (lower bound proved at $\beta = \rho - \gamma$, sharp to $4$ %), its proof via Möbius counts outlined and not written; a written proof would make Theorem S unconditional on the top block (elsewhere the unconditional form suffices).
```

**B6.** File: `THEOREM_K_26DEC.md`
Old:
```
the smooth-cell piece is $o(\mu)$ by Theorem S (unrefereed)
```
New:
```
the smooth-cell piece is $o(\mu)$ by Theorem S (refereed, section 224 of the log; unconditional below the top block)
```

**B7.** File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
(section 219, [h181](../gap/h181/PROOF.md), unrefereed, Lemma E computed)
```
New:
```
(section 219, [h181](../gap/h181/PROOF.md), refereed [h182](../gap/h182/REPORT.md), section 224; Lemma E in sharp form with its extremal value proved, sup computed; unconditional below the top block)
```

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
the smooth-cell piece $S$ is $o(\mu)$ by Theorem S (219, unrefereed)
```
New:
```
the smooth-cell piece $S$ is $o(\mu)$ by Theorem S (219, refereed 224)
```

**B8.** File: `PLAN_GAP_25DEC.md`
Old:
```
closed by Theorem S (section 219, unrefereed, one computed lemma)
```
New:
```
closed by Theorem S (section 219, refereed in 224, Lemma E computed with its extremal value proved; unconditional below the top block)
```

**B9.** File: `WINDOW_PARITY_25DEC.md`
Old:
```
at every $Y$ [219, unrefereed, Lemma E computed]; the night record [220]
```
New:
```
at every $Y$ [219; refereed 224, Lemma E computed with its extremal value proved]; the night record [220]
```

File: `WINDOW_PARITY_25DEC.md`
Old:
```
by Theorem S [219, unrefereed, Lemma E computed], so
```
New:
```
by Theorem S [219, refereed 224, Lemma E computed; unconditional below the top block], so
```

## C. Arithmetic

None. The checks are listed in "What the pass found".

## D. Synthesis additions (sections 226–229)

**D1.** "Added since 47" paragraph: extend the range and add 226–229.

File: `WINDOW_PARITY_25DEC.md`
Old:
```
**Added since 47, the night of 26 Dec and the morning** [179–225]:
```
New:
```
**Added since 47, the night of 26 Dec and the morning** [179–229]:
```

File: `WINDOW_PARITY_25DEC.md`
Old:
```
above $Y^{4/9}$ only cancellation across frequencies, i.e. Theorem N [225].
```
New:
```
above $Y^{4/9}$ only cancellation across frequencies, i.e. Theorem N [225]; a refutation test over $2027$ structured $Y$ near $10^9$ (squares, smooth, prime, $k \cdot s^2$) finds no family with a large single-$Y$ fluctuation, true hull count $D = (V - \sum\rho)/\mu_{\rm block}$ with sd $0.018$–$0.020$ and $\max|D| = 0.076$ [226]; the three-term model equals the true vertex indicator except at divisor ties, $V - \sum\Phi = O(d(Y))$, $O(1)$ on the top block [228]; the rank-two Huxley program for $hY/x + RY/x^2$: Lemma A (first spacing count, proved, the rank-two count is the rank-one count times $28.6/\varepsilon^2$) [227], the second spacing data are rank-one data at translated base points $x_0 + (R/h)(1 - \tfrac32e)$, no new count [229]; what remains is whether Huxley's chain admits interval-dependent phase-carrying weights at the dual merge, with outcomes $\eta < 0.0757$ ($45$ % of the band), $\eta < 0.0439$ ($26$ %, above Farey $1/27$ and Bourgain $8/189$) or nothing, all without an exponent pair and all below the $Y^{4/9}$ ceiling; Theorem N on the top third is untouched [229].
```

**D2.** `PLAN_GAP_25DEC.md`: the rank-two program as the one route still open below the ceiling.

File: `PLAN_GAP_25DEC.md`
Old:
```
(the Farey route's ceiling, sections 197 and 200, refereed)
```
New:
```
(the Farey route's ceiling, sections 197 and 200, refereed; the rank-two Huxley program of sections 225, 227 and 229 could raise the unconditional every-$Y$ range from $1/27$ to $0.0439$ or $0.0757$ with no exponent pair, if the dual merge admits phase-carrying weights, open; a refutation test over $2027$ structured $Y$ found nothing, section 226)
```

**D3.** `LOCATOR_THEOREMS_25DEC.md`, single-$Y$ paragraph: the same two facts.

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
the smooth-cell piece $S$ is $o(\mu)$ by Theorem S (219, refereed 224)
```
New:
```
the smooth-cell piece $S$ is $o(\mu)$ by Theorem S (219, refereed 224); below the ceiling $Y^{4/9}$ the rank-two Huxley program (first spacing count proved as Lemma A, 227; second spacing data translated rank-one data, 229) would give $\eta < 0.0439$ or $0.0757$ without an exponent pair if the dual merge admits phase-carrying weights (open); structured $Y$ near $10^9$ show no large single-$Y$ fluctuation (226), and the three-term model differs from the true vertex count at divisor ties only, $O(d(Y))$ (228)
```
(Apply after B7's second pair, which creates this Old string.)

**D4.** `THEOREM_N_26DEC.md`, Section 1: identify the exceptional set (228) and record the refutation test (226) in the honest statement; add the rank-two program as open item 7.

File: `THEOREM_N_26DEC.md`
Old:
```
off an exceptional set of $x$ that is negligible on every block (Lemma 1 of `THEOREM_K_26DEC.md`).
```
New:
```
off an exceptional set of $x$ that is negligible on every block (Lemma 1 of `THEOREM_K_26DEC.md`). Section 228 of the log (h189) identifies this set with the per-$x$ window $W$ of Lemma D: the model indicator equals the true vertex indicator at every $x$ of the block except at distance exactly $k_{\min}$ from a divisor $d \mid Y$, where the dropped cubic term puts the height on the other side of the integer (rate $0.4$–$0.5$ per divisor); so $V - \sum_x\mathbf 1[\alpha_x \ge a_x] = O(d(Y))$ over the band and $O(1)$ on the top block, below every error term of Theorem R.
```

File: `THEOREM_N_26DEC.md`
Old:
```
The data show square-root cancellation at every $Y$ tested, under registered predictions.
```
New:
```
The data show square-root cancellation at every $Y$ tested, under registered predictions, including $2027$ structured $Y$ near $10^9$ in eight families (squares, smooth, prime, $k \cdot s^2$ among them; section 226 of the log): the true hull count gives $(V - \sum\rho)/\mu_{\rm block}$ with sd $0.018$–$0.020$ and $\max$ $0.076$, the same for every family.
```

File: `THEOREM_N_26DEC.md`
Old:
```
has not been searched beyond recall.
```
New:
```
has not been searched beyond recall.
7. *The rank-two Huxley program below the ceiling* (sections 225, 227, 229 of the log). For $X \le Y^{4/9}$ the frequency-by-frequency route is not closed: a Huxley-type theorem for the two-parameter family $\sum_{h,R}w(h, R)\sum_xe(hY/x + RY/x^2)$ would give the every-$Y$ constant for $\eta < 0.0757$ ($45$ % of the band) or, with a Cauchy–Schwarz merge, $\eta < 0.0439$ ($26$ %), with no exponent pair. Its first spacing count is proved (Lemma A, [h187](../gap/h187/NOTE.md): the rank-two count is the rank-one count times $28.6/\varepsilon^2$ on average), its second spacing data are rank-one data at the translated base points $x_0 + (R/h)(1 - \tfrac32e)$ ([h190](../gap/h190/NOTE.md), registered); open is whether the dual merge of Huxley's chain admits interval-dependent phase-carrying weights $w(h, R)e(RL_I - \nu R/h + R^2\gamma/h)$. This does not touch Theorem N, which is the statement above $Y^{4/9}$.
```

**D5.** `THEOREM_N_26DEC.md`, status table: localise the Lemma E dependence of Theorem R.

File: `THEOREM_N_26DEC.md`
Old:
```
| **Theorem R** | proved modulo Huxley and Lemma E, with the narrow sum defined exactly |
```
New:
```
| **Theorem R** | proved modulo Huxley and, on the top block only ($\eta$ near $1/6$), Lemma E; elsewhere the unconditional Theorem S suffices (h182); the narrow sum defined exactly |
```

**D6.** `GAP_25DEC.md` section 227: point forward to 229 (227 calls the second spacing problem "the single open count"; 229 shows it is no new count and moves the open point to the merge).

File: `GAP_25DEC.md`
Old:
```
Files: [`../gap/h187/NOTE.md`](../gap/h187/NOTE.md), `spacing2.py`, `spacing.json`. The $4/9$ ceiling and Theorem N for the top third are untouched. Score **47**.
```
New:
```
Files: [`../gap/h187/NOTE.md`](../gap/h187/NOTE.md), `spacing2.py`, `spacing.json`. *(Section 229: the second spacing problem is not a new count, its data are rank-one data at translated base points; the open point moves to the merge of the phase-carrying weights.)* The $4/9$ ceiling and Theorem N for the top third are untouched. Score **47**.
```

**D7.** `THEOREM_K_26DEC.md`: Addendum 4 (append at the end of the file, after Addendum 3).

File: `THEOREM_K_26DEC.md`
Old:
```
Two wording corrections to 7.6.3 (interval conditions, primitive indexing), no change of range.
```
New:
```
Two wording corrections to 7.6.3 (interval conditions, primitive indexing), no change of range.

*Addendum 4 (08:57 UTC, h187, h190; sections 225, 227, 229 of the log).* A possible extension of the every-$Y$ range beyond $1/27$ without any exponent pair: Huxley's method for the two-parameter family $hY/x + RY/x^2$ (the tilted function's own Fourier expansion, Section 7.6.6). The first spacing count is proved (Lemma A, [h187](../gap/h187/NOTE.md)): the rank-two count is the rank-one count times a constant $28.6/\varepsilon^2$, not a power of $Y$. The second spacing data are the rank-one data at translated base points $x_0 + (R/h)(1 - \tfrac32e)$, $e = R/(hx_0)$ ([h190](../gap/h190/NOTE.md), registered, no new count). Conditional yields: $\eta < 0.0757$ ($X \le Y^{0.409}$, $45$ % of the band) if the phase-carrying weights merge before the absolute values, $\eta < 0.0439$ ($26$ %, above Bourgain's $8/189 = 0.0423$) by Cauchy–Schwarz at the fourth-root stage. Open: whether Huxley's chain admits interval-dependent phase-carrying weights at the dual merge. The ceiling $X \le 0.9Y^{4/9}$ of every frequency-by-frequency method stands (section 225). Status: conditional, recalled method, unrefereed.
```
(Verify uniqueness of this Old string before applying; it was the tail of the file at 08:57 UTC. If it occurs twice, use the last occurrence.)

## E. Checks with no edit

- Section 229's displacement formula, the fitted $c_2 = -1.502$ against $-3/2$, and the degeneracy $D$ agree with h190's NOTE as cited; P1 fails by the $\tfrac32e$ term and the section says so.
- Section 223's figures ($156$ against $301$, nets $-21.7$ and $-2.5$) agree with `THEOREM_N_26DEC.md` Section 4 ("No part of the narrow range is negligible trivially").
- Section 224's constants ($1.31c_AK_0$, $0.98K_0$, $1.22/\gamma$, $2/\gamma$, $0.89/\gamma$, $3.4X^2Y^{-2/3}$, ratio $\le 1.8$, computed $0.56$) are reproduced in B2–B4 verbatim.
- Section 222's word count and Remark 4.3 agree with the manuscript.
- Header of `GAP_25DEC.md` ("Score **5 → 47**") and the section-13 header of `WINDOW_PARITY_25DEC.md` ("score 47 of 50") are current; no score change in 221–229.
- Clock labels in 221–229 are increasing (08:26, 08:27, 08:32, 08:33, about 08:45, 08:43, 08:46, 08:49, 08:52): 225 ("about 08:45") and 226 (08:43) are out of order by two minutes; 225's label is approximate and was set when the section was written after 226's data arrived. No edit proposed; the main session may change "about 08:45" to "08:42" if it knows the time.
- All `../gap/` links in 221–229 resolve.

Order of application: A, B, D1, D2, B7 then D3, D4, D5, D6, D7. Blocks are independent except D3 after B7.

## Dry run

The applier of CONSISTENCY5–7 (split on `**Xn.`, `File:` then `Old:`/`New:` fences) was run on in-memory copies of the five files at 08:59 UTC: 20 blocks, 27 replacements, every Old string found exactly once in sequence. After application the word "unrefereed" remains once in `THEOREM_N_26DEC.md` (the h180 Fourier-form row, correct), eight times in `THEOREM_K_26DEC.md` (Davenport–Schinzel piece count and older items, out of scope, as noted in section 211), none in the three synthesis notes. Nothing under `/home/bas/praime` was changed by this fork.
