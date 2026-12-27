# CHANGES6 — revision 6 against revision 5

Base: [`../h306/PAPER_BARRIER_REV5.md`](../h306/PAPER_BARRIER_REV5.md), copied byte-for-byte
(md5 `203969d2d47a77fd5ebd866153d58ec5`, verified before editing). 1539 → 1913 lines.
**No proposition's mathematics is moved.** Eleven changes; the forcing section is named for each (changes 10 and 11, folding in §§355 and 354, are at the end).

## What each revision is, since the files cannot all be told apart by their headers

| revision | path | section | what it is |
|---|---|---|---|
| 1 | [`../h279/PAPER_BARRIER_REV.md`](../h279/PAPER_BARRIER_REV.md) | §323 | first parallel draft of Bas's note |
| 2 | [`../h286/PAPER_BARRIER_REV2.md`](../h286/PAPER_BARRIER_REV2.md) | §330 | five referee passes applied; found the per-piece floor still binding Monte Carlo in §8's table after §7.1 withdrew it |
| 3 | [`../h292/PAPER_BARRIER_REV3.md`](../h292/PAPER_BARRIER_REV3.md) | §336 | the four sections of that evening; **self-identifies as "Proposed revision 2"** and contains no occurrence of "revision 3" — tell it apart by its path |
| 4 | [`../h303/PAPER_BARRIER_REV4.md`](../h303/PAPER_BARRIER_REV4.md) | §348 | §§340–345; withdrew "reachable by nothing known"; added the sixth limits axis |
| 5 | [`../h306/PAPER_BARRIER_REV5.md`](../h306/PAPER_BARRIER_REV5.md) | §351 | K refuted → K′ installed, with the universal-$\varepsilon$ correction; seventh limits axis |
| **6** | **`PAPER_BARRIER_REV6.md`** | **§356** | **K′ → K″ (what the proof consumes); the interval becomes a theorem; §353's withdrawal; §352's grid audit** |

## The nine changes

1. **Preamble** — retitled to revision 6; lineage and coverage extended to §353; a new paragraph
   stating why this revision exists. The claim in my directive that revision 5 "inherited revision 3's
   identification problem" is **false** and no change was needed: revision 5 identifies itself
   correctly and sets out the lineage. *(Forcing: §§350, 353.)*
2. **Preamble, the refutation's grounds** — the sentence resting K's refutation on flatness in $m$ is
   rewritten to rest it on the **weight's collapse** alone, with the flatness demoted to a parenthesis
   that says why it cannot carry the argument. *(Forcing: §353.)*
3. **§5.1d item 0, new** — §353's independent replication and its **withdrawal of §347's first
   clause**: K's left side is $T_m$ only for $m \le 3$ (true/model ratio table at three $Y$ agreeing
   to $0.01$), so §347's item 2 operates outside the range where the objects agree. Plus §353's two
   further findings: the phase $2\sqrt{YL}$ is **correct** to $0.0176$ turns yet randomises at the same
   $m \approx 5.7$ as the weight collapses (the mechanism's third face), and §349's grid condition does
   not reach the harmonics. *(Forcing: §353.)*
4. **§5.1d item 2** — the phrase *"which is what every measurement sits on"* is corrected: §347's
   floor compares a measured **median** against the null's **rms**, and the Rayleigh median is
   $0.83255\sqrt{|N|}$, so the medians sit $1.12$–$1.29$ above it. The excess is real, harmless
   (inside $Y^{\varepsilon}$) and **is** K″'s constant. *"Exactly on the floor"* is retired.
   *(Forcing: §353.)*
5. **§5.1d item 4, new** — the data support K′ at the **maximum**, not only the median:
   $\sup_{m\le M}|T_m|/\sqrt{|N|\ln M}$ is $1.19$–$1.33$ across nine $Y$ with no trend. *(Forcing:
   §353.)*
6. **§5.1d item 5, new — the central change.** $W$ is spread uniformly across dyadic octaves, so
   Theorem N consumes a **mean square per octave**, not a pointwise bound: **Hypothesis K″** replaces
   K′ as the load-bearing conjecture, with the chain
   K′ ⟹ K″ ⟹ Theorem N ⟹ point 48 stated explicitly and each arrow checked in exact rationals
   (CHECKS6 C1–C3). **New here:** K″'s own $Y^{\varepsilon}$ is not free — it needs
   $\varepsilon < 1/6$, twice K′'s $1/12$ — and the paper quantifies it universally, as revision 5 had
   to do for K′. The constant $1.4$ is recorded as **predicted** ($1/\ln2 = 1.4427$, three independent
   routes), with its **mechanism owed** and explicitly not short-range. *(Forcing: §§350, 353.)*
7. **§5.1e, new section** — the interval theorem, the dichotomy, and the large sieve:
   - the full interval satisfies the pointwise bound **provably** for $m = Y^{o(1)}$, by the
     second-derivative test at $y = m$ rather than $y = Y^{1/3}$, so the pair $(1/2,1/2)$ that
     §5.1a's table calls "worse than trivial" is the right tool — **the whole difficulty is the
     indicator $1_N$**;
   - the dichotomy on $1_N$ (cut into $P$ passages, or expand in Fourier) with both horns priced,
     carrying §350's caveat **verbatim** that it covers the two standard treatments and is *not* a
     proof that no method does better;
   - the derivation that there is no curvature to exploit on a typical passage
     ($|f''|\ell^2 = 1.21mY^{-1/6} < 1$), which gives §324's Dirichlet kernel from the curvature and
     explains why $m^{\ast}$ is $2$–$4$ and not $Y^{1/6}$;
   - the large sieve's failure, half of it needing no measurement.
   *(Forcing: §350.)*
8. **§5.3, new section** — §§349/352's grid audit: the two structural identities that clear §5.1b's
   band-top findings of any side condition ($0 \le c \le 2x_0$ always), the exposed family
   $g = \mathrm{dist}(c,x_0\mathbb Z) < x_0/M$ of which $c = o(x_0)$ is the $k=0$ case, the correction
   that the fault is **even** powers of ten, the two of §334's controls that are not controls, and the
   **reporting convention** ($g/(x_0/M)$ beside every first-piece figure; random $Y$ is diagnosable,
   not safe, since $13.5\%$ of draws land in the family). *(Forcing: §§349, 352.)*
9. **Tables and limits** — row 19 of *What is proved* rewritten onto K″ with the chain; **rows 26 and
   27 added** (the interval theorem; the dichotomy). **Seven rows added to Corrections**, five of them
   against revision 5 or its sources and two against §350 (see below). The fifth limits axis is
   **sharpened** by §§349/352 into its two distinct faces — a batch extreme at one endpoint within a
   $Y$, and a grid of test points sharing an arithmetic accident across $Y$ — rather than an eighth
   axis being invented; §353's own failure mode is explicitly the **seventh** axis and needs no new
   one. *Measured, with no proof* now leads with K″ and its unexplained $40\%$ excess.
   Conjecture **RL1** is named, and its rate measured at a third scale. *(Forcing: §§349, 350, 352,
   353.)*

## Contradictions found

Three, two of them new and both against §350 — recorded in Corrections and in CHECKS6:

- **§350's horn (a) display mixes a per-passage term with a summed one** (C5 i). The first term
  $2.93\sqrt m\,Y^{-1/12}$ is per passage; summed over $P = 0.447Y^{1/3}$ passages it is
  $1.302\sqrt m\,Y^{1/4}$, while the second term in the same display *is* summed. The conclusion is
  unaffected — the endpoint term dominates for $m < 0.243\,Y^{1/3}$ — and revision 6 states the
  consistently summed form.
- **§350's "exceeds the trivial $Y^{1/2}$ for all $m < Y^{1/6}$" drops its constant** (C5 ii). The
  exact threshold is $m < 0.0999\,Y^{1/6}$; at $m = Y^{1/6}$ the endpoint term is $0.316Y^{1/2}$,
  below trivial, so the claim fails at its own stated endpoint. The same constant is kept correctly in
  §350's *other* threshold, so it is a transcription slip.
- **§350's large-sieve threshold $M \gtrsim Y^{5/6}$ is not reproducible** from its own measured
  $\delta^{-1} \asymp |N|^2 \asymp Y$, which gives $M \gtrsim Y^{1-o(1)}$ (C8). Revision 6 states the
  derivable figure; the verdict is strengthened, not weakened.

The third is the one I was sent to apply: **§350 against revision 5**, where §350 is right — Theorem N
does not consume K′.

## What my directive got wrong

One item, predicted in `PREDICTION.txt` (P5, prior $0.75$) and confirmed: **revision 5 did not inherit
revision 3's identification problem.** It names itself "Proposed revision 5", sets out the full
lineage, and `CHANGES5.md` already carries a table of what each revision is. Nothing else in the
directive was false; its seven "must go in" items all check out against the log, with the two
refinements that §350 states the interval theorem for **K′** (K″ on the interval follows, being
weaker) and restricts it to $m \le Y^{\varepsilon}$, a restriction the directive omitted and revision 6
states.

## Still owed after this revision

- **K″ is unproved**, and its constant's mechanism is unexplained: the $40\%$ excess is not
  short-range ($\rho_m(1) = -0.0056$ reconstructs $0.988$), and a sum of many small positive
  correlations out to the passage length $\approx96$ is the untested candidate.
- **K″ is verified only for $M \le 2000 \lll M_0$**, and the held-out point used $M = 600$ where the
  open scales used $M = 2000$, so those two are not strictly comparable (§350's own caveat).
- **Conjecture RL1** is named but not proved; only its rate is now measured.
- **Montgomery's inequality** is still used in its textbook form, cited from memory — not at §341's
  primary-source standard (§350's owed item (v), repeated rather than removed).
- **§347's $|T_1|$ item** stands: $|T_1|$ runs $0.95$–$12.01$ over nine $Y$, so the factor $67$ is a
  median and not a law.
- **What is still open about the constant** is only *why* $d^{\ast}$ sits at $0.74\,\ell$ — §354
  located the carrier but not the cause.
- **A proof of K″ that keeps the kernel's oscillation** is not excluded by anything in this paper;
  only the counting family is.

## §§354 and 355 landed during drafting and are folded in (changes 10 and 11)

My registered prior P1d was $0.60$ that a sibling would force a substantive change to §5.1d item 5.
**It did**, and against this revision's own first draft as much as against §350:

- **K″ survives every attack §355 mounted**, including its own registered refutation hypothesis, which
  died by a measurement that reversed its sign. Verdict (ii) of the three I had listed — the modal
  outcome I predicted at $0.45$.
- **The constant $1.4$ is a genuine $+40\%$ off-diagonal excess, not a prediction.** The diagonal alone
  gives exactly $M|N|$, so the null expectation of $R$ is $\mathbf1$, not $1.4427$. §350's Rayleigh
  derivation is true but is *a restatement of the measurement, not a mechanism* — and my first draft
  repeated it as "a prediction, not an excess". **Withdrawn in §5.1d, in CHECKS6 C6, in the
  *Measured, with no proof* list, in row 19 and in Corrections.** The mechanism is now the one
  unexplained number in this branch: not short-range in $m$ (§353), not divisibility (§355 item 3).
- **$M_0$ was never defined**, and the bound is *false* for large enough $M$: $R_{\rm oct}$ falls from
  $1.4$ to $1$ once $M \gtrsim 2|N|$, exactly as the diagonal expansion demands. Fixed here to the
  cutoff of Theorem N's harmonic expansion, with §355's octave table carried as the confirmation of the
  null that it is. §355's observation is recorded verbatim in Corrections: *three nights running a
  hypothesis of this project has carried a quantifier that does not carry its conclusion* — K over
  $m$, K$'$ over $\varepsilon$, now $M_0$.
- §350 measured the **cumulative** sum while stating K″ **per octave**; no octave inside $m\le2000$
  exceeds $1.9$, so nothing was hidden, **but that was luck rather than design**, and the per-octave
  measurement is §355's.

This is the second time in one evening that a paper revision installed a hypothesis a sibling then
repaired within the hour (revision 5 → §350, revision 6 → §355). The pattern is worth stating: a
drafting pass should not be the thing that fixes a hypothesis's quantifiers, and three have now been
fixed that way.

## §354 is folded in as change 11 — it closes what §355 left open

Both siblings landed before this revision was committed, and they agree against §350 on the constant
while §354 adds two things no earlier section had:

- **Lemma PC and the pigeonhole barrier (new row 28, new §5.1e(v)).** The reduction of K″ to a pair
  count is an **identity** (verified to $1.2\cdot10^{-13}$), and that is precisely what kills the
  route: bounding the pair sum by absolute values *is* the large sieve and loses by the derived factor
  $|N|(1+\ln M)/M$ (confirmed to $5\cdot10^{-7}$), because $|N|$ points in $[0,1)$ put
  $|N|^2/M - |N|$ pairs within $1/M$ **by pigeonhole alone**, whatever the arithmetic of $N$. So
  **every proof of K″ must exhibit cancellation inside a Dirichlet kernel**; no counting argument
  reaches it. With §5.1e(ii)'s dichotomy this bounds the open problem on both sides — not by cutting
  $N$ up, not by expanding its indicator, not by counting its pairs. §354's caveat (iv) is carried: a
  proof that *keeps* the kernel's sign is not excluded.
- **The mechanism of the $1.4$, located.** §355 and this revision's draft both recorded it as open.
  §354 finds the off-diagonal is carried **entirely by cross-passage pairs at $d^{\ast} \asymp
  Y^{1/6}$**, the Farey-cell scale, with $d^{\ast}/\ell = 0.74\pm0.03$ at four scales and
  same-passage pairs contributing $-0.03$ to $+0.01$. Three candidates are refuted in the same place
  (short-range in $m$, divisibility, long passages). Only *why* $d^{\ast} = 0.74\ell$ is still open.
- **K″'s evidence is widened**: the constant is $1.26$–$1.52$ over **ten** $Y$ from $10^8$ to
  $10^{13}$ — perfect squares, square$+1$, highly composite and random alike — against §350's four.

Taken together, §§354 and 355 are an independent confirmation of K″ from two directions and a joint
correction of §350's explanation of its constant. My registered P1a (that §354 would return a proof
that stands) was $0.15$ and is **wrong in the useful direction**: it returned an impossibility for a
whole family of proofs, which I had not listed as an outcome.
