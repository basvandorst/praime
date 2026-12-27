# Revision 3 of the barrier paper — what changed and what forced it

Started as a byte-for-byte copy of `../h286/PAPER_BARRIER_REV2.md` (1045 lines → 1148).
No proposition's mathematics was altered except where a section listed below *replaces* a
derivation with a correct one. `notes/PAPER_BARRIER_27DEC.md` and `notes/PLAN_GAP_25DEC.md`
were not touched; this is proposed text.

| # | change | forced by |
|---|---|---|
| 1 | Abstract: "threshold $2\sqrt\ell$ **by proof**" → "derived in §7.1 from the *centred* remainder of Proposition BR4, with one measured input and one named exception" | 332 item 2, 333, 334 |
| 2 | *What is proved* table, row 13: the collapse now reads "**at and above** the balance point", with the coefficient $(1-1/M)/2$; status split into identity-proved / threshold-derived-with-one-measured-input / one-exception-removed-in-closed-form | 332, 333, 334, 335 |
| 3 | §7.1: the whole threshold paragraph replaced. Revision 2's derivation substituted the mean $\lvert S\rvert = 2\ell/M$ into $\lvert E\rvert \le \lvert S\rvert/M$ — Lemma CC's own error class, and contradicted by $\max\rho = 1.86$. Replaced by **Proposition BR4** (exact algebra: centre both sums, the shift is $-\Delta/(2M)$), which gives $M \ge 2\sqrt\ell$ from $\lvert S\rvert < M$ with $\rho \le 1.86$ as the one measured input, and which **holds at the operating point $M = \sqrt\ell$ where the coefficient $1/2$ fails** on 8.0 % / 4.0 % of pieces | 332 items 2–3, 333 |
| 4 | §7.2: the bounded-cover figures marked as band-only, pointing to the new §7.2a | 334 item 5 |
| 5 | **New §7.2a**, the first piece of the band: the exact residue formula $r_t = x_0^2(t^2+c) - cx_0t + ct^2 \bmod x_0^3$, the forced interval of length $\lfloor\sqrt{x_0/M}\rfloor$ (measured exact at six scales), the unbounded law $\rho \approx 1 + Y^{1/28}/2$, the exclusion of divisor richness and of squares, the two figures it falsifies, and the five-term closed form that removes it at $O(1)$ cost | 334, 335 |
| 6 | **New §7.4a**, the mismatch branch read as a composition: not circular (BR2 bounds *output*, F1 locates *cost*) but **empty of barrier content**, hence §7.1's hole is one object and not two; plus the cut-consistency check ($\varepsilon_{\max} = 1/\sqrt\ell = 1/M$ exactly at the $C = 1/2$ cut) and the one identification that does not survive ($Y^{1/6}$ against $Y^{1/7}$) | 332 items 1, 4 |
| 7 | *Corrections* table: four new rows — the threshold's withdrawn proof; "above" → "at and above" with the coefficient; the bounded-cover figure; and the adversarial piece being the band's first piece and **not** divisor-aligned $x_0$, which six earlier sections had assumed | 332, 333, 334 |
| 8 | *Limits*: a **fifth axis**, "read off a batch that is its own worst case", with the methodological lesson stated against ourselves — a band's endpoint must be tested separately from a sample of the band | 334, 335 |

## What did not change

- No exponent, no table entry, no floor's exponent. Items 1–8 move constants, ranges, coefficients
  and attributions only.
- §§1–6, 8–10 are untouched except for change 8's insertion in *Limits*.
- The hole is still $\Delta$ together with (H1)/(H2), and the paper still claims no lower bound.

## Still owed after this revision

- §310 has no source for the Estermann functional equation (the file cited runs on
  Bombieri–Iwaniec: 0 hits for Voronoi/Estermann/Kloosterman, 11 for Bombieri).
- Coppersmith 1996, Howgrave-Graham 1997, Shanks 1969 unread to primary standard.
- Hypothesis K and the $c_f\sqrt\ell$ law are the same unproved demand (§328).
- §335 item 3's super-cancellation (the leftover at the first piece cancels 5–25× better than
  square root) is measured, unexplained, and deliberately not used anywhere in the paper.
