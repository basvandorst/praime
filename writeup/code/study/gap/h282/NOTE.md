# h282 — adversarial referee of the barrier-paper revision (section 326)

Target: [`../h279/PAPER_BARRIER_REV.md`](../h279/PAPER_BARRIER_REV.md) and its
[`CHECKS.md`](../h279/CHECKS.md), the proposed revision written as section 323. Compared against
[`../../notes/PAPER_BARRIER_27DEC.md`](../../notes/PAPER_BARRIER_27DEC.md) (Bas's file, not edited)
and the sections cited. The report is section 326 of the log, duplicated here as
[`SECTION.md`](SECTION.md).

**Verdict: minor revision.** No proposition's mathematics is wrong. Six fixes, all to wording,
labelling or scope; with them the document is publishable as the project's statement of the barrier.

Objections were registered and hashed before any was checked ([`PREDICTION.txt`](PREDICTION.txt),
[`REGISTERED.sha256`](REGISTERED.sha256)). Seed 20261227822, chosen here and not shared with
h270/h272/h274/h277 — two earlier sections collided on a shared seed convention.

## Dispositions

| # | objection | disposition |
|---|---|---|
| O1 | the abstract keeps "forced to $\ge 1/2$ by the size of the answer", which §7.1 withdraws | **upheld** |
| O2 | the thesis is stated without the model qualifier its exclusivity half needs | **upheld in part** |
| O3 | "corroboration" overstates what a coinciding closed form gives | **upheld** (wording) |
| O4 | the Li quotation boundary is drawn too wide | **withdrawn** — it is Li's own wording |
| O5 | $K^9$ versus $K^{10}$ | **withdrawn** — both correct, both Li's |
| O6 | §0 undercuts the paper without an answer | **withdrawn** — answered twice |
| O7 | a retraction is spurious or hides something true | **upheld in part** — `CHECKS.md` item 2 only |
| O8 | the limits grading misfiles something | **upheld in part** — two labelling defects, no misfiling |
| O9 | arithmetic spot-checks | **withdrawn** — all exact |
| O10 | the Proposition 3 enumeration reading | (a) **withdrawn**, sound; (b) **upheld**, scope |

Seven of ten registrations matched. **Three misses, reported as such:** O4 (registered upheld,
withdrawn at the source), O7 and O8 (registered withdrawn, upheld in part).

## The one substantive restriction (O10b)

Theorem BR's $S$ is defined by the *near-integer* condition on $r_t$, and $R(S) = \sum_{t \in
S}\psi(P(t))$. Proposition 3 charges **two** $\Theta(\ell/M)$ terms — near-integer corrections and
Proposition 2's floor mismatches — and Proposition 2 calls them only "the same order", never the
same set. The revision's "the entire contribution of the exceptional set is one integer" reads as
covering both. The extension is true and one line (BR's proof applies with the Taylor error
$\varepsilon(t)$ in place of $1/M$, remainder $\sum_t\varepsilon(t)$), **but only at the
error-$1/M$ cut**; at the error-$1$ cut, which is the cut Proposition 3's table was computed for,
the remainder is unbounded. That caveat belongs in §7.1.

## Two strengthenings the revision can take

1. **Theorem BR's threshold is $2\sqrt\ell$, with proof, not $4\sqrt\ell$ with a measurement.**
   $|E| \le |S|/M \approx 2\ell/M^2 \le 1/2 \iff M \ge 2\sqrt\ell$; at $M = 4\sqrt\ell$ the bound is
   exactly $1/8$ for every $\ell$ ([`chk.json`](chk.json)). So §316's "$100\,\%$ of $127$ pairs" is a
   corollary of the theorem, not independent evidence for it.
2. §7.4's table should separate *circular* from *expensive*: by §321 only the
   $\varepsilon$-accurate route is circular, and the Gauss-sum route only at a divisor-aligned cut
   point. An expensive route can be rescued by a faster primitive; a circular one cannot.

## Checks

[`chk.py`](chk.py) → [`chk.json`](chk.json), exact rationals and symbolic identities: $C_d$ and its
limit $4e$; $T(d,C)$ collapsing to $(d+3)/(2(2d+3))$ with symbolic difference **exactly $0$** and to
$Y^{1/2}$ at $C = 1$; the nine-entry row; $c^{\ast\ast}(d)$ with degree-2 impossible, degree-3 an
exact knife-edge and degree-4 slack exactly $1/22$; the two caps on Li's degree with $R = 4$ the
unique optimum; $7/22 < 9/28 < 1/3$; and Theorem BR's bound at $M = 4\sqrt\ell$.

Citation checks were made against the de-hyphenated `references/Li_2609.29949.txt` (the extraction
splits words across lines and uses ligatures, so a plain multi-word grep fails) and against the
§§305, 306, 311 passages §0 cites — all three say what is attributed to them. No code from
[`../h279`](../h279) was reused.
