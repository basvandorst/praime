# h257 — idea 33: batch Kronecker decisions over the Farey family

Registered `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) before any run; the
verdict was written to `VERDICT_BEFORE_HELDOUT.txt` and both hashed before the
held-out Y = 1e14 run.  Clock: started 12:36 UTC, 27 Dec 2026.

## Verdict

**Disproved.**  The emptiness premise is true — and it matters, because it is the
one place in the whole plan where the output-size floors of sections 286/288/293
do not bind.  But no certificate can span two cells, so the hierarchy has no
internal nodes and degenerates to its Y^(1/3) leaves.

## Scope note (brief was wrong)

My brief said idea 33's killer "is cut off mid-sentence in the file".  It is not:
`IDEAS_50_26DEC.md` carries it in full — "Kills it: emptiness across cells is a
statement about Y's band divisors, which is the information we are trying to
compute (idea 50)."  The parent's earlier read truncated at 700 characters.  The
killer is correct, and item 4 of the section gives its root-level form.

## What was measured

1. `mine.py` — Farey-cell tiling of the band, exact-integer shell predicate per
   column, per-cell occupancy, the single-tangent certificate at B = 1,2,3,4,8,
   and the cell-to-cell phase increment.  Y = 1e8, 1e10, 1e12, held out 1e14.
2. `diag.py` — where the B=1 certificate lives: bucketed by cell length and by
   the exact model error E in periods.
3. `rand.py` — control on random Y for the shell-count law.
4. `rcert.py` — control on random Y for the certificate (6 Y per scale).
5. `cert2.py` — POST-HOC, after the held-out run: the degree-2 certificate.

All emptiness and divisibility tests are exact integers (int64 is exact to
9.2e18, so 1e14 is safe); the tangent and quadratic fractional parts are exact by
  {L(t)}  = (Y*(x0-t) mod x0^2)/x0^2
  {L2(t)} = (Y*(x0^2 - x0 t + t^2) mod x0^3)/x0^3.

## Load-bearing numbers

* Non-empty fraction of cells: 0.0454, 0.0161, 0.0049, 0.0018 (1e8→1e14).
  Output = shell count = 39, 70, 101, 178, i.e. h*ln(A/z): polylog.
  The 39 at 1e8 reproduces Theorem W's own numeric in section 141.
* Tangent certificate: 0.046 of empty single cells at every scale; **exactly 0**
  for every B >= 2 — 310,032 empty multi-cell blocks — and 0 false positives in
  ~650,000 blocks.  Certification needs E < 1/2 period; measured median E per
  cell is 0.81–0.84, and the certified fraction is 0.36–0.45 at E < 0.3,
  0.17–0.18 at E in [0.3,0.5), and 0.0000 at every E >= 0.5.
* Phase increment across cells: median distance to 0 = 0.2526, 0.2588, 0.2499,
  0.2497 vs 0.25 for uniform; fraction below 0.05 = 0.1002, 0.0943, 0.0998,
  0.0989 vs 0.10.  Exactly uniform — no smoothness.
* Degree-2 certificate (post-hoc): certified fraction 0.921/0.680/0.364/0 at
  B = 1/2/4/8 (1e8) and 0.955/0.794/0.499/0.121/0 at B = 1/2/4/8/16 (1e10),
  against the derived reach Y^(1/12) = 4.6 and 6.8.

## Failed clauses

* **C1 failed** at h = ceil(ln Y): ratios 0.669/0.760/0.783 against a registered
  [0.80,1.25].  Cause: Theorem W's O(h) term is 20–33 % at ln(A/z) = 3.1–4.6 and
  my interval ignored it.  Held at h = ceil(ln^2 Y) and at the held-out 1e14
  (1.004).
* **C3's first clause failed**: the tangent certificate reaches 0.046 of single
  cells, not the >0.5 I registered.  The certificate is weaker than I allowed;
  the clause that carries the verdict (B >= 2 gives exactly 0) held everywhere.
* C2, C4, C5, C6 held; both C7 held-out clauses held.

## Retracted as artefacts of Y = 10^k (caught by the random-Y controls)

* `#S = h(ln(A/z) - 1)` fits 1e8/1e10/1e12 to 39.3/39, 68.2/70, 101.1/101 — but
  random Y give ratios 1.042/1.291/1.029 to h*ln(A/z) and the held-out 1e14 gives
  1.004.  **Not a law**: 10^k is divisor-rich and its divisors are never shell
  columns.  Not claimed anywhere in the section except as a retraction.
* "Every certified cell has ell = 1", true at 10^k, is also an artefact: random Y
  certify cells up to ell = 50, 20, 471.  Correct statement: at most one cell.

## Owed

* The degree-2 reach Y^(1/12) is derived and measured at two scales, not proved.
* No cost exponent is measured; Theta(Y^(1/3)) is the leaf count, a lower bound
  on the tree only because no internal node certifies.
* The hatch: an emptiness *decision* over a super-cell range is weaker than the
  exact degree-2 floor *sum*, so section 285's class-number hardness does not
  transfer.  Nothing here excludes a degree-2 emptiness oracle.
