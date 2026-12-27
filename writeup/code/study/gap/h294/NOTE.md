# h294 — the (k,j) pair-correlation structure of the narrow-passage sum

Section **339** of `notes/GAP_25DEC.md`. Folder is `gap/h294`, not `gap/h290`: h290 was
already occupied by the sibling fork that wrote sections 332-337, and overwriting it would
have destroyed its `NOTE.md`, `PREDICTION_ADDENDUM.txt` and `adv2.json`.

Registered before any run: `PREDICTION.txt`, hash in `REGISTERED.sha256`.
Verdict written and hashed before the held-out 1e12 run: `VERDICT_BEFORE_HELDOUT.txt`.
Seed 29400 throughout (not h280's 48244, not h281's 31415926, not h290's 333777).

## Files
- `valid.py` / `valid.json` — P1: h180's eight published figures, via `../h280/passlib.py`.
- `pairs.py` / `pairs_main.json` — the five registered relations at 1e9 and 1e10, 12 random Y each.
- `control.py` / `control.json`, `control.log` — endpoint split, x-adjacency, same-n, injection.
- `price.py` / `price.json`, `price.log` — the post-hoc relation R6 and the price `1 + rho nu`.
- `heldout.py` / `heldout.json`, `heldout.log` — the held-out 1e12 scale, clauses H1-H6.
- `validate.py` — pure-Python recomputation of the headline numbers, no numpy.

## Design, stated because section 334 requires it
One block, `x in (X, 2X]` with `X = floor(sqrt Y)`: a **tiling that begins at the first
piece of the band**, not a sample across it. Section 334 showed that design is its own
worst case at one endpoint, so the endpoint is reported separately from the rest
throughout, never pooled.

## What happened to the clauses
P1 holds (all eight figures, two required). **P2 fails** (R2 null). **P3 fails** (R3 is the
one relation with structure; I registered that it would have none). **P4 is untestable as
registered** — R1's statistic is exactly invariant under the registered null. **P5 fails**
(R5 null; my "by construction" reasoning was wrong). P6 holds. P7 holds. H1-H5 hold,
H6 holds at 3 of 4.

Three of five relations null, one untestable, and the fifth turned out to be a 90 % shadow
of a relation I never registered.
