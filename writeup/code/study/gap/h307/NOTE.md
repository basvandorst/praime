# h307 — audit of the powers-of-ten measurement grid (section 352)

Task: section 349 found the standing "first piece is the extreme of every statistic" warning is
conditional on c = Y - x0^2 being o(x0), and that every scale 10^(2k) is a perfect square with
c = 0. How much of the project depends on the grid?

Answer: four of five sections are clear, one owed item is answered, two controls are retired.
The grid's fault is **even** powers of ten, not powers of ten.

## Files
- `PREDICTION.txt`, `REGISTERED.sha256` — registered before any run beyond the two identities quoted in D1/D2.
- `VERDICT_BEFORE_HELDOUT.txt` — written before `heldout.py` ran; hashed into REGISTERED.sha256.
- `grid.py` — shared helpers: piece(Y) = (x0, c, l, M) with l = Y^(2/7), M = sqrt(l); exact
  integer membership tests for S_- and S_+ via r = Y % D.
- `run_struct.py` -> `struct.json` — P3, the forced initial segment, derived vs measured.
- `run_gap.py` -> `gap.json` — the g = dist(c, x0*Z) law; first-piece vs interior at the same Y.
- `run_q2.py` -> `q2.json` — P5, section 337's Q at generic c (`run_q.py`/`q.json` is the
  superseded first attempt with u = r/D, kept because its failure is disclosed in the section).
- `run_v.py` -> `v.json` — P2, V/n^2 at the band top by exact integer accumulation.
- `run_grid.py` -> `grid_check.json` — P6, the recommended grid's own bias.
- `heldout.py` -> `heldout.json` — Y = 10^13 and a random Y near 10^13, seed 777013.

## Derivations used
- 0 <= c <= 2 x0, since (x0+1)^2 = x0^2 + 2x0 + 1 > Y. Hence beta - 1 = c/x0^2 <= 2/x0 always.
- Y = (x0+t)(x0-t) + (t^2+c), so r_t = (t^2+c) mod (x0+t) exactly.
- t in S_- needs t^2 + c = small (mod x0), solvable near t0 = sqrt(k x0 - c) for ANY integer k,
  so the exposed family is g = dist(c, x0 Z) < x0/M, of density ~ 2/M.
- V = n + 12 sum_{d<n} (n-d) B2({d*frac}) with frac = c/x0^2; accumulated as integers via
  12(n-d)B2(p/q) = 2(n-d)(6p^2 - 6pq + q^2)/q^2, q = x0^2, p_d = (c d) mod q.
  At c = 0 every p_d = 0 and the sum telescopes to exactly n^2.

## What I got wrong
- D3 as registered covered only k = 0; the wider g-law came from a row of my own table
  (Y = 999999999989, T = 0 yet the full excess), not from prediction.
- P5's band [0.45, 1.10] was derived from the half-normal median — a median registered against a
  mean-scaled null, i.e. the project's own sixth limits axis, added hours before I used it.
- First Q implementation used u = r/D instead of the rescaled M r/D, off by a factor ~45.
