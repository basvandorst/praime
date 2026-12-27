# h285 — pointwise vs average-over-Y audit of the 49/50 floors

Fork h285, 27 Dec 2026. Registration `PREDICTION.txt` (sha256 in `REGISTERED.sha256`), verdict
hashed before the held-out run (`VERDICT_BEFORE_HELDOUT.txt`, hash appended to the same file).
Seed 20261227285, chosen so as not to collide with sections 314, 316 or 318. Scripts `audit.py`
(all measurements), `r1check.py` (Proposition R1 in exact integers); data `main.json`,
`heldout.json`, `r1.json`. Section text in `SECTION.md` (section 329 of the log).

## Task

Audit every floor in the 49/50 case for the pointwise / average-over-Y distinction raised by
section 325's referee report on Theorem SS, and answer whether a barrier case built on averaged
floors forbids anything pointwise.

## Verdict

The case is **not** weaker. Averaging is not the defect (Lemma IO: a barrier against "polylog at
every Y" needs the floor at infinitely many Y only, so an average lower bound is more than enough,
and the thinness of the hard set is irrelevant because the project's rule demands every Y). The
real defect is a **direction error** (Lemma CC: min is concave, so the balance evaluated at the
mean count bounds the mean cost from above, not below). What rescues the floors is concentration,
not averaging: the near-divisor count has size Y^(1/4) and relative fluctuation O(Y^(-1/8)).

Section 311's measured Y^(-1/8) deficit and section 325's "averaged" diagnosis are **the same
phenomenon** — the sqrt(count) fluctuation of a count of size Y^(1/4). Neither is an anomaly, and
nobody had connected them.

## Measurements

- CV(rho_ND) = 0.1498 (1e8, n=60), 0.1297 (1e10, n=60), 0.0627 (1e12, n=24, held out) against the
  Poisson values 0.0841, 0.0473, 0.0266; overdispersion 1.78, 2.74, 2.36; fitted decay exponent
  -0.0946 against -1/8 (1.5 sigma, three points).
- c(Y) = min_M[M+|ND|]/(2 sqrt2 Y^(1/4)): fraction below 1 = 0.667, 0.433, 0.625; medians 0.9794,
  1.0078, 0.9933; min 0.8479, 0.8998, 0.9377.
- rho_ND over 150 random Y at 1e8: min 0.6486, median 1.0110, CV 0.1618.
- Per-piece contrast at Y = 107777777, 40 pieces, error-1 cut: CV(rho_pc) = 0.2441 (min 0.444,
  max 1.586) — larger than the global CV, reversing my registered expectation.
- Proposition R1 re-verified in exact integers at three further (Y,M): 0 mismatches.

## Failed clauses

C1 (both main scales), C3 (at 1e10), C4 (comparative half, reversed), H1 (first half, decisively
at 1e12 — and that failure is the finding). C2, C5, C6 and H1's second half hold. Three of my seven
registered dispositions were wrong, all in the direction of expecting more fluctuation than exists.

## Scope

Four amendments are proposed in `SECTION.md` item 8 (to sections 293.4, 288.3 and 314 parts (i) and
(ii)), with the sentences quoted and their replacements given; none was applied here, and
`notes/PAPER_BARRIER_27DEC.md`, `notes/PLAN_GAP_25DEC.md` and `gap/h279/` were not touched. A
paragraph for the barrier paper is in item 9.
