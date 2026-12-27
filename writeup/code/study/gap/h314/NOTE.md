# h314 — the prime bias in d*, section 359

Task: explain section 357's owed item, ρ_p = 1.6–1.8 with the top eight c_d at
Y = 1e10 all prime.

**Answer: small-factor-freeness, as a one-parameter law.** Each prime p | d costs
the separation κ/p of the detrended off-diagonal contribution, κ ≈ 0.65/W ≍
Y^(-1/6); primes are the empty product. χ²/dof for c_p = −κ/p is 0.11–0.33 at
the three best-powered scales against 2.63–13.39 for no p-dependence.

**Second finding: the two hypotheses are not separable in principle** below
Y ≈ 1e13, because every composite in the window [d*/2, 3d*/2] has a prime factor
≤ sqrt(1.5 d*) while the first composite with no factor ≤ 13 is 289. Derivation
in SECTION.md item 4. No future run should attempt the separation below that.

## Files
- `PREDICTION.txt`, `REGISTERED.sha256` — registered 20:38:22 UTC (P0 first),
  verdict hashed 20:46:17 UTC before the held-out Y.
- `VERDICT_BEFORE_HELDOUT.txt` — open-scale verdict plus H1–H7; 7 of 7 hold.
- `pl.py` — copy of h312/pl.py (which mirrors h280/passlib.py). Not rebuilt.
- `mach.py` — P0: pl.py vs passlib (7 of 7 exact); my own c_d vs section 357.
- `cls.py` — class means, detrending, P3 (npair), P4 (8-of-8), P5 (permutation).
- `part.py` — head-to-head predictors and partial correlations.
- `ext.py` — composites-only extrapolation to S = 0, per-prime coefficients.
- `kap.py` — weighted fit of c_p = −κ f(p) for f ∈ {1/p, 1/(p−1), 1/p², 1}.
- `mach.json`, `cls_3.json`, `part_1.json`, `ext_1.json`, `ext_3.json`.

## Scales
Open: 1e8, 1e9, 1e10 (registered) and **1e12 (added, disclosed)** — the
registered SPF7 class is empty at 1e8 and 1e9, which I should have derived
before registering. Held out: Y = 136605981358 from random.Random(3141592),
c/x0 = 0.9279, not a square, not a power of ten, outside section 352's family.

## Faults
- P1 untestable as registered: a class registered without deriving that it has
  members. New form of the plan's recurring registration fault.
- P2's mechanism (divisor count in the narrow-k window) refuted as the carrier,
  with my 0.40 prior on it wrong; its statistic holds at 5 of 5 but Dnar is a
  shadow of the density.

## Owed
Mechanism of the 1/p law; the constant 0.65 in κW; whether κ/A ≈ 1.9 has a
limit; section 357's declining spike.
