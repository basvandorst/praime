# h273 — the harmonic-count exponent: 286's 0.981 against 312's 1.1053

Registered 16:29:44 UTC 27 Dec (`PREDICTION.txt`, sha256 in `REGISTERED.sha256`);
verdict hashed in `VERDICT_BEFORE_HELDOUT.txt` before the held-out random-Y run.

## Answer

**No conflict. Two different estimands plus an ell-range floor.** The law is linear; every
honest cell is consistent with exponent exactly 1, and nothing in either run supports
super-linearity.

1. **286's 0.981 is a fit POOLED over three scales** (its `mine.py` plan: 30 random x0 per
   scale in restricted windows, then one `np.polyfit` over all 90). Reproduced here:
   pooled slope **+0.9667 +- 0.0960** against its 0.981.
2. **312's 1.1053 is a WITHIN-scale fit** on a tiling starting at ell = 12. Reproduced in
   direction: mean of my within-scale slopes **+1.0599**; my tilings restricted to ell >= 12
   give **+1.0163 +- 0.0860** (1e10) and **+1.1284 +- 0.0891** (held-out random Y).
   **Pooling alone costs 0.093 of slope**, because median M/ell falls slightly with Y
   (0.208, 0.195, 0.194 in 286's own numbers) while ell rises with Y.
3. **Below ell ~ 6 the statistic hits its own discreteness floor**, which flattens a full-band
   tiling: median M_stable/ell by ell-octave is **exactly 0.500 at [2,4)** (M = 1) and
   0.250-0.310 at [4,8) (M = 1..2), then flat 0.15-0.28 from ell >= 8 with no trend.
   So the same tilings read +0.8414 +- 0.0402 and +0.9285 +- 0.0416 at ell >= 2, and
   +0.9916 +- 0.0730 and +1.0654 +- 0.0637 at ell >= 6.
4. **My own bet was wrong.** I registered the cap as the culprit (286 uses a fixed
   `Mcap = 20000`, 312 uses `cap = max(200, 6*ell)`). It is irrelevant: the two caps give the
   same M_stable on all but 0-3 pieces of 30-204, **0 of 146** at the held-out Y, because
   beyond ~6*ell the error essentially never re-crosses 1/2.

## The 2x2 (M_stable, cap 6*ell unless noted; OLS of log M on log ell, slope +- SE)

| design | Y | ell-range | M_first | M_stable (6l) | M_stable (20000) |
|---|---|---|---|---|---|
| tiling (204 pc) | 1e8 | 2..439 | +0.3198 +- 0.0300 | **+0.8414 +- 0.0402** | +0.8524 +- 0.0402 |
| tiling, ell>=6 (132 pc) | 1e8 | 6..439 | — | **+0.9916 +- 0.0730** | — |
| sample (30 pc, 286's window) | 1e8 | 82..438 | +0.7043 +- 0.3710 | +1.3022 +- 0.2909 | +1.3022 +- 0.2909 |
| tiling (145 pc) | 1e10 | 2..1885 | +0.4656 +- 0.0431 | **+0.9285 +- 0.0416** | +0.8896 +- 0.0550 |
| tiling, ell>=6 (97 pc) | 1e10 | 6..1885 | — | **+1.0654 +- 0.0637** | — |
| tiling, ell>=12 (75 pc) | 1e10 | 12..1885 | — | +1.0163 +- 0.0860 | — |
| sample (30 pc, 286's window) | 1e10 | 20..1297 | +0.2822 +- 0.1410 | +1.0580 +- 0.1438 | +0.9350 +- 0.1650 |
| sample (30 pc, 286's window) | 1e12 | 32..1315 | +0.1313 +- 0.1712 | +0.9425 +- 0.1407 | +0.9425 +- 0.1407 |
| **pooled sample, 286's design** | 1e8+1e10+1e12 | 20..1315 | +0.2629 +- 0.1049 | +1.0330 +- 0.0908 | **+0.9667 +- 0.0960** |
| **held out: tiling (146 pc)** | 1.1366362416e10 | 2..2015 | — | **+0.8940 +- 0.0428** | identical |
| **held out, ell>=6 (99 pc)** | 1.1366362416e10 | 6..2015 | — | **+1.0792 +- 0.0651** | identical |
| **held out, ell>=12 (78 pc)** | 1.1366362416e10 | 12..2015 | — | +1.1284 +- 0.0891 | identical |

Design is not the culprit: at matched criterion and matched ell-range, tiling - sample =
**-0.0210** (1e8, 2*combSE 1.0578) and **-0.0976** (1e10, 2*combSE 0.3736).

No cell is 2 sigma above 1; the largest is +1.1898 +- 0.1105 at ell >= 20 on the held-out Y
(1.72 sigma). 312's nominal 2.56 sigma above 1 is a within-scale fit whose "3 sigma above
286" compares it with a pooled fit — not like for like, and neither SE accounts for the
other's design.

## Two findings beyond the question

**The nominal SEs are trustworthy** (unregistered check, run because the levels are so
heavy-tailed that I expected otherwise): bootstrap SE / nominal SE = 0.93, 0.87, 0.96 over
4000 resamples, residual kurtosis 2.83, 2.83, 3.44 against 3 for a normal. Logs tame the
tail; residual sd is ~1.05-1.13 in log units, a typical scatter of a factor e.

**The heavy tail is driven by NEAR-divisors, not exact divisors** — a correction to 312's
item (ii), which attributes it to "the adversarial x0" (x0 | Y). At the held-out random Y
there are **0 divisor-aligned x0 and 0 integer points**, yet max/median M_stable = **644.2**.
The top pieces by M/ell at both Y carry min||P|| of 1.2e-5 to 7e-5 with n_int = 0 and
x0 does not divide Y in 9 of the 10. Dropping the divisor-aligned pieces moves the slope by
+0.0108 and +0.0065 — the tail is real in LEVEL (max/median 308.5, 866.7, 644.2 on tilings
against 11.9-33.1 on samples) and does not tilt the line.

## Which number the barrier case should quote

**Neither fitted slope.** The floors of 286/288/298 need the harmonic count a correct
algorithm must pay on its **worst** piece, which is a level, not a median-fit exponent:
max/median M_stable = 308-867 on a tiling, 3 censored pieces at 1e10 that never reach
exactness inside 6*ell, and pieces where x0 | Y at which the route fails at every M
(286 item 3). The exponent to quote is **1 (linear)**, with the tail quoted separately.
Since 286 item 4's conclusion (`min_M[Mw + l/M] = 2 sqrt(wl)`, exponent 1/2 for every
polylog w) needs only linearity, **no verdict anywhere changes.**

## Amendments owed (sections not edited here)

- **286 item 2**, the sentence `log M_stable = 0.981 log l - 1.35`: label it a fit **pooled
  over three scales** in restricted x0 windows at a fixed cap 20000. Within-scale it is
  1.02-1.13 and the honest statement is "linear, exponent 1 within error".
- **312, "Where data and theory disagree" item (i)**: "two independent runs agreeing with
  each other and 3 sigma above 286's fitted 0.981" — the 3 sigma is an artefact of comparing
  a within-scale fit with a pooled one. Not a disagreement.
- **312 item (ii)**: the tail's cause is near-divisors (small min||P||), not divisor-aligned x0.

## Registered clauses

**Failed: P1 (outright, my own mechanism) and P6 (registration fault); P4 range-dependent.**

- **P1 FALSIFIED.** Cap differences: -0.1230, 0.0000, 0.0000, -0.0389, +0.0110; differing on
  1/30, 0/30, 0/30, 2/145, 3/204 pieces and 0/146 held out. No systematic sign. My stated
  mechanism (a fixed cap inflates short pieces more) is real in principle and empty in fact.
- **P2 holds** (differences -0.0210, -0.0976 against 2*combSE 1.0578, 0.3736).
- **P3 holds**: within-scale mean +1.0599 against pooled +0.9667, a drop of 0.093 >= 0.03.
- **P4 fails at ell >= 2** (+0.9285 against the registered 1.10 +- 0.08) and **holds at
  ell >= 6** (+1.0654 +- 0.0637). Recorded as range-dependent, not as a pass.
- **P5 holds**: pooled, cap 20000, +0.9667 +- 0.0960 against the registered 0.98 +- 0.10.
- **P6 FAILS** on the full tilings (median M/ell = 0.2673, 0.3167, 0.3333 against a registered
  [0.15, 0.26]) and holds at ell >= 6 (0.1953, 0.2000, 0.2214). **I registered that band
  without allowing for the M >= 1 floor at small ell** — the same registration fault that cost
  h262 its P2, h267 its P3(b) and h270 its P2 today, now four for four in one batch.
- **P7 holds**: M_first slopes +0.13 to +0.70 against M_stable's +0.84 to +1.30, and median
  M_first/ell = 0.024-0.159 against M_stable's 0.197-0.333.
- **P8 holds** (held out): ell >= 6 slope +1.0792 +- 0.0651 against 1e10's +1.0654 +- 0.0637,
  difference 0.0138 against 2*combSE = 0.1821.
- **P9 holds**: dropping divisor-aligned x0 moves the slope +0.0108, +0.0065.
- **H1-H4 all hold**: +0.8940 in [0.85, 1.00]; +1.0792 in [0.95, 1.15]; median M/ell at
  ell >= 6 = 0.2214 in [0.15, 0.26]; octave [2,4) median exactly 0.500 again.

## Method

`harm.py` computes ONE harmonic curve per piece up to max(20000, 6*ell) and derives all three
statistics from it, so the comparison is exact rather than across runs. Exact integers for
r_t = Y(x0^2 - x0 t + t^2) mod x0^3, the exception tests and Psi (via `Fraction`); float64 only
for the harmonic sums. Criterion identical to 286/312: Psi_M = -sum_{m<=M}(1/(pi m)) sum_t
sin(2 pi m u_t), M_stable = least M with |Psi_M' - Psi| < 1/2 for every M' up to the cap.
1e10 and the random Y are tiled at stride 5 with every divisor-aligned x0 added back, so the
adversarial pieces are not sampled away; 1e8 is tiled in full.

Scripts: `harm.py` (engine), `anal.py` (the 2x2), `lscan.py` (ell-cut scan), `boot.py`
(bootstrap and tail cause). Data: `tile_1e8.json`, `tile_1e10.json`, `tile_rand.json`,
`samp_1e8.json`, `samp_1e10.json`, `samp_1e12.json`.
