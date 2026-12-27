# h268 — idea 45: the degree-2 piece algorithm by brute force (pilot)

Registered `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) before any run;
`VERDICT_BEFORE_HELDOUT.txt` hashed before the two held-out runs.

## What was built

A **full tiling** of the band by consecutive degree-2 pieces — not a random
sample, which is what sections 286 and 288 used. At `x_0` the Taylor piece is

    P(t) = Y(x_0^2 - x_0 t + t^2)/x_0^3 = N_t/D,  D = x_0^3,
    ell(x_0) = floor((x_0^4/Y)^(1/3)),   next x_0 := x_0 + ell,

`x_0` running from `Y^(1/3)` to `floor(sqrt Y)`. Floors, divisibility and the
near-divisor tests are exact integers (`||P(t)|| < 1/M  <=>  M*min(r, D-r) < D`,
`r = N_t mod D`); `Psi = (1/D) sum_t r_t - ell/2` is exact; only the harmonic
sums use float64 (error ~1e-16 against the 1/2 margin).

**Exactness criterion.** `M_stable` = least `M` such that `|Psi_M - Psi| < 1/2`
for *every* `M'` in `[M, cap]`, `cap = max(200, 6*ell)`. The first crossing is a
sign accident and is not used (section 286's convention, kept so the numbers are
comparable).

Runs: `pilot.py` (tiling), `disc.py` (item (d)), `fixedm.py` / `fixedm2.py`
(the fixed-M law), `anal.py` (analysis).

| run | Y | pieces | sum ell | ell range |
|---|---|---|---|---|
| main | 10^10 | 368 (full band) | 98583 | 12–2114 |
| held out, random Y | 11366362416 | 380 (full band) | 106297 | 13–2239 |
| held out, scaling | 10^11 | 35 (band top, x_0 >= 2e5) | 120718 | 2519–4638 |

## The three public predictions of idea 45

**1. "pieces asymp Y^(1/4)" — FALSE, in both directions.** There is no single
exponent: `ell` varies as `x_0^(4/3)` across the band, 12 to 2114 at `Y = 10^10`,
a factor **176**. Median `ell/Y^(1/4) = 0.2388`, max `6.6851`. `Y^(1/4)` is the
*degree-1* length (section 288 item 5); the degree-2 length at the band top is
`Y^(1/3)`, the ratio being `Y^(1/12)`. Held out: `6.8572` against
`Y^(1/12) = 6.8860` at the random `Y`, and `8.2477` against `8.2540` at
`Y = 10^11` — the law holds to 0.08 %.

**2. "exceptions << d(Y-1)+d(Y)+d(Y+1) in total" — FALSE, decisively.** Over the
tiling at `M = M_stable` per piece: **5070** near-divisor exceptions against
`d(Y±i)` summing to **177**, ratio **28.64**; at the random `Y`, **4628**
against **32**, ratio **144.62**. Section 288's law is confirmed to a precision
it did not itself reach:

    n_exc / (2 ell / M) = 1.000 +- 0.009  (main),  1.000 +- 0.012  (random Y),
                          1.076 +- 0.080  (10^11 band top)

(bootstrap, 2000 resamples). 288 pooled 1.04–1.45; the difference is that `M` is
taken at each piece's own `M_stable` rather than fixed.

**3. "harmonics M asymp ell" — TRUE.** Median `M_stable/ell = 0.1776 +- 0.0170`
(main), `0.2036 +- 0.0122` (random `Y`), `0.2165 +- 0.0423` (10^11), all
overlapping section 286's 0.19–0.21 on disjoint pieces.

## Three measurements no previous run made

**(a) Positions of the exceptions: uniform.** Chi-square against the correct
null (bin *occupancy*, since `t/ell` bins hold unequal numbers of integers):
`chi^2 = 4.71`, `p = 0.859` (main); `3.40`, `p = 0.946` (random `Y`);
`8.98`, `p = 0.439` (10^11). Section 288's mechanism predicts the *count*; the
positions carry no further structure.

Two instrumentation faults of my own were caught on the way, and both produced a
*false* signal of non-uniformity: storing only the first 60 exceptions per piece
(`p = 0.0004`), then binning by `(10t)//ell` with unequal bin widths, which
over-weights bin 0 on short pieces (`p = 0.0070`). Neither survived the correct
null. Recorded because the first version would have been reported as a finding.

**(b) The fixed-M error law — settles the conflict flagged in section 285
item 5.** That section measured a least-`M` exponent 1.0105 in `ell` and, at
fixed `M = 200`, a tail error *saturating* at 2.4–2.7 for `ell = 10^4..10^5`
(exponent 0.1938), and recorded that a linear least-`M` law cannot produce a
saturating error — "one of the two measures something other than what it was
named; **owed**".

Median `|Psi_M - Psi|` at `M = 200`, 14 random pieces per cell, `ell` from
`2.0e3` to `4.4e4`, four `Y` of which **two are random non-powers of ten**:

| Y | ell | median err | range |
|---|---|---|---|
| 10^12 | 1962 | 0.429 | 0.040–1.699 |
| 10^12 | 4492 | 0.734 | 0.091–1.528 |
| 10^12 | 8738 | 0.515 | 0.037–2.832 |
| random 1.0e12 | 2284 | 0.639 | 0.021–1.551 |
| random 1.0e12 | 5172 | 0.648 | 0.269–2.463 |
| random 1.0e12 | 9946 | 0.757 | 0.115–3.000 |
| 10^14 | 9264 | 0.999 | 0.080–3.202 |
| 10^14 | 20887 | 1.779 | 0.325–5.636 |
| 10^14 | 39648 | 1.254 | 0.352–8.293 |
| random 1.1e14 | 10318 | 1.189 | 0.132–3.625 |
| random 1.1e14 | 23338 | 2.511 | 0.217–7.306 |
| random 1.1e14 | 44301 | 2.024 | 0.576–6.730 |

    exponent in ell at fixed M = 200:  0.4624 +- 0.0963   (r = 0.835)

**Saturation is refuted** — 0.1938 is 2.8 sigma out — and the exponent is
`1/2`. The *magnitude* sits about **10 times below** `sqrt(2 ell/M)` (2.02
against 21.0 at `ell = 4.4e4`), so the exceptional points cancel heavily while
their count still sets the exponent.

**This reconciles 285's two measurements.** `err ≈ c sqrt(ell/M) < 1/2` forces
`M > 4c^2 ell` — **linear**, which is section 286's law exactly. The two were
never in conflict about the exponent; what 285 read as saturation is the
single-piece scatter, which spans a factor 30 at matched `ell` (0.82 at
`ell = 9734` against 24.98 at `ell = 109027`). The constant does not match: the
median `c ≈ 0.078` predicts `M/ell ≈ 0.024` against the measured 0.18, a factor
7 — the gap between the median error and the supremum over `M' >= M` that
`M_stable` actually requires. Stated, not resolved.

**(c) Item (d), the discriminant of the rational approximation.** Two
denominators, neither measured before:

- `q_ex = x_0^3/gcd(Y, x_0^3)`, the exact denominator of `alpha = Y/x_0^3`.
  At the band top `q_ex^(1/4)/ell = 1.703` (main), **2.111** (random `Y`),
  against `Y^(1/24) = 2.610, 2.624`. Both exceed 1: **Shanks on the exact period
  costs more than brute force over the piece**, as the exponents say
  (`q_ex ~ Y^(3/2)`, so `q^(1/4) = Y^(3/8) > Y^(1/3) = ell`).
- `q_apx`, the least convergent denominator of `alpha` reproducing **every**
  floor of the piece when `alpha` alone is replaced by the convergent. Fitted
  exponent in `ell`: **1.5199 +- 0.0601** (main), **1.4548 +- 0.0671** (random
  `Y`) — not the `2.0` a "precision `1/ell^2`" argument gives, because a
  convergent beats `1/q^2` whenever the next partial quotient is large. Hence
  `q_apx^(1/4) = 0.52 sqrt(ell) << ell`.

So the class-number cost `q^(1/4)` binds the **full period** and not the piece —
section 289's conclusion, now with numbers on both sides.

## Where data and theory disagree

1. **The harmonic exponent is above 1, not at it.** Section 286 fitted
   `0.981`; the tiling gives **1.1053 +- 0.0411** (main) and **1.0844 +- 0.0346**
   (random `Y`) — two independent runs agreeing with each other and sitting
   `3 sigma` above 286's value. Not decisive, and it does not change any
   verdict (both are linear up to logs), but it is a real tension and is not
   resolved here in theory's favour.
2. **The tail is far heavier than random sampling showed.** `max/median
   M_stable = 264.5` (main) and `324.2` (random `Y`) against 286's 12–66,
   because a tiling necessarily contains the adversarial `x_0` that random
   sampling misses. At `Y = 10^11` the piece at `x_0 = 200000` (a divisor of
   `10^11`) carries **7 exact-integer points**, where the harmonic route fails
   at every `M` (286 item 3). Two pieces at `Y = 10^10` and one at the random
   `Y` never reached exactness inside `cap = 6 ell`.
3. **The gcd reduction is generic, not an artefact — my held-out expectation was
   wrong.** I registered that `log(q_ex)/log(x_0^3)` would rise to `1.00 +- 0.02`
   at a random `Y`, treating the reduction at `Y = 10^10 = 2^10 5^10` as a
   `10^k` artefact. It did not: `0.9261` (main) against `0.9373` (random `Y`).
   The gcd is a genuine power of `x_0`, so `q_ex ~ Y^1.37`, not `Y^1.5`.

## What the pilot decides, and what it cannot

It **confirms** sections 286, 288 and 289 on a full tiling instead of a sample,
and it **closes** the owed item of section 285 item 5. It **refutes** two of idea
45's own three predictions. It decides nothing between ideas 19, 20 and 21 that
theory had not already decided — the idea's claim that "the data decide between
ideas 19, 20, 21 in an afternoon" is **false in the direction that matters**:
the data agree with all three verdicts, and none of them turned on a number the
data could have changed. A pilot that confirms is a result; it is not a
discovery, and the score is unmoved at **47**.

## Registered clauses: 4 of 6 carry a failing sub-clause

- **P1 constant fails**, substance holds: `max ell/Y^(1/4) = 6.6851` against a
  registered `6.81 +- 0.10`, because the tiling's last piece starts below
  `sqrt Y`. Piece count 368 against `362 +- 20` holds. At `Y = 10^11` I
  registered `6.81 +- 0.15`, which is the `10^10` value — my slip; the law
  `Y^(1/12)` gives `8.2540` and the measurement is `8.2477`.
- **P2 holds** at both scales (ratios 28.64 and 144.62 against a registered
  `>= 5`), **P2b holds** (1 integer point at `Y = 10^10`, on the only piece with
  `x_0 | Y`; 0 at the random `Y`, which has no such piece, as registered).
- **P3 median holds** (0.1776 against `0.195 +- 0.030`); **P3 exponent fails**
  (1.1053 against `0.98 +- 0.08`, and 1.0844 held out). Tail clause holds.
- **P4 holds** at all three scales, after two faults of mine.
- **P5 holds in its median form** (0.4624 against `0.50 +- 0.15`) and **fails in
  the single-piece form** (0.7499 +- 0.0823 at `Y = 10^10`). I trust the
  matched-`ell` medians with random-`Y` controls: the single-piece fit lets
  `min||P||` correlate with `ell` across the band.
- **P6 fails in two of three clauses**: `q_apx` exponent `1.52/1.45` against a
  registered `2.0 +- 0.4`, and band-top `log(q_ex)/log(Y) = 1.389/1.371` against
  `1.50 +- 0.10`. The qualitative clause — `q^(1/4)` binds the period, not the
  piece — holds. The held-out expectation that the gcd effect would vanish also
  failed, which is finding 3 above.

## Recalled, and what rests on it

Nothing here is recalled. Shanks' `q^(1/4+eps)` for class numbers is cited from
sections 285/289 (itself recall there), and is used only for the comparison in
item (c); items 1–3 and (a), (b) use nothing recalled. `references/` still holds
only Bourgain–Watt and Li–Yang.
