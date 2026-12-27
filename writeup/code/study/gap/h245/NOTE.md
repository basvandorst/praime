# h245 — idea 20 (the near-divisor correction)

Started 11:53 UTC 27 Dec 2026. Verdict: **disproved** as a route to 49/50 — the
mechanism is sound, the accounting is fatal, and the lattice method is both unnecessary
and insufficient.

## Registration

`PREDICTION.txt` (sha256 `6bbed18d…` in `REGISTERED.sha256`) written before any run:
seven derivations D1–D7 and eight clauses C1–C8, with the verdict and the clause whose
failure would overturn it (C2/C4) named in advance. `VERDICT_BEFORE_HELDOUT.txt`
(hash appended) fixed the verdict before the Y = 1e13 run.

## Files

- `mine.py` — piece construction (exact integers, as section 286), exceptional counts
  `n_exc(eps)` by exact integer comparison, min-cost scan, elementary locator vs brute
  force. Modes `main`, `corr`, `elem`, `heldout`.
- `corr2.py`, `corr3.py` — the C7 mechanism test, in two repaired versions (see below).
- `rand.py` — C3 at random x0. `an.py` — clause evaluation.
- `main.json` (18 pieces), `corr2.json`, `corr3.json` (14), `rand.json` (90 pieces),
  `elem.json`, `elem2.json`, `heldout.json` (3).

## The correction that the idea needs first

Idea 20 says an "eps-accurate harmonic sum" fails only near integers. Section 286 proved
per-harmonic **precision** is free (order one absolute, log(1/eps) = O(log log l)), so
that reading is already dead. What an M-harmonic truncation actually limits is
**resolution**: the partial sum of psi at u errs by O(min(ln M, 1/(M||u||))), so the
unreliable points are ||P(t)|| <~ 1/M, and idea 20's eps **is 1/M**. Everything below
uses that identification.

## Results

1. **The exceptional set has positive density, and is not a divisor set.**
   n_exc(1/M) = #{t < l : ||P(t)|| < 1/M} ~ 2l/M by equidistribution. Pooled ratios to
   2l/M: 1.04–1.45 at Y = 1e8 (short pieces), 1.04–1.18 at 1e10 and 1e12, and at the
   held-out Y = 1e13 **0.981, 0.985, 0.972, 1.000** for M = 8, 16, 32, 64.
2. **Lemma E1 does not bound it.** Over 90 random pieces at three scales, exact-integer
   points: mean **0.000**, max 0, every piece zero — while n_exc(1/ln^2 l) averages
   20.0, 42.7, 120.4. The divisor set is generically *empty*; the near-divisor set has
   hundreds of points. Idea 20's sentence "Lemma E1 already bounds their number by a
   divisor set" is false for every eps > 0. (The round x0 of the main grid are
   adversarial here — x0 | Y gives up to 10 integer points — which is why C3 was run at
   random x0.)
3. **The balance, and the kill.** Charging >= 1 per harmonic (section 286 Prop 3) and
   **zero** per exceptional point,
   min_M [M + n_exc(1/M)] = 2.51 l^0.5234, i.e. 1.04 x 2 sqrt(2 l) on average
   (range 0.84–1.24), with the minimising M at 1.29 sqrt(l) (range 0.83–1.97).
   Pooled with the held-out scale the exponent is 0.5121. **A perfect, free locator
   still leaves Theta(sqrt l).** This is a different mechanism from section 286 item 4
   — there the l/M term was output size, here it is the near-divisor count — with the
   same exponent 1/2.
4. **The mechanism itself works** (registered so the verdict would not rest on it).
   Correcting every point with ||P|| < 2/M exactly restores exactness at total cost
   M + n_corr = **4.17 sqrt(l)** (range 3.21–7.23), fitted exponent 0.5132, with
   M ~ 2.25 sqrt(l) and n_corr ~ 1.92 sqrt(l). So idea 20 does what it claims; it just
   cannot cross 1/2.
5. **The lattice range covers exactly the degree that does not need it.** At x0 ~ sqrt(Y)
   the degree-d piece has length Y^(d/(2(d+1))), which equals the Coppersmith range
   Y^(1/4) **iff d = 1** — and l_1 = (x0^3/Y)^(1/2) = Y^(1/4) *identically* at the band
   centre. The degree-2 piece exceeds it by exactly Y^(1/12): ratios 4.64, 6.81, 10.00
   with fitted exponent **0.0833** against 1/12 = 0.0833.
6. **The union over N sinks it.** delta = eps x0 = x0/M, so 2delta + 1 ~ 2x0/M lattices;
   break-even M* = 2x0/l = **43.1, 92.8, 200.0, 293.6** at Y = 1e8…1e13 — a power
   (~2 Y^(1/6)), far above any polylog M.
7. **Elementary location is exact and cheaper.** A multiple of x lies within delta of Y
   iff (Y mod x) <= delta or x - (Y mod x) <= delta: one division per x. Against brute
   force over all 2delta+1 integers N: **0 mismatches** with 53 hits of 400 x
   (Y = 1e10, delta = 2000) and 56 of 300 (Y = 1e8, delta = 400). So Coppersmith is
   unnecessary at our parameters — idea 20 is *true but useless* as well as insufficient.

## Failed clauses (3 of 8)

- **C2 failed at Y = 1e8 for M = 32 and 64** (ratios 1.386, 1.449 vs registered <= 1.35);
  the other ten cells held. Finite-size: these are the shortest pieces (l = 62–464) where
  equidistribution of {P(t)} is coarsest. The failure is in the direction of *more*
  exceptional points, i.e. favourable to my verdict, so it is not evidence for it.
- **C8's exponent clause failed on the held-out run alone**: 0.3812 vs registered
  [0.42, 0.58]. Cause: three points over a factor 2.1 in l determine an exponent badly.
  Pooled with the main run it is 0.5121, and the constant held well at the held-out scale
  (cost/(2 sqrt(2 l)) = 1.07, 1.05, 0.98). C8's ratio clause held at 0.972.
- **C3 held far more strongly than registered** (0.000 vs "< 0.2 and >= 10x smaller"):
  the ratio is not 10x but infinite, since no random piece had an exact-integer point.
- C1, C4, C5, C6, C7 held at every scale.

## Two repairs to my own test

The first C7 implementation was **vacuous**: at M <= 4 the window 2/M exceeds 1/2, so
every point counted as exceptional and "correction" was just computing the answer. The
second used the least stable M, which is degenerate for the same reason (M = 5 corrects
80 % of the points and "works" at cost ~l). Only the third version — minimise the honest
cost M + n_corr(M) over the region where corrected recovery is stable — tests anything,
and it is the one reported in item 4. Both broken versions are kept (`corr2.py` with its
output) so the repair is auditable.

## Owed

The constant in item 3 (2.51, i.e. 1.04 x 2 sqrt(2)) matches the derivation, but the
fitted exponent 0.5234 sits 0.023 above 1/2 and the drift is not explained; it is
consistent with the finite-size excess of item 1 (more exceptional points at short
pieces) but that link is not established.

## Recall warning

Coppersmith (1996) / Howgrave-Graham (1997) — all divisors of N in an interval of length
~N^(1/4) in poly(log N) time — is cited **from memory**; `references/` holds only
Bourgain–Watt and Li–Yang. Items 5 and 6 depend on that exponent 1/4; items 1–4 and 7 do
not depend on it at all, and item 3 (the kill) depends on nothing recalled.
