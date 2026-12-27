# h305 — Is Hypothesis K' provable?

Section 350 of `notes/GAP_25DEC.md`.

**Verdict: no, and the obstruction is a dichotomy on the passage indicator. But the hypothesis
point 48 actually needs is weaker than K' — a mean square per dyadic octave (K'') — and that is
measured true at a stable constant ~1.4, which is exactly 1/ln 2 and is section 347's own floor
restated.**

## What is here

| file | what |
|---|---|
| `PREDICTION.txt` | 8 clauses + verdict priors + 5 held-out, registered before any run |
| `REGISTERED.sha256` | hashes of PREDICTION.txt and VERDICT_BEFORE_HELDOUT.txt |
| `VERDICT_BEFORE_HELDOUT.txt` | the verdict, written and hashed before Y = 10^12 was touched |
| `xl.py` | own per-x narrow-passage data, passlib's definitions |
| `valid.py` / `valid.json` | reproduces all six published h180/h280 figures at 1e10 exactly |
| `sct.py` / `sct.json` | P, passage length, curvature, minimum spacing (1e8, 1e9, 1e10) |
| `harm.py` / `harm.json` | \|T_m\| for m <= 2000, interval sums I_m, R_diag, W |
| `prof.py` / `prof.json` | octave profile of Theorem N's sum; gap resolution against 1/M |
| `frac.py` / `frac.json` | fraction of passages with active curvature, four scales |
| `ray.py` / `ray.json` | Rayleigh check linking 347's median to this section's mean square |
| `heldout.py` / `heldout.json` | Y = 10^12, H1-H5 |

## The three findings

1. **The interval satisfies K' and the second-derivative test proves it.**
   I_m = 0.355 Y^(1/4), flat in m, stable to 1.0% over four decades. For f = mY/x, |f''| ~ m Y^(-1/2),
   so van der Corput gives << (sqrt m + 1/sqrt m) Y^(1/4). The brief's expectation that square-root
   cancellation is unobtainable from exponent pairs is wrong here: for T_m the first-derivative size
   is y = m, not 343's y = Y^(1/3), so the pair (1/2,1/2) that 343's table calls "worse than trivial"
   is the right tool. **All the difficulty of K' is the restriction from the interval to N.**

2. **No curvature on a typical passage, derived then measured.**
   median |f''| l^2 = 1.21 m Y^(-1/6) (1.204, 1.244, 1.178, 1.204 over four decades), below 1 for
   m << 0.85 Y^(1/6). The passage sum IS a geometric series -- 324's Dirichlet kernel, derived from
   the curvature. Only 1.5-6.3% of passages have active curvature at m = 1, but they are the long
   ones (13-29% of the x's) and the worst has |f''| l^2 ~ 8-13, which is why 347's m* is 2-4.

3. **The dichotomy.** Any method must cut N into its P = 0.447 Y^(1/3) passages (paying P endpoint
   terms, total 0.316 Y^(7/12)/sqrt m, vacuous for m < Y^(1/6)) or expand 1_N in Fourier (paying
   343's weight, TV ~ k). The large sieve is not a third way: |N| points in [0,1) force
   delta^{-1} >= |N| ~ Y^(1/2), measured delta^{-1} ~ |N|^2 ~ Y, so it is informative only for
   M >~ Y^(5/6) and at M = 2000 it is lossy by 1e5-1e9 with 98-100% of gaps below 1/M.

## Clauses

P1, P2, P3, P7, P8 hold. P4 second clause fails AND fails its falsifier (I registered van der
Corput's upper bound as a prediction of the truth). P5 second clause fails at two of three (band
registered without deriving the spread of a minimum of |N| exponential gaps). P6 fails by its letter
at two of three (band ignored the median-vs-mean-square correction, which is exactly 1/ln 2).
All five held-out predictions hold, including H5 against my own recorded expectation that it would fail.

## Owed

Held-out R_diag used M = 600 where open scales used M = 2000. Horn (b) is argued here, measured in
343. I_m flatness only for m <= 64. The dichotomy is not a proof that no method can do better.
Montgomery's inequality is used in its textbook form, not fetched -- not at 341's primary standard.
