# h280 — point 48: is there a non-coefficient-blind input?

Fork of 27 Dec 2026. Registration `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) written
before any run; `VERDICT_BEFORE_HELDOUT.txt` written and hashed before `heldout.py`.
Seed 48244 throughout (my own, not the 314/316 convention). Section written: 324.

## Question

Section 284 proved that at a single Y a coefficient-blind estimate *is* the triangle
inequality (Proposition 1), that a perfect j-side hypothesis buys only 1.42, and that the
whole deficit sits in k. Its conclusion — "the break must come from something not
coefficient-blind" — had no content attached. This fork attaches content: three concrete
candidates, measured.

## Machinery and its validation

`passlib.py` reimplements h180's narrow-passage decomposition independently (exact alpha,
beta from integer remainders; minimiser k as a **loop** rather than an outer product, so the
1e12 block of 1e6 points fits in the 3.8 GB cap; j = round(k beta) mod k;
n = round(Y/x^2 - j/k); B = sum of psi(Y/x - a) per passage; narrow iff k > 0.44 gamma^(-1/6)).

It reproduces all eight of h180's published figures at Y = 1e10, X = 1e5 exactly:
961 passages / 956 narrow / C_tilt -91.096 / narrow net -17.42 / sum|B| 636.53 / rms 1.0389 /
resolved net -73.676 / resolved sum|B| 150.31.

## Results

1. **Coefficients are binding, factor 2350.** `run_a.py`, 24 random Y at 1e10:
   blind bound sum|B|/Y^(1/3) = 0.2979 with relative sd 0.0305; R = |net|/sum|B| median
   0.0353 (SE 0.0083), range 5.96e-5 to 0.1401, max/min 2350; depth median 28.3.
   Held out at 1e12: 0.3663 (rel sd 0.0149), R median 0.0148, depth 72.2.
   Net exponent from the two scales: Y^(0.188 +- 0.117), i.e. Y^(-0.145) relative to mu.

2. **k carries nothing computable.** `run_b.py`, six statistics x two targets, 400 within-Y
   shuffles, 2165 (Y,k) pairs: max |z| = 2.513 (mag:s4). Signs balanced (0.5178, z 1.655).
   Injection floor: z = 1.26, 3.85, 6.68, 8.62, 14.1 at p = 0.05, 0.10, 0.15, 0.20, 0.30,
   so an 8 % bias would have been detected. The 1e10 hint at s4 vanished held out
   (z = -0.015, sign flipped).
   Mechanism (`mech.py`): |Xi_k|/sqrt(sum_j B^2) median 0.830 (1e10), 0.730 (1e12), with
   0.848/0.783 in [0.3,3] — the per-k sums are in the square-root regime, reproducing
   THEOREM_N 4.2's 0.84/1.02. Xi_k is a sum over j of phases; k has no marginal.

3. **Averaging in Y buys 1.10.** `run_c.py`: rho(H) = 0.979, 0.909, 0.821, 0.760, 0.563 at
   H/Y^(1/3) = 0.09, 0.23, 0.35, 0.46, 1.00. At the admissible window 0.35 Y^(1/3) the mean
   keeps 0.821 of the variance, independently reproducing section 256's 0.81 +- 0.09 (there
   for V, here for C_nar).

## Verdict

A non-blind input exists in the information-theoretic sense (a factor 2350) and is not
available in the computable sense. No point; 47. 48's fallback is Hypothesis K of section
284, stated as a reduction and not a standard hypothesis.

## Clauses

P1-P6 hold as registered; P7(a), P7(b) held out and hold. **P8's side-expectation fails and
it is mine**: Y = 10^k is NOT an outlier in R (37.5th percentile of 24 random Y). 10^k's
divisor-richness distorts near-divisor and shell counts but not this ratio.

## Owed

rho(H) rests on 8 base points (a correlation near 0.5 there has SE ~0.28; the relative rms
differences are the robust statistic). The net exponent rests on two scales. The decorrelation
of C_nar in Y at ~0.3 Y^(1/3), rather than at the jet scale x = sqrt(Y), is measured and
unexplained.

## Files

`passlib.py` (module), `valid.py` (h180 reproduction), `run_a.py`/`run_a.json` (candidate 1),
`run_b.py`/`run_b.json` (candidate 3), `run_c.py`/`run_c.json` (candidate 2),
`mech.py`/`mech.json` (mechanism), `heldout.py`/`heldout.json` (1e12).
