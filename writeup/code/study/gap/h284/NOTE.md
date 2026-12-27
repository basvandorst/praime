# h284 — Hypothesis K: is the k-sum's saving real, and is it reachable?

Fork, 27 Dec 2026, 17:17–18:0x UTC. Registered before any run (`PREDICTION.txt`, hash in
`REGISTERED.sha256`); verdict hashed before the held-out 1e12 run
(`VERDICT_BEFORE_HELDOUT.txt`). Seed 7281995 (my own; not h280's 48244). Section 328.

## Task

§324 left point 48 "conditional on Hypothesis K" without testing it. Here: state it exactly,
test the saving it asserts, price what proving it would take, compare it with the project's
other square-root demands.

## Machinery (P1)

`gap/h280/passlib.py`, used not rebuilt. At Y = 1e10, Xf = 1 it reproduces all eight of h180's
published figures exactly: npass 961, narrow 956, C_tilt −91.09575, narrow net −17.41970,
sum|B| 636.52978, rms 1.038876, resolved net −73.67605, resolved sum|B| 150.30609. (`valid2.py`,
`valid2.json`.)

## The statement

Hypothesis K: exists delta > 0 such that for every integer Y, every top-of-band block and every
m != 0, |sum_{k1<k<=K0} sum*_j sum_n w_{m,k}(j;n) e(2m sqrt(Y(nk+j)/k))| << |m|^-delta Y^(1/3-delta).
Quantifier that matters: every Y (48 is pointwise). Reduction to Theorem N: sum over m against
1/(2 pi |m|) gives (1/pi) zeta(1+delta) Y^(1/3-delta), constant ~ 1/delta (3.72 at delta = 0.09).
A reduction, not a standard hypothesis (§284's circularity test); this run tests whether its
target is true in the data.

## Measurement (P2, P3, P4, P8)

T = |sum_k Xi_k|, S2 = sqrt(sum_k Xi_k^2) (sqrt-cancellation across k), S1 = sum_k |Xi_k| (trivial).
Because |Xi_k| ~ c2 k, S1 ~ Y^(1/3) and S2 ~ Y^(1/4): sqrt-cancellation in k alone gives
delta = 1/12, which suffices.

              1e9 (12 Y)   1e10 (24 Y)   1e12 (4 Y, held out)
  r2 = T/S2     0.3624       1.1323        0.5607
  r1 = T/S1     0.0648       0.1758        0.0567
  sqrt(n_k)     7.87         9.54          14.35
  T/trivial     0.046        0.119         0.039
  S2/Y^(1/4)    0.1160       0.1034        0.0903
  S1/Y^(1/3)    0.1065       0.1008        0.0884

0 of 40 Y with r2 > 3; max r2 = 2.26. Fits: S2 ~ Y^0.2137, S1 ~ Y^0.3065, so the k-sum's
measured saving over its own trivial bound is Y^0.0928 = Y^(1/10.8). Control point Y = 1e10
exactly: r2 0.6535, r1 0.0919 — unremarkable, consistent with §324's finding that 10^k's
divisor-richness does not reach this statistic. (`main.py`, `main.json`, `heldout2.py`,
`heldout2.json`.)

## Control (P5) — FAILED, both scales, opposite directions

Sign-shuffle preserving |Xi_k| exactly, 400 shuffles, median-over-Y of r2 (the registered
aggregate form; `vecs.py` re-ran the same sample saving the Xi vectors so this could be done as
registered, `p56.py`):

  1e9 : true median 0.3624, shuffled 5–95 % band [0.3790, 1.1006], percentile  4.5  (better)
  1e10: true median 1.1323, shuffled 5–95 % band [0.4598, 0.9749], percentile 99.25 (worse)

So the k-signs are not independent, but with no consistent direction. Injection floor (z of the
median shift): 1e10 — 0.30, 0.97, 2.23, 3.74, 7.67 at p = 0.05, 0.10, 0.15, 0.20, 0.30; 1e9 —
0.12, 0.45, 0.94, 1.79, 4.15. Floor p ~ 0.15–0.20, so both departures are at the edge of what
the test can see. No claim made from them. A per-Y version of the same test (stored sh_lo/sh_hi)
gives 9/12 and 19/24 inside, and the sign test 2/12 above (z = −2.31) against 16/24 (z = +1.63),
pooling to exactly 18/36 — the same mixed picture.

## Reachability (P7) — first clause FAILED by my own registration, and it corrects §284

For the phase actually in e(.), f(k) = 2 sqrt(Y(nk+j)/k): |f''| = 34.0, 55.7, 122.4 at
Y = 1e8, 1e10, 1e12, i.e. ~ 1.5 sqrt(Y)/k^2 ~ Y^(1/6) — not Y^(1/3). §284's "d_k^2 g ~ Y^(1/3)"
is for g = 2 sqrt(Y k (nk+j)) = k f(k). I registered [0.1,10] Y^(1/3) from that figure; measured
|f''|/Y^(1/3) = 0.0733, 0.0259, 0.0122, falling. Conclusion unchanged: lambda ~ Y^(1/6) over a
k-range of length K0 ~ Y^(1/6) puts vdC2 at K0 lambda^(1/2) + lambda^(-1/2) ~ Y^(1/4), worse than
trivial Y^(1/6) by Y^(1/12). Second clause holds exactly: |f'''| k/|f''| = 2.5 and
|f''''| k/|f'''| = 3.5 at every scale and passage — the r-th derivative follows
(r-1/2)! sqrt(Y)/k^r, no decay, no hidden cancellation. Hence no exponent pair, no A/B-process,
no stationary phase. Hypothesis K is a conjecture, not a route. (`deriv.py`, `deriv.json`.)

## The nested law (item 4)

Measured here with its own seed (555123, 3 random Y at 1e10, k with >= 4 narrow passages):
across j within one k, |Xi_k|/sqrt(sum_j B_j^2) has median 0.744 (0.51–0.84), 71–85 % of k in
[0.3,3] — independently reproducing §324's 0.830/0.730 and §4.2's 0.84/1.02. With §§269/320's
fragment law c_f = 0.353, 0.361 and this run's across-k result, square-root cancellation is
measured at three nested levels and proved at none. Delta (§§316/318) is a different kind of
demand: not "the sum is small" but "the small sum is computable non-enumeratively". So the
project rests on one analytic conjecture and one computational conjecture, not three.
(`levels.py`, `levels.json`.)

## Verdict

Hypothesis K is consistent with the data at three nested levels and reachable by nothing known.
Point 48's conditional fallback is well-founded; no point. Score 47.

## Clauses

P1, P2, P3 (narrowly), P4, P6, P8 hold. P5 fails at both scales in opposite directions. P7's
first clause fails by my registration fault (wrong normalisation of the phase), second clause
holds exactly.

Owed: the held-out scale has 4 Y, so its r2 median has no useful bar (the flatness of
S2/Y^(1/4) to a factor 1.12 is the robust statement); the exponent fits rest on three scales;
the opposite-direction P5 failure is unexplained.
