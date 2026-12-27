# h297 - mechanism for the range-one anticorrelation (section 342)

**Verdict.** Found, and it is exact. The nearest-neighbour anticorrelation of section 339 is the
two-point autocovariance of the sawtooth sampled along a rotation of step `beta = {Y/x^2}`:

    r(h) = 6 B_2({h beta}) = 6{h beta}^2 - 6{h beta} + 1          (Proposition R, proved)

and on the band `x in (X,2X]`, where `beta = Y/x^2` has density `(1/2) beta^{-3/2}` on `[1/4,1)`,

    E r(1) = 6*(7/24) - 6*(1/2) + 1 = -1/4   exactly                (Corollary B, proved)

Measured `-0.2504, -0.2497, -0.2501` at `1e9, 1e10, 1e12`. Lags 1..10 reproduced with no free
parameter; largest error at the held-out scale `7e-5`.

**It is not a passage effect.** Trimming 3 x from each run end: `-0.2478 -> +0.0037`. The seam is
an ordinary adjacent pair (`Cov/sigma^2 = -0.229` at seams vs `-0.237` at interior controls). The
crease is null. Consecutive runs never share k, so no cycle continues. Passages are not even
x-intervals (1134 runs vs 961 keys at 1e10), so 339's R6 was not measured on adjacency.

**"Range exactly one" is an artefact of the passage scale**: in x, `r(3) = +0.107` and
`r(5) = -0.073`, both predicted to three decimals. A passage is ~47 x, so passage lag 2 is ~94 x.

**No drift to stall**: `-1/4` is scale-free and exact. The amplitude factor is `sqrt(1/2)`, a
constant `1.41`. Orthogonal to Hypothesis K.

## Files
- `verify.py`   P1, eight of h180's figures at 1e10
- `struct.py`   sawtooth multiplication theorem (exact, 0/782); contiguity; cycle geometry
- `inputs.py`   adjacency bookkeeping, same-k fraction (pre-registration machinery)
- `runlib.py`   runs of constant (k,n,j) with per-x psi retained; trimming; Spearman
- `mech.py`     P1-P8 at one scale -> `m9.json`, `m10.json`
- `seam.py`     seam sub-sums, long/short split, psi bias by position -> `s9.json`
- `psix.py`     autocorrelation of psi in x
- `pred.py`     does the x-autocovariance predict the passage-level rho -> `p9.json`
- `offs.py`     offset-resolved seam covariance against an interior control
- `law.py`      Proposition R and Corollary B against measurement, lags 1..10
- `localvar.py` run-local beta vs band-averaged law for Var(B)
- `heldout.py`  held-out 1e12, H1-H7
- `validate.py` independent plain-Python recomputation (no numpy)

Registered: `PREDICTION.txt`, `VERDICT_BEFORE_HELDOUT.txt`, hashes in `REGISTERED.sha256`.
Seed `numpy.random.default_rng(294)` throughout.

## Clauses
P1 fail, P2 hold, P3 hold-but-refuted, P4 hold, P5 fail (falsifier met - the finding),
P6 fail, P7 falsifier met, P8 hold. Held out: H1 H2 H4 H6 hold; H3 H5 H7 fail.
