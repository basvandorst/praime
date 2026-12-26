# h221 — the run-level law: the elementary side of 48

Registered 22:32 UTC 26 Dec 2026 ([`PREDICTION.txt`](PREDICTION.txt), [`REGISTERED.sha256`](REGISTERED.sha256)); runs 22:33–23:05 UTC.
Reference minimiser `h213/core.minim` (= h210 `safe.py` to 7.1e-15); every headline number re-done
with an independent brute-force implementation ([`verify.py`](verify.py), different seed, no `core.py`).

Scales 1e7–1e11, random Y in a 20 % window (300 Y per scale, 150 at 1e11; 120 in the verifier).
Sample spacing 6.7e4 (1e8) to 1.3e8 (1e11) against the correlation length L = 0.69 Y^(1/3) = 321 … 3203,
so the Y are independent and no correlation-length correction enters the standard errors.
1e11 was held out of every fit, as section 258 did.

## 1. Reproduction of section 263

| Y | 1e7 | 1e8 | 1e9 | 1e10 | 1e11 |
|---|---|---|---|---|---|
| $\sum\mid B_{\rm run}\mid/\mu$ (here) | 0.10486 | 0.09602 | 0.09161 | 0.09186 | 0.09258 |
| $\sum\mid B_{\rm run}\mid/\mu$ (263) | 0.1030 | 0.0966 | 0.0925 | 0.0924 | 0.0932 |
| $\sum\mid B_{\rm pass}\mid/\mu$ (here) | 0.42225 | 0.48498 | 0.53802 | 0.60345 | 0.67408 |
| $\sum\mid B_{\rm pass}\mid/\mu$ (263) | 0.421 | 0.491 | 0.539 | 0.601 | 0.675 |

Independent implementation: $\sum|B_{\rm run}|/\mu$ = 0.09343 ± 0.00239 (1e8) and 0.08984 ± 0.00167 (1e9),
within 2.8 % and 1.9 % of the primary — the flatness is reproduced under the registered 3 % rule.

## 2. The anatomy of a run (P1: (a) and (c) hold, (b) fails)

Non-narrow columns are clustered, as derived: β' drifts by exactly 2γ per column, so a column
stays inside a near-rationality window for many steps. Mean cluster length 26.06, 40.54, 60.38,
84.72, 127.07 columns; number of clusters 11.11, 15.02, 27.68, 52.99, 94.53 — one per run.
Narrow fraction N_nar/X = 0.819, 0.879, 0.895, 0.910, 0.924 (P1(c)'s band [0.6,0.9] fails
marginally at the top two scales, in the harmless direction).

**P1(b) fails.** N_run = 11.49, 15.60, 28.37, 53.74, 95.37, i.e. N_run ∝ Y^0.230 (local exponents
0.133, 0.260, 0.278, 0.249), not the Y^(1/6) my cluster count predicted. The error is in the cluster
*length*: I derived γ^(-1/2) ∝ Y^(1/4), the data give Y^0.1725 (26 → 127). The non-narrow *fraction*
is right (measured Y^(-0.094) against the derived γ^(1/6) ∝ Y^(-1/12) = Y^(-0.083)), so the mechanism
stands and only the k-weighting of the window lengths is wrong.

Run lengths are extremely skewed: median 3, 5, 7, 10, 15 against mean 113, 282, 499, 847, 1532.

## 3. The run law (P4 holds; the pure power fails the held-out rule)

Within every scale $|B_{\rm run}| \propto \ell^p$ with p = 0.339, 0.343, 0.326, 0.337, 0.334 (pooled log-log fit),
and p = 0.310 ± 0.010, 0.304 ± 0.008 from the independent per-Y fits at 1e8, 1e9 — so **p = 1/3
to within the estimator spread, and 1/2 is excluded decisively.** Residual scatter is a factor
e^1.1 ≈ 3, so $\ell$ alone explains only $R^2$ = 0.31–0.40 of log|B_run|.

The law is *not* scale-free. A two-variable fit on 1e7–1e10 gives

$$|B_{\rm run}| \;\propto\; \ell^{0.335}\,\gamma^{-0.100},$$

and the pure power fitted on those four scales overshoots the held-out 1e11 by **67 %**
($\sum|B|/\sum\ell^{1/3}$ = 0.3243, 0.3991, 0.4143, 0.4480, 0.5007 — a 54 % rise). Dividing by ln K_0 flattens it:

| Y | 1e7 | 1e8 | 1e9 | 1e10 | 1e11 |
|---|---|---|---|---|---|
| $(\sum\mid B_{\rm run}\mid/\sum\ell^{1/3})/\ln K_0$ | 0.1526 | 0.1588 | 0.1431 | 0.1366 | 0.1366 |

Fitting c = 0.1478 on 1e7–1e10 predicts 0.5413 at 1e11 against the measured 0.5006 — **8.1 % out,
inside the registered 15 %.** So the aggregate law is

$$\sum_{\rm runs}|B_{\rm run}| \;\approx\; 0.148\,\ln K_0 \sum_{\rm runs}\ell^{1/3},$$

with the honest caveat that five decades cannot separate ln K_0 from γ^(-0.100) ≈ K_0^{0.3}
(dividing by K_0^{0.3} is equally flat, 0.1746, 0.1899, 0.1738, 0.1668, 0.1646) — the same
log-versus-small-power ambiguity section 258 ran into.

**Section 258's passage law does not lift.** $\sum_{\rm pass\in run}0.129\,k/j_{\min}$ explains only $R^2$ = 0.24–0.35
of log|B_run|, confirming h220's statement. The best single predictor is the realised
$(\sum_{\rm pass}B_{\rm pass}^2)^{1/2}$, $R^2$ = 0.76, 0.84, 0.87, 0.91, 0.93 — rising with scale, as P4 predicted
(≥ 0.60), while the endpoint values explain 0.07–0.08 (P4 predicted ≤ 0.25).

## 4. Why 0.0933 is flat — the decomposition (new)

$$\frac{\sum|B_{\rm run}|}{\mu} \;=\; \underbrace{\frac{\sum\ell^{1/3}}{Y^{1/3}}}_{\text{geometry, falling}}\times\underbrace{0.148\,\ln K_0}_{\text{arithmetic, rising}}\times\frac{1}{0.480}.$$

The geometric factor is measured at 0.16003 ± 0.00041, 0.11903 ± 0.00025, 0.10931 ± 0.00030,
0.10137 ± 0.00023, 0.09155 ± 0.00027 — monotone, fitted exponent **Y^(-0.0555)**, and the
independent implementation returns 0.11905 and 0.10976 at 1e8 and 1e9 (four-digit agreement).

So the run decomposition *does* supply an unbounded saving — $\sum\ell^{1/3} = o(Y^{1/3})$ by Y^0.055 —
and the logarithm eats it exactly. **The logarithm is not removed by passing from passages to runs;
it moves from the passage count into the run law's prefactor.** Section 263's reading (the
ω(log K_0) of section 256 is an artefact of the (k,n,j) partition, and the target is ω(1)) is
correct as a statement about the *bound* $\sum|B_{\rm run}|/\mu$, which is flat with no logarithm; but the
flatness is a cancellation between the two factors above, not the absence of a logarithm.

## 5. The three candidates

**(a) Between runs: the random-sign null, no cancellation (P3(a) holds; two clauses fail).**
R_run = rms_Y(C_nar)/$(E\sum B_{\rm run}^2)^{1/2}$ = 1.095 ± 0.033, 1.117 ± 0.030, 1.056 ± 0.034, 1.127 ± 0.038,
1.099 ± 0.058 — at or slightly *above* 1, i.e. marginally less cancellation than random signs.
Sign-flip permutation null 1.020, 1.017, 0.997, 0.992, 1.014 validates the estimator.
The small ratio $\sum|B_{\rm run}|/\mathrm{rms}(C_{\rm nar})$ of section 263 is heavy tails, not correlation:
$\ell^1/\ell^2$ = 2.201, 2.374, 3.028, 3.911, 4.921 against $\sqrt{N_{\rm run}}$ = 3.389, 3.949, 5.326, 7.331, 9.766
(ratio 0.65, 0.60, 0.57, 0.53, 0.50; my ≤ 0.6 clause fails at the two smallest scales).
My "top 3 runs carry ≥ 50 %" fails from 1e9 up: 0.681, 0.628, 0.492, 0.369, 0.284.

**(b) Inside a run: real but only 13 % (P3(b) fails — I predicted 0.4–0.8).**
R_in = $(\sum B_{\rm run}^2/\sum B_{\rm pass}^2)^{1/2}$ = 0.943 ± 0.021, 0.959 ± 0.022, 0.895 ± 0.015, 0.869 ± 0.014,
0.873 ± 0.015 (independent implementation 0.916, 0.860). The bars exclude 1 at the three largest
scales, so h219's adjacent-pair mechanism does act one level up — but at a constant 13 %, not the
factor my prediction demanded, and the registered threshold for *claiming* it (≤ 0.8) is not met.

**(c) The boundary hypothesis is dead (P3(c) fails in the strong direction).**
Cutting each run at a uniformly random interior point, corr(B_left, B_right) =
+0.014 ± 0.026, +0.002 ± 0.026, −0.024 ± 0.020, +0.007 ± 0.016, −0.029 ± 0.017; at the midpoint
−0.007, +0.032, −0.026, −0.011, −0.043; independent implementation −0.014 (1e8), −0.070 (1e9).
**Zero at five scales and two implementations**, against −1 for a boundary term and 0 for a bulk
random walk. E|B_half|/E|B_run| = 0.662, 0.652, 0.663, 0.663, 0.678 against the bulk value 0.707.
corr(|B_run|, |ψ_first − ψ_last|) = 0.085, 0.030, 0.043, 0.054, 0.039. So item 4 of the directive
is refuted with a bar: **the run sums do not telescope, and the mass is not a boundary term.**

## 6. Where the mass lives — a correction to section 263 (new)

Section 263 read the $\ell^1/\ell^2$ deficit as "a few long runs carry the mass". The mass is in fact
migrating the other way. With the Farey cell scale γ^(-1/2) = 19.9, 35.4, 62.9, 111.8, 198.8:

| Y | 1e7 | 1e8 | 1e9 | 1e10 | 1e11 |
|---|---|---|---|---|---|
| share of $\sum\mid B_{\rm run}\mid$ in runs shorter than one cell | 0.299 | 0.332 | 0.414 | 0.473 | **0.532** |
| share of runs shorter than one cell | 0.683 | 0.759 | 0.825 | 0.867 | 0.903 |
| share of mass in the top decile by length | 0.312 | 0.397 | 0.390 | 0.454 | 0.472 |

At 1e11 the majority of the mass sits in runs *shorter than one Farey cell*, which are 90 % of all
runs. The long runs are not the obstruction; the short ones are, and there are Y^0.23 of them.

## 7. What 48 needs, after this

The elementary bound available at every Y is $\sum|B_{\rm run}| \approx 0.148\ln K_0\sum\ell^{1/3} = 0.0933\mu$.
Closing 48 needs an unbounded saving on it. Two concrete objects, in order of cheapness:

1. **Beat the logarithm in the prefactor** — show $\sum|B_{\rm run}| = o(\ln K_0\cdot\sum\ell^{1/3})$. The geometric
   factor already supplies Y^0.055 of saving; the whole question is whether the prefactor's
   logarithm (or $\gamma^{-0.1}$) is real or an artefact of $\ell^1$ bookkeeping at the *run* level, exactly as
   section 263 showed it was at the passage level. The run decomposition was found by merging
   passages; the next merge — runs into *cell blocks* of length γ^(-1/2) — is untried, and §6 says
   that is where the mass now is.
2. **The short runs.** For $\ell$ below one cell the run holds no complete period, so neither 258's
   passage law nor the $\ell^{1/3}$ law has a mechanism there; and they now carry more than half the
   mass. A law for $\ell < \gamma^{-1/2}$ is the smallest open object in the chain.

Both are constants-level questions, so neither is blocked by sections 248/250's caps, which bind
only methods blind to the weight phases. Nothing here closes 48, as P5 predicted.

## 8. Registered scoring

Holds: P1(a); P1(c) at the three smaller scales; P3(a)'s main clause and its permutation null;
P4 in full; P5. Fails: **P1(b)** (N_run ∝ Y^0.230, not Y^(1/6) — my cluster-length exponent is
wrong); **P2** (I predicted the ln K_0 reading of the mass per run would fail and mine would hold;
mass per run / ln K_0 = 0.457, 0.563, 0.551, 0.555, 0.609 rises only 8 % over 1e8–1e11 against the
≥ 25 % I demanded, so h220's reading survives and mine does not); **P3(a)**'s top-3 clause (from 1e9)
and its $\ell^1/\ell^2 \le 0.6$ clause (at 1e7–1e8); **P3(b)** (0.87–0.96, not 0.4–0.8); **P3(c)** (zero, not
−0.5…−0.1 — the boundary structure is absent, not partial).
Verdict rule: the pure power law **fails** the 15 % held-out test (67 % out); with the ln K_0
prefactor it **passes** at 8.1 %. No boundary law is claimed (needed ≤ −0.7, measured 0.00).
No inside-run law is claimed beyond "13 %, bar excludes 1" (needed ≤ 0.80, measured 0.87).
Flatness reproduced by an independent implementation within 2.8 % (rule: 3 %).
