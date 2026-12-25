# gapH47: referee of h41/PROOF.md + h45 (general-curve average vertex theorem), loops 448-451

Registered 15:01:06 UTC (sha ecc1fe3e...), hulls run 15:01-15:02 UTC. Code: `ellipse_hull.py` (own code: per-column extreme
lattice points, exact integer monotone chain; verified against scipy ConvexHull at r = 37.3, 101.7, 523.9: 36/36, 66/66, 188/188).

## Numerical test (rotated ellipse a = 1, b = 0.6, angle 0.3 rad; Omega = 2 pi (ab)^(1/3) = 5.29944, numeric integration agrees to 1e-12)

| R | radii | mean r^(-2/3) f_0 | s.e. | prediction 0.54967 Omega | deviation |
|---|---|---|---|---|---|
| 3000 | 300 | 2.9091 | 0.0030 | 2.9129 | -0.13 % |
| 6000 | 300 | 2.9113 | 0.0022 | 2.9129 | -0.06 % |
| 12000 | 100 | 2.9142 | 0.0032 | 2.9129 | +0.04 % |

Clauses (1)-(3) pass (1.5 %, 2.5 %, s.e. < 1 %); all three means are within one standard error of the prediction. No sign
claim was registered; the deviations are at the noise level, not "from above".

## Lemma-by-lemma

Lemma 1 (edge criterion): complete and exact. Minor: assumes P_r is a genuine polygon (fine for large r) and that lattice points on
the boundary of rK are included (rK compact): consistent with Lemma 2's open chord only up to a measure-zero set of r. Routine.

Lemma 2 (widths and phases): phase recursion exact. Width: with C^3 the two chord endpoints shift by the same O(l^2/r) to first
order, so the width's relative error is in fact O((l/r)^2) + o(l/r); the stated O(t/r) is correct and conservative. Uniformity in
lambda: for lambda >= epsilon, W_j <= 2 sqrt(2(J+1)/epsilon) is bounded, so the constants depend on epsilon only, and epsilon is
fixed before R -> infinity: fine. C^2 would suffice (error o(1) uniformly by uniform continuity of kappa): not a gap, a remark.

Lemma 3 (Riemann sum): correct as written, two routine fixes. (a) Theorem states H -> infinity but the proof's bound 1/t + log t/H
needs H >> log R; choosing Q = min(H, t/sqrt 2) in Erdos-Turan gives D << (log H)/H + 1/t, so H -> infinity does suffice: fix the
exposition. (b) Needs h(v) > 0 and |tau_v| << 1/t, i.e. 0 in the interior of K. This is NOT without loss of generality (translating K
changes the lattice problem). Fix: directions with |h(v/|v|)| < eta have angular measure O(sqrt eta) (h vanishes at most quadratically
in the angle) and are an extra tail O(sqrt eta); the rest work with h >= eta t. Routine. (c) The drift term H/t is what forces
H = o(R^(1/3)); for the disc tau_v = 0 exactly, so the disc needs only H -> infinity, H = o(R). For general K the restriction is a
feature of this method (the real alpha = N_v/t^2 - tau_v/h(v) has no Diophantine control), not an artefact of the exposition.

Lemma 4: proved, two lines, correct.

Lemma 5 / h45 Theorem S: the reciprocity nu/n = a/(bn) - abar/b is verified and exact; the completion + Weil/Estermann bound gives
the inner sum << h^(1/2) tau(b) b^(1/2) log b uniformly in the interval; the Erdos-Turan step is right. One point to state: the
proof needs equidistribution over the actual lambda-cells, which are regions between two curves t = (lambda r/kappa(sigma))^(1/3),
not annular sectors; for each b the admissible a still form an interval (the region is star-shaped in the octant), so Theorem S
applies verbatim, or approximate by annular sectors at cost O(eta). Routine. Hypothesis S is a theorem; h45's label is right.

Lemma 6: (a) Moebius count for a region with piecewise smooth boundary: routine. (b) perimeter tail: correct and deterministic.
(c) correct. (d) "by the same length argument inside the model" is a hand-wave; a two-line rigorous bound exists: the first line
with W > 1 has W <= 1 + 4/lambda and theta uniform, so P_edge(lambda) <= 4/lambda, and the integral tail is << Lambda^(-1/3).

Assembly: (i) The step "average of E = P^(s) + O(D_v)" is not literally true for an indicator of a region (Koksma-Hlawka needs
bounded variation); for a region bounded by finitely many smooth curves the error is << D_v^(1/2) (Niederreiter's isotropic
discrepancy in dimension 2) or D_v^(1/3) by box approximation: still o(1), conclusion unchanged. Routine. (ii) P^(s)(lambda) is in
fact continuous in s everywhere (its discontinuity set in (phi, theta_0) is a curve for every s), so the "finite set of rational s"
caveat is unnecessary. (iii) Order of limits (R -> infinity, then eta, epsilon -> 0, Lambda -> infinity) is correct; all errors
except the Lemma 3/5 ones are uniform in r. (iv) Consistency h41/h45: identical definitions of N_v and s_v (N_v q = -p' mod t^2).

## Verdict

Publishable after routine fixes. No step needs a new argument; no error found. Fixes to make: Q = min(H, t/sqrt2) in Lemma 3;
the 0 in int K / small-h tail; the rigorous P_edge <= 4/lambda tail; the Koksma-Hlawka replacement (isotropic discrepancy);
lambda-cells as star-shaped regions in Theorem S; state C^2 suffices (optional). The independent rotated-ellipse test confirms the
constant to 0.1 % at R = 3000-12000, registered. Open as before: integer radii, pointwise, closed form of I.
