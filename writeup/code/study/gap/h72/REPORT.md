# H72: referee of the open choices in FACET_THEOREMS_3D_25DEC.md (17:04 UTC, 25 Dec 2026)

Own code: `smallmu.py` (imports the sampler of `../gap/h58/qmc.py` unchanged, adds the diagnostics
below). Runs: `r_<mu>.json` (seed 1, 2^21 Sobol points), `r2..r5_0.02.json` (seeds 2-5 at mu = 0.02).
Memory cap 1.5 GB: 2^22 points do not fit; the pooled sample at 0.02 is 5 x 2.07e6.

## 1. The small-mu bound exp(-0.117/mu): the inequality is proved, the rate is not

Two steps are hidden in the manuscript's one sentence.

**Step (a), proved.** Three non-collinear points of a coset of a unimodular lattice span a triangle of
area >= 1/2, and the smallest disc containing a triangle of area 1/2 has area A* = 2 pi/(3 sqrt 3) =
1.2092 (acute: circumdisc, max inscribed triangle is equilateral; obtuse: diameter = longest side,
area <= d^2/4 gives disc area >= pi/2 > A*). Hence

    P_facet(mu) <= P_allempty(mu) := P(first non-empty disc has area >= A*).

**Step (b), heuristic and numerically false.** The manuscript's rate exp(-A*^2/(4 pi mu)) =
exp(-0.117/mu) is the Poisson value for P_allempty: independent empty events for the ~A*/(2 pi mu)
discs, Prod exp(-A_j) = exp(-sum A_j). Measured (label computed):

| mu | P_allempty measured | exp(-0.117/mu) | ratio | P_facet measured |
|---|---|---|---|---|
| 0.2 | 0.5551 | 0.5589 | 0.99 | 1.66e-2 |
| 0.1 | 0.2878 | 0.3124 | 0.92 | 1.47e-3 |
| 0.05 | 0.1044 | 0.0976 | 1.07 | 9.6e-5 (199 hits) |
| 0.02 | 0.02851 | 0.00297 | **9.6** | 2.5e-6 +- 0.5e-6 (26 hits in 1.03e7) |

P_allempty decays like a power, local exponent 0.95 -> 1.47 -> 1.41 between the nodes, not like
exp(-c/mu). Mechanism: 68 % of the all-empty samples at mu = 0.02 have shortest lattice vector
l_1 < 0.5 (30 % at mu = 0.2; median over all samples 0.73): the lattice is a stack of lines, and a
disc of radius below half the line spacing 1/l_1 is empty whatever the translate; the Haar measure of
{l_1 < eps} is ~ eps^2, so the all-empty probability is polynomial in mu. Independence of the
translates fails exactly for these lattices.

So the chain "P_facet <= P_allempty <= exp(-0.117/mu)" breaks at the second inequality. The numerical
statement P_facet(mu) <= exp(-0.117/mu) still holds at every node measured (2.5e-6 vs 3.0e-3 at 0.02)
but has no proof. Required relabel: the row "small-mu bound ... proved (area 1/2 argument)" must become
"P_facet <= P_allempty proved; exp(-0.117/mu) is the Poisson heuristic, refuted for P_allempty at
mu <= 0.02; P_facet itself measured below it".

**What the data say P_facet does.** ln P against ln mu: exponents 3.5 (0.2 -> 0.1), 3.9 (0.1 -> 0.05),
4.0 (0.05 -> 0.02): P_facet ~ 16 mu^4 on [0.02, 0.2] (label empirical). The manuscript's "fit
ln P = a - b/mu with b ~ 0.1" is a local tangent to this power law and should be dropped.
Why facets are rarer than empty runs: in a line-stack lattice the first non-empty disc touches one
line and holds only collinear points; a facet needs the disc to reach two lines within one area step
2 pi mu, which pins the centre to a strip of width ~ mu/R. Consistent with the diagnostics: at
mu <= 0.05 **every** facet sample (199 + 26 of them) has the glue vector g within angle
<~ 2 pi mu/A* of the shortest lattice vector (sin(angle) |g| A*/(2 pi mu) < 0.5), and 75-90 % have
|g| < 2.6 mu. Small-mu facets come only from glue vectors nearly parallel to the shortest vector:
a frozen-direction mechanism, the analogue of the plane's resonant directions. Label: empirical.

## 2. Does J converge at mu -> 0 rigorously?

J = int mu^(-5/2) P_facet dmu converges at 0 iff P_facet = O(mu^(3/2 + eps)). The proved bound
P_facet <= P_allempty does **not** suffice: P_allempty ~ mu^1.4 measured, and a line-stack lattice with
l_1 ~ eps occurs with probability eps^2 and keeps all discs up to area ~ 1/(4 eps^2)... empty, which
gives P_allempty >> mu^(3/2) for any rigorous route through P_allempty alone. Convergence of J is
therefore **computed** (measured exponent 4; head below 0.02 contributes 3.5e-4 by the power law,
within the stated +-0.0010), not proved. A proof needs the two-line argument above made rigorous: the
probability that a Haar-random affine lattice has two lattice lines meeting the disc within one area
step. This is a bounded, two-dimensional calculation on the space of lattices (Siegel/Rogers for
pairs of primitive vectors), not done here.

## 3. The d >= 4 conjecture: the mu-power and the prefactor are wrong (derived)

In d dimensions the slice at depth delta = (j + phi)/|v| of rB is a (d-1)-ball of radius
sqrt(2 r delta); its volume divided by the slice covolume |v| is proportional to
(j + phi)^((d-1)/2) r^((d-1)/2) |v|^(-(d+1)/2). The right normalised parameter is therefore

    mu_d = r^((d-1)/2) |v|^(-(d+1)/2)      (d = 3: r/|v|^2, as in the manuscript),

not "r/|v|^2 up to normalisation". With t = |v|: t = (r^((d-1)/2)/mu)^(2/(d+1)),
t^(d-1) dt = (2/(d+1)) r^(d(d-1)/(d+1)) mu^(-(3d+1)/(d+1)) dmu. Hence

    f_{d-1}(rB) ~ |S^(d-1)| (2/(d+1)) J_d / zeta(d) r^(d(d-1)/(d+1)),
    J_d = int_0^inf mu^(-(3d+1)/(d+1)) P^(d)_facet(mu) dmu,   C_d = 2 J_d /((d+1) zeta(d)).

Checks: d = 3 gives mu^(-5/2) and J/(2 zeta(3)) (the manuscript's formulas); the r-exponent is the
Barany-Larman order for every d. The manuscript's J_d has mu^(-(d+2)/2) (= -3 at d = 4, correct value
-13/5) and C_d = J_d/((d-1) zeta(d)) (1/3 at d = 4, correct 2/5); both coincide with the right values
only at d = 3. For a general body the integrand K_g^(1/(d+1)) dS is right: with principal radii
R_i the slice is an ellipsoid of volume ∝ delta^((d-1)/2) K_g^(-1/2), so mu_d carries K_g^(-1/2),
t^d ∝ K_g^(-d/(d+1)), and K_g dS . K_g^(-d/(d+1)) = K_g^(1/(d+1)) dS. Fix: replace the displayed
formula and drop "up to the normalisation of mu". Label of the fixed statement stays conjecture (P^(d)
and J_d uncomputed).

## 4. x^2 + y^2 + z^2 <= N with integer N (transfer from real r)

The manuscript says the step N -> N+1 moves G by |v|/(2r) << 1 "as in the plane". Check: r = sqrt N,
dr = 1/(2 sqrt N), the depth phase phi = 1 - {r|v|} moves by |v|/(2 r) = |v|/(2 sqrt N); with
|v| ~ sqrt(r/mu) = N^(1/4) mu^(-1/2) the move is N^(-1/4)/(2 sqrt mu) -> 0 for fixed mu. Correct
for every fixed mu; for mu -> 0 at fixed N (|v| up to ~ r) the move is of order 1, but that range
carries no mass (power law of section 1). The sentence is right; add "for fixed mu" to be exact.

## 5. Citations (recalled, not fetched; confidence medium)

- Barany, Larman, The convex hull of the integer points in a large ball, Math. Ann. 312 (1998) 167-181.
- Einsiedler, Mozes, Shah, Shapira, Compositio Math. 152 (2016) 667-692.
- Marklof, The asymptotic distribution of Frobenius numbers, Invent. Math. 181 (2010) 179-207.
- Schmidt, The distribution of sublattices of Z^m, Monatsh. Math. 125 (1998) 37-81.
- Aka, Einsiedler, Shapira, Integer points on spheres and their orthogonal lattices, Invent. Math. 206
  (2016) 379-396; ... orthogonal grids, J. Lond. Math. Soc. (2) 93 (2016) 143-158.
Volumes and pages should be checked against the journals before any submission; not done here.

## 6. Verdict and required edits

1. Line 35-36 and the table row at 164: split into the proved inequality and the heuristic rate;
   state P_facet ~ 16 mu^4 measured on [0.02, 0.2]; delete the b ~ 0.1 fit; add the frozen glue
   direction as the mechanism (empirical).
2. Lemma 0: add "convergence of J at 0 is computed (exponent 4 measured), not proved; P_allempty
   ~ mu^1.4 cannot prove it".
3. Section on d >= 4: replace the formula by the one in section 3 above.
4. Integer N: add "for fixed mu".
5. Nothing found against Lemma 5, the assembly 4 pi J/(2 zeta(3)), or the EMSS reduction's use;
   the C_3 value is untouched (the head correction 3.5e-4 is inside the error bar).

Score impact: none (the 3-d constant and theorems stand); one proved label downgraded, one conjecture
formula corrected.
