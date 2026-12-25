# gapH50: the 3-d facet count, direction by direction, exactly

Loops 462-467 (fork hand-off). Scratch only. All numbers from `facets.c` (modes exact / phi / shell / model),
`hull3.py` (copied from h44, Qhull), `haar_ref.py`, `haar02.py` (copies of h44's Haar sampler `mc.py`).

## 1. The exact per-direction criterion (proved + verified)

For primitive v in Z^3 the lattice planes orthogonal to v are {x : <x,v> = m}, m in Z, spaced 1/|v|;
plane m is the coset m w + L_v with <w,v> = 1 and L_v = Z^3 ∩ v^perp (covolume |v|). The inter-plane
translation sigma_v = (projection of w onto v^perp) mod L_v is a torsion point: |v|^2 w - v in L_v,
so sigma_v has order dividing |v|^2.

Facet of conv(rB ∩ Z^3) with outer normal v  <=>  the plane of largest m that holds a lattice point of
the ball holds three non-collinear ones (the facet is the hull of those points; a facet with normal v lies
on the supporting lattice plane in direction v, which is that first non-empty plane; distinct v give
distinct facets). Integer implementation: Gauss-reduced integer basis (k1, k2) of L_v, bounding box from
the Gram matrix, membership |x|^2 < r^2 in exact integers.

Verification against Qhull facet counts (facets merged by exact primitive normal), radii with r^2
non-integer so that no lattice point lies on the sphere:

| r        | Qhull f_2 | per-direction sum | largest facet normal |v|^2 |
|----------|-----------|-------------------|-----------------------------|
| 60.0003  | 2756      | 2756              | 581  (mu = r/|v|^2 = 0.103) |
| 90.0003  | 5180      | 5180              | 1214 (0.074)                |
| 150.0003 | 11348     | 11348             | 2926 (0.051)                |

Exact agreement at all three radii (cap |v|^2 <= 10000 in each case; raising the cap from 1600 to 10000
at r = 60 changed nothing). The criterion is exact.

Observation: the real average f_2/Omega_3 over 120 random real radii in [60, 80] (non-arithmetic radii)
is 0.4801 +- 0.0046 with per-radius sd 0.050 (10 %), the same as h44's sqrt(n) sweep (0.4839 +- 0.0023).

## 2. Which randomness matters: the torsion phase, not the depth phase

phi mode (m0 = floor(70|v|) exact, depth phase phi uniform per direction, six seeds): 0.5227, 0.5135,
0.5181, 0.5144, 0.5113, 0.5116: mean 0.515, spread 0.004. A single assignment of torsion phases, with
the depth phases randomised, sits 6 % above the real average and fluctuates only 0.8 % between seeds.
So the 10 % radius-to-radius scatter of f_2 is carried by the torsion phases m0 = floor(r|v|) mod |v|^2
(correlated across directions through the common r), not by the depth phases {r|v|}. The honest finite-r
theory is therefore the average over both phases:

model mode: every primitive v with |v|^2 <= V2max, L_v and sigma_v exact, m0 uniform mod |v|^2,
phi uniform, ball radius r:

| r    | V2max (mu_min) | directions | f_2/Omega_3 (model) |
|------|----------------|------------|---------------------|
| 70   | 2500 (0.028)   | 435 554    | 0.4802 +- 0.0013    |
| 120  | 4000 (0.030)   | 881 690    | 0.4830 +- 0.0012    |
| 240  | 8000 (0.030)   | 2 493 410  | 0.4862 +- 0.0011    |
| 1000 | 30000 (0.033)  | 18 105 122 | 0.4891 +- 0.0008    |
| 3000 | 90000 (0.033)  | 94 084 970 | 0.4901 +- 0.0005    |

At r = 70 the model gives 0.4802 +- 0.0013 against the real averages 0.4801 +- 0.0046 (this note) and
0.4839 +- 0.0023 (h44): the direction-exact model with uniform phases IS the finite-r law. The Haar mass
below mu = 0.033 is < 1e-4 of J, so the caps are immaterial for the model values.

## 3. Shell averages at fixed mu: convergence to Haar

shell mode: primitive v with |v| in [T, 1.1T), r = mu |v|^2, m0 and phi uniform; Haar reference from
h44's sampler with 40 000 samples per mu (200 000 at mu = 0.2).

| mu  | T = 20  | T = 40  | T = 80  | T = 160 | Haar              |
|-----|---------|---------|---------|---------|-------------------|
| 0.2 | 0.01548 | 0.01625 | 0.01658 | 0.01668 | 0.01656 +- 0.00029 |
| 0.5 | 0.1889  | 0.1878  | 0.1885  | 0.1883  | 0.1890 +- 0.0020  |
| 1   | 0.4306  | 0.4273  | 0.4281  | 0.4284  | 0.4273 +- 0.0025  |
| 2   | 0.6323  | 0.6313  | 0.6311  | 0.6316  | 0.6338 +- 0.0024  |

(se of the shell values 0.0002-0.0008 at T = 20, 40; 0.00006-0.0002 at T = 160.) At mu >= 0.5 the shell
average equals Haar already at T = 20. At mu = 0.2 the deficit is 7 % at T = 20, 2 % at T = 40 and gone
(within Haar's error) at T >= 80: with the limit taken as the T = 160 value, the deficits 0.00120,
0.00043, 0.00010 give beta_T between 1.3 and 2 in T; with the limit at the Haar point they give beta_T
about 1. Either way the joint (shape, torsion translation) distribution equidistributes over shells,
and the deficit of the finite-r constant comes from the small normals |v| <~ 30, which carry the
small-mu part of J at r ~ 100 (q = r/mu).

Dictionary with two dimensions: the 2-d shift s_v = N_v/t^2 of h41 is exactly the inter-line
translation; its equidistribution over sectors is Hypothesis S, proved in h45 by Hooley's reciprocity
and Weil's bound. The 3-d analogue is the equidistribution of (L_v shape, sigma_v) over shells of
normals, measured here, not proved: this is the 3-d Hypothesis S. (Shapes alone: Aka-Einsiedler-Shapira,
recalled; the joint statement with the torsion translation we do not know in print.)

## 4. The corrected law and the limit

f_2(rB) = C_3(r) Omega_3, C_3(r) increasing in r: 0.480 (70), 0.483 (120), 0.486 (240), 0.489 (1000),
0.490 (3000). Fit a - b r^(-beta) to the five model values: a = 0.4911 +- 0.0014, beta = 0.64 +- 0.27;
with beta fixed at 1/2 (the shell rate beta_T ~ 1 in T = sqrt(r/mu)): a = 0.4920 +- 0.0006. Haar (h44):
0.4942 +- 0.0026. The limit is consistent with Haar at about one sigma; the approach is slow
(deficit ~ r^(-1/2) to r^(-2/3)), and at r = 3000 the constant is still 0.8 % below Haar. Whether the
limit is exactly the Haar value rests on the equidistribution of section 3 (measured) and on the Haar
constant's own precision (+- 0.5 %).

## 5. Registered test at r in [1000, 1200]

PREDICTION.txt, sha256 c3deb845..., 15:33:44 UTC, before the radii were drawn. See REPORT for the
outcome (C1 mean in [0.477, 0.501]; C2 mean below Haar 0.4942; C3 exactness at r = 150.0003: passed,
11348 = 11348). Cap |v|^2 <= 25000 at r ~ 1100 (mu_min 0.040-0.048): Haar mass below is 0.07 % of J, so
the counts miss an estimated 0.07 % of facets; a subset is recomputed with cap 60000 to measure this.

## 6. Outcome of the registered test (15:48 UTC)

120 random real radii in [1000, 1200] (seed 11, drawn after registration), exact per-direction counts
with cap |v|^2 <= 25000: mean f_2/Omega_3 = 0.4894 +- 0.0008, per-radius sd 0.0091 (1.9 %; it was 10 %
at r ~ 70: the relative scatter falls like r^(-0.6)).
 C1 (mean in [0.477, 0.501]): PASS.   C2 (mean below Haar 0.4942): PASS, 5.8 sigma below.
 C3 (exact criterion at r = 150.0003): PASS, 11348 = 11348.
Model prediction 0.4891 +- 0.0008: agreement at 0.4 sigma.
Truncation check (21 of the radii recomputed with cap 60000): the cap-25000 counts miss 0.11 % of the
facets on average (max 0.27 %; the largest facet normal found has |v|^2 = 54122, mu = 0.02). Corrected
mean 0.4899 +- 0.0008: still 5 sigma below Haar, 1 sigma from the model (whose own cap mu_min = 0.033
costs a comparable 0.05 %).
