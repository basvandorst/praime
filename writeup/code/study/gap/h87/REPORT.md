# Referee of h78/PROOF.md: P_facet(mu) <= C mu^2 (gapH87, loops 632-636)

Verdict: the proof HOLDS after one minor fix in Step 3 and three constant corrections. The theorem
P_facet(mu) <= C mu^2 for mu <= mu_0 (effective mu_0) is proved, hence J = int mu^(-5/2) P dmu < infinity.

## Findings

1. (fine) Setting: for each fixed index J the map (tau, g) -> (tau + Jg, g) preserves the product measure,
   so tau' is uniform and independent of g; the events E_J are disjoint. Correct.
2. (fine) Lemma 1: area >= 1/2 and (3 sqrt3/4) rho^2 give rho_J >= 0.6204; J >= 0.19245/mu - 1 >= 0.19/mu for
   mu <= 2.4e-3; ell_2 < 2 rho_J; the u-lines (spacing 1/ell_1) give ell_1 > 1/(2 rho_J). Correct.
3. (fine) Lemma 2 (chord, two-point phase set of length c - lambda centred at lambda/2), Lemma 3
   (rho_J - rho_{J-m} in [m mu/rho_J, 1.18 m mu/rho_J], 1.42 is slack). Correct.
4. (fine, one sentence to add) Lemma 4: translates disjoint (0.44 < ell_1), f-hat formula, c_f >= 0.038,
   L* isometric to L so ell_1(L*) = ell_1(L) >= 1/2, tails uniform. The step "as c_f < 2S" needs a reason:
   f(P_1) = 1 <= c_f + S and c_f <= pi r_1^2 = 0.152 give S >= 0.85 > c_f/2. Add this sentence.
5. (fine) Lemma 5: Dirichlet, progression of step theta, (N/k - 2) theta < 1 gives theta < 2K/N for N >= 4K,
   measure 4K^2/N. Correct.
6. (fine, constants) Lemma 6: kappa = 1 - 1e-3 - 0.01/0.6204 = 0.98288 (text: 0.9830); r' >= 0.6098, h >= 1.2196
   (text: > 1.22). The chain survives: 4 sqrt(1 - kappa^2) = 0.737 < 1, two same-side lines <= 0.0172 apart < h.
   The subsequence m = j n' (lines of F proper), the foot q_j at j alpha'' on the geodesic, the emptiness of
   D(q, r') for all q in F, and (a)-(c) were rederived and are correct. Write kappa >= 0.9828, h >= 1.21.
7. (fine) Proposition A: the two tolerances (beta_J and 4K^2/N(J)) decrease in J, so the union over J is the
   condition at J_min; sigma_g and t_g independent uniform; t -> n' t preserves the measure on R/|xi_0| Z;
   #xi <= C(Xi) uniform. Bound C'/J_min^2 <= C_A mu^2. Correct.
8. (GAP, minor, fix available) Step 3, case ell_1 > 10 sqrt(mu): Lemma T is applied with M_1' = floor(M_3/8),
   M_3 = ell_1^2/(63 mu). For 10 sqrt(mu) < ell_1 < 22.45 sqrt(mu) one has M_3 < 8, M_1' = 0, and (3.3) is
   not justified as written (and 256 mu/ell_1^2 is between 0.51 and 2.56 there, so it is not trivially true).
   Fix: Lemma T is not needed in Step 3. The m = 1 constraint alone gives ||gamma||_{ell_1} <= a' + b' =
   49.5 mu/ell_1, hence Pr_gamma <= 99 mu/ell_1^2 <= 256 mu/ell_1^2, valid whenever M_3 > 1, i.e. ell_1^2 > 63 mu,
   which covers the whole case ell_1 > 10 sqrt(mu). Replacement text for (3.3):
   "Taking m = 1 in ||m gamma|| <= a' + b' m gives ||gamma||_{ell_1} <= 49.5 mu/ell_1, so Pr_gamma <= 99 mu/ell_1^2."
   All later constants only improve.
9. (constants) Step 2: with d_1 <= rho_J the bound is c_0^2 - c_1^2 <= 73 mu, not 70 mu
   (8(1.42 + 6.3) + 8 x 1.42 = 73.1). Using d_1 <= 0.09/rho_J (shown two lines later, and used in Step 3) gives
   63 mu; write 63 mu in both places. Then d_1 lies in an interval of length 15.8 mu/rho_J, Pr_theta0 <= 33 mu/rho_J^2.
   Step 1: rho_{J-m}, rho''_m >= 0.656 rho_J (text: 0.69), still giving rho_{J-m} - rho''_m <= 1.5 lambda.
   Lemma 7: the root is ell_1 <= 0.519 (0.53 is a valid upper bound). eps_sigma = 6.30 mu/rho_J holds with
   floor(J/8) >= J/8.4 for J >= 476.
10. (fine) Step 4 and Proposition B: J pinned to <= ell_1^2/(8 mu) + 2 values; Fubini over the four independent
    uniform coordinates; products 3.45e7 mu^4 and 1.21e6 mu^3; Haar tail 3t^2/pi valid for t <= 1. Correct.
11. (fine) Assembly: rho_J <= 1 / > 1 exhaustive; mu_0 = 1e-3 together with the absolute requirement
    theta_0 J_min >= 4 K n' + 2 n' (K <= 200 Xi + 1, n' <= 2 Xi) is effective since Xi is absolute.
12. (remark) Nothing uses the Haar measure in the compact regime beyond ell_1 >= 1/2; the statement there is
    for every fixed L. The exponent 2 is the glue alone, as the text says.

## Numerics (ref.py; r01.json, r005.json, r003.json, r002.json; fresh Sobol seeds, h58 sampler unchanged)

| mu | N | facets | P_facet (this run) | h78 / h72 | median J | ||<xi,g>|| J on facets: med / 90% / max | control (random g, same L): med / 90% |
|---|---|---|---|---|---|---|---|
| 0.1 | 2^20 | 1523 | 1.45e-3 +- 0.04e-3 | 1.46e-3 | 3 | 0.044 / 0.136 / 0.30 | 0.066 / 0.18 |
| 0.05 | 2^20 | 112 | 1.07e-4 +- 0.10e-4 | 9.8e-5 | 6 | 0.052 / 0.168 / 0.25 | 0.150 / 0.45 |
| 0.03 | 2^22 | 56 | 1.34e-5 +- 0.18e-5 | 1.33e-5 | 9.5 | 0.071 / 0.194 / 0.22 | 0.32 / 0.81 |
| 0.02 | 2^22 | 9 | 2.1e-6 +- 0.7e-6 | 2.5e-6 | 16 | 0.072 / 0.149 / 0.16 | 0.47 / 1.49 |

Here the minimum is over all dual xi with 0 < |xi| <= 3 (30-60 vectors), and the control re-draws g uniformly
on the same lattices. (b) The confinement prediction holds: in every facet (1700) the minimum of ||<xi,g>|| J
is <= 0.30, and on the compact-regime facets (rho_J <= 1) <= 0.29; the facet median stays at 0.05-0.07
(a 1/J law) while the control median grows like J (0.07 -> 0.47). (c) A direct test of Lemma 6's dense case is
not possible on facet samples (the lemma says it never occurs); the torsion coordinate alpha'' of the minimising
primitive xi_0 with k <= 10 is as small on facets as on controls at these mu (median 0.03-0.04 of the circle),
because 10 multiples of a random point already come within 1/40 of 0; the parallel resonance is not visible at
mu >= 0.02, consistent with h78's reading that the parallel coordinate sits near torsion points of bounded order.
Thin-regime facets occur (rho_J up to 3.4 at mu = 0.1, ell_1 down to 0.15).

## Replacement texts

- Lemma 4, after "(as c_f < 2S)": add "(indeed f(P_1) = 1 <= c_f + S and c_f <= pi r_1^2 = 0.152)".
- Lemma 6: "kappa >= 0.9828", "r' >= 0.6097", "h >= 1.21", "0.0172 apart".
- Step 2: "c_0^2 - c_1^2 <= 63 mu (using d_1 <= 0.09/rho_J, shown below from c_0^2 <= ell_1^2 + 73 mu)";
  "(3.2) Pr_theta0 <= 33 mu/rho_J^2".
- Step 3, case ell_1 > 10 sqrt(mu): replace the Lemma T paragraph and (3.3) by
  "Taking m = 1 (allowed since M_3 > 1) gives ||gamma||_{ell_1} <= a' + b' = 49.5 mu/ell_1, so
  Pr_gamma <= 99 mu/ell_1^2. (3.3)"; in Proposition B replace 256 by 99 (product 1.34e7 mu^4, 4.7e5 mu^3).
