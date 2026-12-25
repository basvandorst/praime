# gapH83: referee of FACETS_ALL_D_25DEC.md (loops 614–617, 18:06 UTC)

Checked against FACET_THEOREMS_3D_25DEC.md, GAP_25DEC.md 106–108, h71/DERIVATION.md, h50 logs. Script: check.py (sympy for the direction-sum calculus, mpmath constants, h50/h71 numbers).

## Findings

1. **Gap (Theorem A_d, and the same sentence in the 3-d manuscript's Theorem A).** "the tails are deterministic" covers the hull side only. The model side, sum over |v| >= U of P_v(mu_v(R)), is an infinite sum whose convergence needs the orbit-averaged P_v(mu) to decay summably at small mu (equivalent to the J_d head), which is proved only for d = 2. The 3-d manuscript (mu-partition paragraph) already invokes "the small-mu law of Lemma 0" there, i.e. a computed fact. For d = 3 the orbit average is never trivially zero (mu = R/n: the sections before the simplex threshold visit only 0.19 n/R of the n cosets). Replacement for Theorem A_d: state it with the sum truncated to |v| <= eta^(-1) R^((d-1)/(d+1)) and an error O(eta) R^(d(d-1)/(d+1)) + o(R^(d(d-1)/(d+1))) for each fixed eta (the deterministic tail (i) gives exactly (d-1)! |dK| eta relative), eta -> 0 after R -> infinity; or add "modulo the small-mu decay of the orbit-averaged P_v" to the label. Same fix for the 3-d manuscript's Theorem A and status row.

2. **Wrong formula, harmless (Lemma 2_d, j*).** rho_j = sqrt(2(j+phi)) mu^(1/(d-1)), so j* = ceil(rho_cov^2 mu^(-2/(d-1))/2), not rho_cov^(d-1)/(c_d mu). At d = 3, mu = 0.01, rho = 1: 50 against the note's 15.9 (factor 2 pi); at d = 4: 10.8 against 8.4; the exponent in mu differs for d >= 4. Consequences: Lemma 3d_d needs the 2 beta-moment of rho_cov (2 beta < d-1, fine for d >= 4); the sentence "j* << rho_cov^(d-1)/mu has a bounded mean of order beta < 1" becomes "j* << rho_cov^2 mu^(-2/(d-1)) has a bounded mean of order beta < (d-1)/2". Replace both.

3. **Fine (section volume, parameter).** Ellipsoid semi-axes sqrt(2 delta/kappa_i), volume kappa_(d-1)(2 delta)^((d-1)/2) K_g^(-1/2); K_g(rK) = r^(-(d-1)) K_g(K), delta_j = (j+phi)/|v|, covolume |v|: count = kappa (2(j+phi))^((d-1)/2) mu_d, mu_d = r^((d-1)/2) |v|^(-(d+1)/2) K_g^(-1/2). Checked symbolically.

4. **Fine (direction sum).** sympy: mu(t(mu)) = mu and t^(d-1)|dt/dmu| = (2/(d+1)) r^(d(d-1)/(d+1)) K_g^(-d/(d+1)) mu^(-(3d+1)/(d+1)) exactly; K_g^(1-d/(d+1)) = K_g^(1/(d+1)). Numbers: 2I/pi^2 = 0.549672 = 4(I/2)/pi^2, 4I/pi = 3.453690; J/(2 zeta(3)) = 0.48995 (J = 1.1779); 2/(5 zeta(4)) = 36/pi^4 = 0.369575, 5 zeta(4)/2 = 2.70581.

5. **Fine (Lemma 1_d).** Facet normal rational and primitive (d affinely independent lattice points), unique per facet, hyperplane is the first non-empty one (a lattice point of rK beyond it would lie outside the hull): all correct, dimension-free.

6. **Fine with one caveat (Lemma 3d_d).** Second statement: #{v in y^perp, |v| < 2T} << T^(d-1)/|y| + T^(d-2) holds because y^perp cap Z^d has all minima >= 1 and their product is |y|. Sum over |y| <= l gives T^d X^(-(d-1)) + T^(d-2+d/(d-1)) X^(-d), second term smaller for d >= 2: correct. First statement: Minkowski product gives lambda_1...lambda_(d-2) << 1/X; the primitive hull Lambda of the first d-2 minima has det <= product of the unscaled minima << |v|^((d-2)/(d-1))/X; v in Lambda^perp of rank 2 and covolume det Lambda: correct. Schmidt (Duke 35, 1968): primitive rank-m sublattices of Z^d with det <= D number ~ c(d,m) D^d: correctly recalled, high confidence. Dyadic sum: T^2 Delta_max^(d-1) = T^d X^(-(d-1)), T Delta_max^d smaller: correct. Caveat: the count is of pairs (Lambda, v), an overcount; fine for an upper bound. Transference remark (rho_cov of the dual << 1/lambda_1) correct.

7. **Fine (tails).** Lattice simplex volume >= covolume/(d-1)!; surface area monotone under inclusion (Cauchy formula); directions |v| <= eta r^((d-1)/(d+1)) number << eta^d r^(d(d-1)/(d+1)). Correct.

8. **Fine, confidence as stated (EMSS).** Compositio 152 (2016) 667–692, ambient dimension n >= 3 (their n is our d); reduction identical to the 3-d manuscript's section 6. Medium-high. Not re-derived here.

9. **Fine (J_2).** P_edge <= 4/lambda = 4 mu^2, integrand 4 mu^(-1/3), a = 2 > 4/3. The general-d threshold rho_d: regular simplex volume coefficient d^(d/2)/((d-1)!(d-1)^((d-1)/2)) reproduces 3 sqrt 3/4 at d = 3; rho_3 = 0.6204 (area 1.2092), rho_4 = 0.6874 (volume 1.3603), rho_5 = 0.7314. Correct.

10. **Fine (normalisations), one stale cell.** 4 pi C_3 r^1.5: h50 exact run at r = 1090.48 gives f_2 = 227978 and 4 pi r^1.5 x 0.50380 = 227978 (ratio quoted there is f_2/Omega). d = 4: C_4(r) = f_3/(2 pi^2 r^2.4) = 0.574, 0.758, 0.582, 0.537 at r = 12, 18, 27, 40 (h71's near-integer radii), fitted exponent 2.286, as section 107 says. Stale cell: the d = 2 row still reads "I = 2.712520 +- 0.000010 computed (exact union of arcs, Gauss–Legendre)" next to J_2 = I/2 = 1.3562608488 +- 2e-10; replace by "I = 2.7125216978 +- 3e-10 (sections 112, 114: exact-in-s reduction, closed form for lambda >= 8)".

11. **Unclear (Theorem B_d proof for general K).** The SL(d-1)-invariance argument needs the direction cells Sigma small enough that K_g and the section ellipsoid are nearly constant on each; the note says "depending continuously on the direction" in Lemma 2_d but the cell refinement is not mentioned in the proof of C_d. Add: "cells Sigma on which A_v varies by o(1), then eta -> 0".

12. **Fine.** No other statement labelled proved found wanting; "routine assembly" hides nothing beyond item 1 and item 11.

Verdict: the all-d law stands as stated for Theorems B_d, C_d (already conditional on J_d < infinity, which is the same decay as item 1); Theorem A_d must be truncated or made conditional on the orbit-averaged small-mu decay; j* formula to correct; one stale constant cell.
