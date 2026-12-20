# X16: a derived value of c, registered before any prime data at the new x (2026-12-17)

## Status at registration

* No prime data exists at 300000000, 380000000, 480000000 (none computed by anyone; X15's x are not touched).
* Theory side used here: hl7 files of X5/X14 (2^20 .. 5.37e8) plus my own hl7 run at 3e8 (seed 1601, theory only).
  The hl7 queue for 3.8e8 was stopped; theory values at all three new x come from one smooth weighted fit
  (degree 3 in 1/log x) of T3, T4, W1 (normalized by the smooth diagonal D_th) over the 17 hl files.
  Fit check before registration: T4 chi2 5.81 on 16 points / 12 dof (se of hl7 are, if anything, conservative);
  T3 and W1/D_th reproduce to 3e-7 and 2e-8.
* Gate done: energy5.c (byte copy of X5/X14) recompiled; energy5 at x = 4194304 gives kappa 0.262459914.
* Definitions unchanged (PREDICTIONS_x5.md): kappa = sum_h E(h)^2 / D, model kappa = 1 + T3 + T4 + c W1/D.

## The derivation (details in THEORY.md)

1. Pair sum rule (exact): sum_{h even} R(h) = (psi_odd(x)^2 - sum_odd Lambda^2)/2. Montgomery-Soundararajan:
   sum_h S(h)(x - h) = x^2/2 - (1/2) x log x + (1/2)(1 - gamma - log 2 pi) x + O(x^{1/2+eps})
   (checked: hl7's exact sumSW agrees to 1e-13 relative at all 20 known x). The -(1/2) x log x + x/2 matches the
   diagonal (x log x - x)/2; the 1-point offsets of psi_odd (-log 2 pi, -log x from the dropped powers of 2, the
   zero sum) act as density modulations. What is left is a bulk pair excess
       sum_h E(h) - x (psi_odd(x) - x) = b x,  b = (gamma + log 2 pi)/2 = 1.207546
   (checked on all 20 known x: sumE/x - (psi_odd - x) = 1.21 .. 1.32, the rest being Delta^2/(2x)).
2. Finite-population reading: the singular series misses a point mass A0 = -b of pair density at small
   separations; the true correlations return it uniformly, as a relative excess eps = 2b/x on every pair.
   Marginal consistency (summing a k-point function over the position of its k-th point must give the
   (k-1)-point function times psi minus coincidences) forces eps_k - eps_{k-1} = (k-1) eps, so
   eps_k = C(k,2) eps: pairwise additivity (the F_2[t] C1 result 12/q^n = 6 x 2/q^n is the same statement).
   1-point modulations (boundary -log 2 pi, the -log t of the odd restriction) give no excess: they cancel
   exactly between the four-point term and the cross term.
3. Variance excess: E[sum E^2] - Z = (eps_4 - 2 eps_2) sum S^2 w^2 = 4 eps sum S^2 w^2, so
       c_bulk = 2 eps sumS2W2/sumS2W = (8/3) b = (4/3)(gamma + log 2 pi) = 3.2201
   (tent geometry: sumS2W2/(x sumS2W) = 2/3 to 5 digits at every x >= 2^20).
4. Zeta zeros: E(h) contains S(h)[Delta(x) + Delta(x-h) - Delta(h)] (Delta = zero sum of psi); its mean square
   adds c_zeta = 2 sum_rho 1/|rho|^2 = 2(2 + gamma - log 4 pi) = 0.0924 (cross terms vanish to < 1e-4).
   Not in the HL four-point series.
       c_th = (4/3)(gamma + log 2 pi) + 2(2 + gamma - log 4 pi) = 3.3125, constant in x.
   No constant fitted. Rigorous: the sum rule identity, the MS constant (a theorem), the algebra of steps 3-4.
   Heuristic: uniform relative return of the missing mass and pairwise additivity (step 2), random-phase zeros.

## Checks on known data (all done before this file; nothing here is blind)

* Total c at the 20 known x: chi2 (sigma convention of X5) M_th 43.72, M_bulk 31.74, M_const 15.82,
  M_emp 19.45, M_ab 7.38 (n = 20). On the 7 largest x: M_th 21.06, M_bulk 15.84, M_const 7.15, M_emp 3.68,
  M_ab 4.20. Weighted c over the 7 largest: 2.748 +- 0.135, i.e. M_th is 4.2 sigma high on known data.
  So the derived amplitude is already in tension with the known totals; registered anyway because it is the
  derivation, with no tuning.
* h-profile (X1 exact per-bin theory at 2^12 .. 2^18, old hl4 engine): the per-bin residual is proportional to
  S^2 w^2 (the relative form of step 2), not to S^2 w (one unit per tuple): rms of the one-shape fit 0.013 vs
  0.029 at 2^18, low-h/high-h residual ratio 4.6 .. 5.7 (relative form 7.0, per-tuple form 3.0). Fitted
  relative coefficient 9.65 .. 10.05 at 2^15 .. 2^18 against the derived 8b = 9.660. Shape and coefficient
  support the mechanism at small x; the large-x totals sit about 15 percent lower.

## Models for the blind round (c per model; kappa_m = M0 + c_m W1/D_th)

* M_th (PRIMARY, derived): c = 2 eps sumS2W2/sumS2W + c_zeta with eps = b x / sumSW_MS, = 3.3125.
* M_bulk (derived, zeros left out): 3.2201.
* M_const: 3. M_emp: 2.748 (weighted mean of the 7 largest known x: a fitted reference, not a theory).
* M_ab: X5 frozen a + b/log x (a = 1.3203388914270233, b = 25.13633931694903).
* sigma per x: sigma^2 = 0.0045^2 + sigma_fit^2 + (|kappa_th - 1| 5e-4)^2 + (6.5/sqrt x)^2.
  Numbers per x are in PRED16.json (written by mkpred16.py, hashed into PRED16.sha256).

## Expected separation (stated before computing)

W1/D_th about 0.0131 and sigma about 0.0047 at each new x.
* M_th vs M_emp: 0.0074 per x = 1.6 sigma, about 2.7 sigma over three x (expected dchi2 about 7).
* M_th vs M_const: 0.0041 per x = 0.9 sigma, about 1.5 sigma total: UNDECIDED is the likely outcome.
* M_th vs M_bulk: 0.26 sigma per x: not separable; reported only.
The fit error sigma_fit is common to the three x (correlated), which makes the separations slightly smaller.

## Decision rules (new x only, n = 3)

* chi2_m = sum ((kappa - kappa_m)/sigma)^2. A model is REJECTED if chi2_m > 11.34 (99 percent, 3 dof).
* PRIMARY verdict: M_th PASSES if it is not rejected and M_emp does not beat it by dchi2 >= 4. M_th FAILS if it
  is rejected or M_emp beats it by dchi2 >= 4. Race M_th vs M_const reported with the same dchi2 >= 4 rule.
* Summary: weighted c over the three x against 3.3125.
* Joint (23 x, no verdict weight since 20 were known and shaped M_emp): chi2 per model.
* Gate before any verdict: at every new x sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-12 relative.
* Secondary, no verdict weight: Delta(x)^2/x at each new x and whether the residual moves with it (slope 1
  expected from step 4).
