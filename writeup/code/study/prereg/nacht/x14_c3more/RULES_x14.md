# X14: does the per-tuple excess c stay at 3 or decay? Second blind round (rules registered before any new data)

## Status at registration

* Prime data exists for x <= 2^25, x = 1e7, 2e7, 3e7 (X1) and x = 2^26, 1e8, 2^27, 2^28 (X5). No prime data at any x of
  this round has been computed. Theory files (hl/) for the new x do not exist yet either.
* Definitions, engines and error budget are those of X5 unchanged (PREDICTIONS_x5.md). energy5.c and hl7.c are byte
  copies of the X5 sources, recompiled. Gates done before this file: hl7 at 2^20 equals the X5 theory file on
  n3x2_hl, sumS2W, d4_est, d4_se; energy5 at 2^22 gives kappa 0.262459914, the X5 gate value.
* A float-table variant of hl7 was tried for memory and rejected before this file: at 2^26 it moved T4 by -7.4e-4
  (0.27 se) against the double engine, growing with x. Only the double engine is used.

## New x (fixed now)

340000000, 430000000, 536870912. Limited by the double tables of hl7 (2.13 bytes per unit of x); the theory runs use
an address-space limit of 1.3 GB, one at a time.

## Models (constants frozen from the X5 training, recomputed here by mkpred14.py constants)

* M_const: c = 3
* M_B: c = B/log x, B = 44.797728400060194
* M_ab: c = a + b/log x, a = 1.3203388914270233, b = 25.13633931694903
* M_c0: c = c0 = 2.98296738493467
* sigma per x as X5: sigma^2 = 0.0045^2 + sigma_MC^2 + (|Z-1| 5e-4)^2 + (6.5/sqrt x)^2

## Procedure per x

1. hl7 x 2048 seed (seeds 411, 412, 413 in the order above) writes hl/hl{x}.txt (theory only, no prime data).
2. mkpred14.py x writes PRED_{x}.json (model kappas, sigma, timestamp); its sha256 goes into PRED_{x}.sha256.
3. Only then energy5 x data/e{x} 22 computes the prime data.

## Decision rules

Primary (new x only, n = 3):
* chi2_m = sum ((kappa - pred_m)/sigma)^2. A model is REJECTED if chi2_m > 11.34 (99 percent, n = 3).
* Race M_const vs M_B and M_const vs M_ab: the lower chi2 WINS if the difference is >= 4; otherwise UNDECIDED.

Joint (secondary, n = 7: the 3 new x plus the 4 X5 blind points with their X5 registered predictions and sigma; the
X5 part is already known, chi2 there M_const 4.61, M_B 3.57, M_ab 0.98, M_c0 4.25):
* REJECTED above 18.48 (99 percent, n = 7); same race rule with difference >= 4.

Expected separation of the primary race, stated before computing (per-x separation about 1 sigma for M_const vs M_ab
at these x): about 1.7 sigma for M_const vs M_ab, so UNDECIDED is the likely primary outcome even if one model is true;
the joint test has about 2.6 sigma.

Gates before any verdict: at every new x sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-12 relative.
