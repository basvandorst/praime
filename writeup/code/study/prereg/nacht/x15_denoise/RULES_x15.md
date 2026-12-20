# X15 rules: remove the zero noise from kappa with the exact linear (major-arc) part, then race c = 3 vs a + b/log x

Registered 2026-12-17 (UTC time in RULES_x15.sha256 mtime / FINDINGS.md). Nothing below may be edited after registration.

## Status at registration

* Fresh x of this round: 120000000, 160000000, 200000000, 230000000. NO prime data of any kind (energy5, lin, psi, any
  sieve) has been computed at these x. Their theory runs (hl7 x 2048 seed, seeds 501..504, no prime data) are running
  now; hl/hl120000000.txt does not exist yet.
* Training = the 20 known x (2^16..2^25, 1e7, 2e7, 3e7 from X1; 2^26, 1e8, 2^27, 2^28 from X5; 3.4e8, 4.3e8, 2^29 from
  X14), their energy5 outputs and hl theory files, unchanged.
* Engines: hl7.c, energy5.c byte copies of X14 (sha256 below), recompiled with gcc -O2. Gates: energy5 at 4194304 gives
  kappa 0.262459914 (gate/e22.txt); hl7 at 2^20 seed 120 equals the X14 gate file in every field except d4_corr in the
  13th significant digit (compiler rounding).

## The noise term (what "dev" is over Z)

Model of f = Lambda on odd n: M(n) = Q0/phi(Q0) on n coprime to Q0 = 2310 = 2*3*5*7*11, else 0. Write f = M + delta.
Then exactly, for every even h,

    R(h) = sum M(n)M(n+h) + sum delta(n) M(n+h) + sum M(n) delta(n+h) + sum delta(n) delta(n+h).

The two middle terms are the linear (major-arc) part. Because M depends only on n mod Q0 they reduce to the residue-class
prime sums: with Delta_a(t) = sum_{n <= t, n = a mod Q0} f(n) - (Q0/phi(Q0)) #{n <= t, n = a mod Q0} (a coprime to Q0),

    E_lin(h) = (Q0/phi(Q0)) sum_a [ 1{(a+h,Q0)=1} Delta_a(x-h) + 1{(a-h,Q0)=1} (Delta_a(x) - Delta_a(h)) ].

By the explicit formula Delta_a(t) = -(1/phi(Q0)) sum_{chi mod Q0} conj(chi(a)) sum_rho t^rho/rho + small: E_lin is the
psi(t) - t fluctuation of zeta (q = 1, 2) and of every L(s, chi) with chi mod a divisor of 2310. It is the Z analog of
E_lin / dev in the F_2[t] work (W4b): the cross product of the main term at a/q with the fluctuation dW at a/q.
Under GRH with independent zero phases E[sum_h E_lin^2] = K x^2 (scale invariant), so its MEAN is a smooth term
proportional to x^2/D (the same shape as W1/D) and only its FLUCTUATION is noise:

    dev(x) = V(x) - K x^2/D,   V = sum_{even h < x} E_lin(h)^2 / D.

lin.c computes V from the prime data (one sieve; Delta_a on a grid of G = 1024 cells, exact average over the residues
of h mod Q0 per cell; changing G from 256 to 16384 moves V by < 0.1 percent at 2^22).

## Training evidence (known x only)

* V/(x^2/D) for x >= 2^20 (16 points): mean K = 1.8246993 (sd 0.443): the fluctuation is O(1) of the mean, as expected.
* Residual of kappa about the FROZEN X5 model M_ab (a = 1.3203, b = 25.1363), x >= 2^20: rms 0.00339 raw, 0.00188 after
  subtracting dev with coefficient 1 (theory value; free fit of the coefficient gives 1.05). Smaller Q0 removes less
  (Q0 = 2: 0.0032, 6: 0.0025, 30: 0.0022, 210: 0.0018 with fitted coefficients 1.1-1.3).
* Corrected training values (mkpred15.py constants): c_corr falls from 3.16 (2^20) to 2.43 (2^29); chi2 on corrected
  training (n = 16, sigma below): M_const 27.0, M_ab2 4.0, M_B2 9.6, M_c02 13.9. This is training, not a verdict.

## Frozen correction (applies to every x, training and fresh)

    kappa_c = kappa - lam (V - K x^2/D),   Q0 = 2310, G = 1024, lam = 1 (theory, not fitted), K = 1.8246993251660262

(V and x^2/D both with the exact data diagonal D from energy5.) K is the mean over training x >= 2^20 of V D/x^2 (fit on V
alone, never on kappa).

## Models (constants from mkpred15.py on corrected training x >= 2^20, WLS with sigma_i^2 = sig_dev2^2 + se_i^2 + (6.5/sqrt x)^2)

* M_const: c = 3
* M_ab2: c = a2 + b2/log x, a2 = 1.2085420693742845, b2 = 27.694758897343146
* M_B2: c = B2/log x, B2 = 48.303310830749524
* M_c02: c = 2.81683716561643 (secondary)
* M_ab_x5: the frozen X5 constants (a = 1.3203, b = 25.1363), used for the raw comparison and D2.
* sig_dev2 = 0.001776010289256257 (rms of corrected training about M_ab2, 0.001661, times sqrt(16/14)). It still
  contains the training MC error (not subtracted: conservative).

Per fresh x (PRED_x.json, written by mkpred15.py x from hl/hl{x}.txt only, then sha256 + chmod a-w, BEFORE any prime data
at that x): T3, T4, W1 normalized by the smooth diagonal D_th as in X5/X14, and

    sigma^2 = sig_dev2^2 + sigma_MC^2 + (|Z - 1| 5e-4)^2 + (6.5/sqrt x)^2       (corrected kappa)
    sigma_raw^2 = 0.0045^2 + sigma_MC^2 + (|Z - 1| 5e-4)^2 + (6.5/sqrt x)^2     (raw kappa, X14 convention)

## Procedure

1. Register this file (sha256 in RULES_x15.sha256, chmod a-w).
2. For each fresh x when its hl file exists: mkpred15.py x -> PRED_x.json, sha256 -> PRED_x.sha256, chmod a-w.
3. Only after all four PRED files are registered: energy5 x data/e{x} 22 and lin x 2310 1024 > data/l{x}_2310.txt
   (one heavy process at a time).
4. verdict15.py (frozen, sha256 below) prints the verdicts into verdicts.txt.

## Decision rules (n = 4 fresh x)

Gate: sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-12 relative at every fresh x.

A. Denoising (is the correction real?)
* D1: the rms of the corrected blind residuals kappa_c - pred about the better of M_const and M_ab2 is < 0.00400
  (expected about 0.0027 if the correction works; the raw residual floor is about 0.005).
* D2: sum (kappa_c - pred_M_ab2)^2 < sum (kappa - pred_M_ab_x5)^2 (the corrected pipeline predicts the fresh data
  better than the uncorrected X5 pipeline).
* Correction PASSES if D1 and D2 hold; otherwise it FAILS (and the race below is then reported but marked as resting on
  a failed correction).

B. Race on corrected kappa (primary): chi2_m = sum ((kappa_c - pred_m)/sigma)^2. A model is REJECTED if chi2_m > 13.28
  (99 percent, n = 4). M_const vs M_ab2 (main question) and M_const vs M_B2: the lower chi2 WINS if the difference is
  >= 4, otherwise UNDECIDED.

C. Secondary (no verdict weight): raw race (kappa, sigma_raw, M_const vs M_ab_x5) as X14; weighted corrected c;
  per-x dev and its correlation with the raw residual.

Expected separation (stated now, from approximate W1/D 0.0138-0.0148 and sigma about 0.0026-0.0028 at these x):
M_const - M_ab2 differs by 0.30-0.35 in c, about 0.0045-0.0049 in kappa, about 1.7-1.8 sigma per x, about 3.5 sigma
over the four x (expected dchi2 about 12 if one of the two is true). M_const vs M_B2: larger.

## Hashes of the frozen code

a97c87b25b1b8631e741afeede93b2810cbc3ad838b3e4a3a733cb4c4877c810  hl7.c
c2a1ccd2358d93f744c86e9604e9e93c09de4fbcd39b3f520af963dcf7364ad4  energy5.c
de3dba9cf777cc529bc33845ddc05218c14e3be543e66761808ef4288d3c987b  lin.c
95a3559b4243e692fd5ea73baa3f896e5ed1839d0ec699413dabbbf4219b66ef  tab15.py
2de882189da09f65025570e046b1052c235daa02c616f68c15cdf3a606291c75  mkpred15.py
b8a6f394dbe1043d265393c30e13cda3ce97ab91c07b47781e24d4e25bb222fe  verdict15.py
