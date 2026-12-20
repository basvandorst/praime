# Experiment K: F(n) from the L-function zeros (2026-12-16)

Registration: PREDICTIONS.md (20:02:35 UTC, sha256 in PREDICTIONS.sha256) before any zero was computed;
PREDICTED_28.md (20:16:42) frozen before kappa_sr(28) was measured.

## Verdicts

| rule | verdict | numbers |
|---|---|---|
| K1 identity | PASS | V_zero(d,n) = measured V(d) for all 229 moduli of degree <= 9, n = 14..27: worst relative 4.4e-13 (3206 cases) |
| K1 Weil | PASS for |rho| = sqrt 2; strict FAIL for 192 unit-circle zeros | 42,072,288 nontrivial zeros at sqrt 2 to 3.7e-10. 192 of 5,775,960 unit-circle zeros off by up to 1.5e-6: high-multiplicity roots, a root-finder limit (psi is computed from the coefficients, not the roots). First run had double-precision coefficients and 382 misses up to 7.7e-8; switched to long double |
| K2 retrodiction | PASS | max |kappa_pred - kappa_sr| = 0.0032 over n = 14..27 (exact at 14, 15) |
| K3 out of sample | PASS | n = 28: predicted 1.95840, measured 1.95735 (h_kr engine, I(I-1) sum rule exact), difference 0.0011 |
| K4 long run | PASS | n = 28..120: mean 2.0038, rms 0.243 (last 40: mean 1.995, rms 0.238), range 1.211 (n = 36) to 2.556 |

| n | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 27 | 28 |
|---|---|---|---|---|---|---|---|---|---|
| kappa_sr measured | 1.98786 | 1.97702 | 1.99316 | 2.04418 | 2.05368 | 1.78827 | 2.20543 | 1.68649 | 1.95735 |
| kappa_pred (zeros) | 1.98786 | 1.97641 | 1.99338 | 2.04259 | 2.05390 | 1.79068 | 2.20764 | 1.68331 | 1.95840 |

## What the zeros say

* kappa_sr(n) = c(n) sum_d w_d [V(d) - V_HL(d)] exactly, and V(d) is fixed by the zeros of the L(u, chi) mod d;
  the moduli of degree <= 12 (1819 moduli, 48 million zeros, all from polynomials of degree <= 11) give
  kappa_sr to 0.003 at every measured n.
* The mean 2.004: the moduli 1, t^2+t+1 and the two cubics (at most one zero each) give a constant 1.937;
  the diagonal of the zeros of degrees 4..12 adds 0.067. So the "2" is 1.937 + 0.067, and the registered
  diagonal value 1.953 of h_kr is not the long-run mean.
* The fluctuation F is a finite sum of terms (alpha_j conj alpha_k)^n: almost periodic, no limit. Its rms
  is 0.24 over n = 28..120; the window n = 14..27 (rms 0.14) was a quiet stretch.
* Half of var F (share of summed per-modulus variances) comes from two moduli, (t^2+t+1)(t^3+t+1) and
  (t^2+t+1)(t^3+t^2+1), Phi = 21: 12 primitive characters with 3 zeros each. The three quartic primes
  (2 zeros per character) add 21 percent; the top 15 moduli carry 89 percent. Per degree, rms in kappa
  units: deg 4: 0.107, 5: 0.164, 6: 0.086, 7: 0.069, 8: 0.040, 9: 0.022, 10: 0.014, 11: 0.008, 12: 0.005.
* Example zero angles theta/pi (rho = sqrt 2 e^(i theta)), modulus 49 = t^5+t^4+1: chi 4: -0.8012, -0.3499,
  0.5756; chi 5: -0.9267, 0.3021, 0.7158. Modulus t^4+t+1: chi 2: -0.3902, 0.8098.

## Caveats

* Over F_q[t] the explicit formula is an identity, so K1 and K2 were close to guaranteed once the code was
  right; the content is that degrees above 12 are negligible (tail <= 0.004), that n = 28 came out of
  low-degree data alone, and the long-run picture.
* For n > 28 the tail above degree 12 is not measured; its per-degree rms halves roughly every degree, so it
  should stay below about 0.01.

## Files

kz.c (zero engine), kpred.py (prime-free HL baseline and assembly), k1.py (gate), v9.txt, v12.txt,
v12_120.txt (V_zero per modulus), pred_14_27.txt, pred_14_120.txt (kappa_pred and per-degree split),
krs_28.txt (measurement), permod.txt (leading moduli), roots_49.txt, roots_19.txt.
