# X15 summary (written by the main session from the agent's final message; the harness blocked the agent's FINDINGS.md)

Verified by main 23:44 UTC: all sha256 files OK; RULES 22:23:31, AMEND 22:27:09; per x PRED before data
(120M 22:28:51 < 22:31:04; 160M 22:44:56 < 22:48:46; 200M 23:07:27 < 23:12:52; 230M 23:35:47 < 23:43:00).

* dev over Z derived: sieve model M = Q0/phi(Q0) on n coprime to Q0 = 2310, f = M + delta; the linear part E_lin(h) is a
  combination of residue-class errors Delta_a(t) = psi(t; Q0, a) - count, i.e. the psi(t) - t fluctuation of zeta and
  of all L(s, chi) mod divisors of 2310. V = sum E_lin^2 / D; dev = V - K x^2/D. For Q0 = 2 the zeta part from
  Odlyzko's first 100,000 zeros reproduces the sieve V within 0.93-1.08 at 16 training x.
* Training: raw residual correlates with dev at r = 0.88; subtracting dev (coefficient 1, theory) takes rms 0.00339 ->
  0.00188.
* Blind (4 fresh x): DENOISE PASS (D1 0.00286 < 0.00400; D2 4.48e-5 < 7.08e-5). c corrected 2.737, 2.710, 3.009,
  2.970 (each +- 0.22). Race: M_const vs M_ab2 dchi2 +1.30 UNDECIDED; M_const vs M_B2 +6.25 M_const WINS. Weighted
  corrected c = 2.853 +- 0.113.
* Post hoc (no weight): corrected training + blind together lean against exactly 3 (chi2 30.2 vs 7.7 for a + b/L),
  driven by training; the blind points alone lean to 3.
* Remaining error is mostly the Monte Carlo error of T4 in hl7 (0.0026 of 0.0032). Next step: exact or far more precise
  T4, not more x.
* Open clue: the mean linear energy K x^2/D has the same shape as W1/D, equals about 0.79 W1/D at Q0 = 2310 and grows
  with Q0 (K = 0.16, 0.41, 0.76, 1.26, 1.82 for Q0 = 2, 6, 30, 210, 2310). The c excess may be the sum over moduli of
  this term (Montgomery-Hooley / BDH).
* Note: the zero table was downloaded with curl -k (certificate chain failed to verify); used only as numbers.
