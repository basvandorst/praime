# Experiment G: c(q). Report (transcribed by the main session from the agent's hand-back; the agent could not write files)

Registration check (main session): PREDICTIONS.md written 19:14:22, first F3 prime data (kappa3_*.txt) 19:20:32.
c(3) = 2.896597974080721 and kappa_inf(3) = 1/2 are in PREDICTIONS.md lines 15-17.

## Verdicts
- G1 derived: for every odd q, kappa_inf(q) = 1/2, c(q) = 3/2 + 1/(q-1) + sigma(q), sigma(q) = sum_{N>=2} phi(N)/(q^(N-1) - 1).
  c(3) = 2.896597974081, c(5) = 2.106967, c(7) = 1.882691.
- G2 PASS: characteristic 2 gives kappa_inf = 4, c = 20 + 8 sigma(2) = 20 + 16 Sigma = 39.665424459070 exactly.
  Unified: c/kappa_inf = 3 + 2/(q-1) + 2 sigma(q) for q = 2 and every odd q.
- G3 PASS: n(kappa - 1/2) + c(3) = +0.151, -0.210, +0.064 at n = 14, 15, 16 against bars 10.7, 10.0, 9.4;
  within +-0.22 for every n >= 9.
  Main-session caveat: the registered bar was set from q = 2 magnitudes and is too loose to separate c(3) from 0
  (c = 0 would give -2.8, also inside 9.4). The meaningful number is the +-0.22 residual, about 7 percent of c(3).
- G4: c(q) = 3/2 + 2/q + 4/q^2 + ..., so Var/limit -> 1 - 3/n as q -> infinity. Same form as Keating-Rudnick's
  1 - (h+2)/n; a match of form, no matrix model derived.

## Derivation outline
- Only |P| = 2 blocks a pair, so every shift is admissible for q >= 3.
- Odd characteristic: sum_h A^2 = I(I-1) + 2 sum N3 + sum over parallelograms {0,h,k,h+k}; k = +-h are now
  three-term progressions.
- Four degenerate lines: edges h = 0, k = 0 (generating function S0^2 X(z) exactly, the Psi = kappa0 X factorization)
  and diagonals k = +-h (simple pole). D q^n = -S0^2 Br_n[X] - 2 Br_n[Psi_diag].
- Master identity from zeta of F_q[t]: S0^2 Y(1) = 1 and W(1) = S0, so the three-point term and the diagonal defect
  cancel at order 1/n. Remaining log-derivative -sigma(q) via Mobius/totient.

## Checks without prime data
- Exact four-point sum at q = 3, n = 3..11, from the definition: gap to the formula 2.65, 1.34, 0.65, 0.31, 0.14,
  0.060, 0.026 (factor 0.45 per degree).
- q = 2 formula reproduces ronde4's exact D q^n; closed forms match prime-degree sums to 1e-15.

## Measurement
- Radix-3 number-theoretic transform, every A(h) exactly, n = 6..16 (n = 17 exceeds the 500 MB cap).
- Validation: sum A = I(I-1) exactly at every n, A(h) = A(-h), A(h) identical to ronde4 f3twin.c,
  sum E/base = 1.4997 against 1.5.
- kappa_F3 = 0.2711, 0.2760, 0.3039, 0.2929, 0.3229 at n = 12..16.
- Unregistered extra fields: n(kappa - 1/2) + c(q) = +0.020 (q = 5, n = 11), +0.048 (q = 7, n = 9).

## 1/n^2 at q = 3
Divisor part -3.73; Keating-Rudnick cross term about -10 (even n), -5 (odd n); four-point excess b4/q^n with
b4 = 11.1-11.8 at even n (12.2 at q = 2); total measured about +1.

## Contradicts ronde4
Sections 5 and 7 (C5) superseded: sampled kappa_F3 ~ 0.63 and a guessed limit 0.67 are wrong; full-family
kappa_F3(16) = 0.323, limit 1/2. In both characteristics the unordered-pair count at a given difference has variance
half its mean; the F2/F3 ratio is one factor 2 (double counting in characteristic 2), not its square.
Sections 9-13 not contradicted. Note: a fixed-h ordering of the sum misses an O(n) term (about 57 of 1006 at n = 27);
only the two-dimensional ordering is correct.

Files: PREDICTIONS.md, kappa3d.c, q4exact3.c, kappaq.c, ps.py, pred.py, constants.py, analyse.py, decompose.py,
analyseq.py, chk2.py, kappa3_*.txt, kappa5_*.txt, kappa7_*.txt.
