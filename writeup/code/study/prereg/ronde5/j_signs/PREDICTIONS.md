# Experiment J: predictions (registered 2026-12-16 19:25 UTC)

Written before any correlation of the errors E(h) was computed. Up to this point only prime-free quantities
were computed (singular series S, S3, S4 and their sums over boxes, which use irreducibles of degree < n
only) plus a retro-check against ronde4's already published sum_h A^2 (INGREDIENTS.txt). The measurement
engine jmeasure.c is written but has not been run. This file is never edited; corrections go below, dated.

Notation: N = 2^n, I = I(n), base = I^2/N, E(h) = A(h) - base S(h) on admissible h (t(t+1) | h, h != 0),
E = 0 elsewhere. For a family F of pairs (h, h'):
C_F = sum_{h in F} E(h) E(h'),   corr_F = C_F / sqrt(sum E(h)^2 sum E(h')^2),   rho_F = C_F / (base nh).

## Families (pairs.txt)

| name | pairing h -> h' | note |
|---|---|---|
| a:6, a:10, a:20 | h + k, k = t^2+t, t^3+t, t^4+t^2 | S(k) = S0 |
| a:18 | h + k, k = t(t+1)(t^2+t+1) | S(k) = 1.5 S0 |
| a:58 | h + k, k = t(t+1)(t^3+t+1) | S(k) = (7/6) S0 |
| a:106 | h + k, k = t(t+1)(t^4+t+1) | S(k) = (15/14) S0 |
| m:7 | h P, P = t^2+t+1 | deg h < n-2 |
| m:11, m:13 | h P, P = t^3+t+1, t^3+t^2+1 | deg h < n-3 |
| r:18:7 / s:18:7 | h + 18, h restricted to t^2+t+1 | h (and h + k) / not | shared factor (c) |
| r:58:11 / s:58:11 | h + 58, h restricted to t^3+t+1 | h / not | shared factor (c) |

## J1. Derivation

**Exact decomposition.** A(h)A(h') = sum_j #{f : f, f+h, f+j, f+j+h' irreducible}. The j with a repeated point
are j in {0, h, h', h+h'}; they give 2 N3({0,h,h'}) + 2 N3({0,h,h+h'}). For additive pairs h' = h + k this is
exact in closed form: sum_h A(h)A(h+k) = R4*(k) + 4 A(k)(I-2), where R4*(k) is the number of ordered
quadruples of distinct irreducibles of degree n with p1+p2+p3+p4 = k. Then

    C_F = [R4* + deg] - base X + base^2 Y,   X = sum_F (A(h)S(h') + A(h')S(h)),   Y = sum_F S(h)S(h').

**Four-point HL.** R4*_HL = (I^4/N^3) Q, Q = sum_{h in F} sum_{j nondegenerate} S4({0, h, j, j+h'}), with the
local factor (1 - nu_P/|P|)/(1 - 1/|P|)^4 and nu_P the number of residues of the four points mod P (general
4-tuples, nu in {1,2,3,4}). The engine hlpred.c computes Q by brute force; it reproduces ronde4's Q4(n) to all
printed digits for k = 0 (n = 8, 10, 12) and its S4 and S3 agree with an independent residue count to 1e-13.

**Local averaging identity.** For any h, h', E_j[L_P(nu(0,h,j,j+h'))] = L2_P(h) L2_P(h') exactly (the expected
overlap of {0,h} and {j, j+h'} mod P is nu1 nu2/|P|). So Q = N Y + N Dbar, and Dbar is a pure truncation term.

**Leading order: the 1/n term vanishes for every pairing.** The truncation is dominated by the four degenerate
j-families. For each, the divisor generating function has a simple pole at z = 1 whose residue is
S3 of the collapsed triple, so per h: q_h - N S(h)S(h') = -2n [S3(0,h,h') + S3(0,h,h+h')] + O(1). The
degenerate HL term is +2 (I^3/N^2)[S3 + S3]. Their ratio is n I/N -> 1, so they cancel at order 1/n, pointwise
in h, for additive, multiplicative and restricted pairings alike. (For the variance the collapse is of two
points, a double pole, and the cancellation is only partial: that is the 8 -> 4 of ronde4.) Confirmed
numerically: Dbar + n * 2 D3/N is constant to +-0.2 from n = 12 to 16 in every family (D3 = sum_F [S3 + S3]).
So **corr_F = O(1/n^2)** under the four-point series: no 1/n correlation for any pairing.

**At 1/n^2 three pieces of equal size meet.**
1. The constant of the four-point truncation: rho_P1 n^2 = -120 to -240 depending on the family (table).
2. The cross term X. Its average over shifts is fixed by the exact sum rule; with the mean of E(h)
   proportional to S(h) (consistent with ronde4's j = 0 and j = 1 sum rules) it is X = 2 base Y + 2 mu Y,
   mu = sum E / sum S, which is prime-free because sum_h A = I(I-1) exactly: about -60/n^2 in rho.
3. **A four-point sum rule (new).** Summing the four-point HL main term over all configurations (all k) and
   comparing with the exact count I(I-1)(I-2)(I-3) of ordered distinct quadruples: with
   T4 = sum over distinct (x1,x2,x3) of S4({0,x1,x2,x3}) = N^3 - 6 N^2 (n + c(n)) + ..., the brute-force values
   are c(n) = 1.237, 1.544, 1.713, 1.839, 1.905 at n = 8..12, i.e. c -> 2 = q/(q-1), the same constant as the
   two-point sum rule of ronde4 section 6. Hence the HL main term undercounts on average by the relative amount

       b(n) = (6/N)(n + 2 - N/I(n)),     b N -> 12.

   Retro-check on ronde4's F3 (k = 0 only, R4*(0) = sum A^2 - 2I(I-1)): measured relative excess times N =
   7.35, 12.03, 6.98, 13.43, 11.72 at n = 8..16 against b N = 8.80, 9.94, 10.64, 11.33, 11.62; ronde4 reported
   12.4, 12.5, 12.0 at n = 18, 20, 22 against b N = 11.77, 11.88, 11.94. **The F3 failure is this sum rule.**
   For k != 0 it shifts rho by + b R4*_HL/(base nh), about +190/n^2.

These three pieces nearly cancel; what is left is of order 1 to 10 over n^2.

## Registered predictions

All predictions use exact prime-free numbers where available at registration (Dbar exact for n <= 16) and
for n >= 17 the extrapolation Dbar(n) = d_F - n * 2 D3_F(n)/N with d_F the mean of Dbar(m) + m * 2 D3(m)/2^m
over the last four exact m, and sigma_D = max(0.15, 2 * sd of those four). Y, D3, b are exact at every n.
Tables: predictions_table.txt (rho n^2 for every family and n = 16..24), p3_corr_table.txt.

**R1 (the registered J3 prediction, literal four-point HL).**
corr_R1 = [R4*_HL + deg - base X_meas + base^2 Y] / sqrt(sum E^2 sum E'^2), deg = 4 A(k)(I-2) measured exactly
for the unrestricted additive families, deg = 2 (I^3/N^2) D3 (HL3) for the others. Only the four-point count is
predicted; every two-point quantity is the measured one.

**R2 (sum-rule corrected four-point HL).** Same with R4*_HL replaced by (1 + b(n)) R4*_HL.

**P3 (fully prime-free).** rho_P3 = [base^2 Dbar + deg_HL + b base^2 (Y + Dbar) - 2 base mu Y]/(base nh).
Values of rho_P3 n^2 at n = 24: a:6 -4.4, a:10 -4.5, a:20 -4.4, a:18 -9.6, a:58 +1.1, a:106 +1.9, m:7 -7.1,
m:11 = m:13 -1.9, r:18:7 -9.0, s:18:7 -9.8, r:58:11 -3.0, s:58:11 +1.7. Indicative correlations
(rho/kappa with kappa = 4 - 39.665/n + 105/n^2): at n = 24 between -0.0067 (a:18, s:18:7) and +0.0013 (a:106);
at n = 20 between -0.0105 and +0.0020 (full table in p3_corr_table.txt). Sign predictions at n >= 20:
negative for a:6, a:10, a:20, a:18, m:7, m:11, m:13, r:18:7, s:18:7, r:58:11; positive for a:58, a:106, s:58:11.

**Standard errors.** SE_perm = sd of corr_F over R permutations of E within singular-series classes
(S rounded to 0.01; R = 200 for n <= 21, 100 for n = 22..24); expected about 1/sqrt(nh): 0.0078 (additive,
n = 16) down to 0.00049 (additive, n = 24), twice that for m:7 and r:18:7, 2.8 times for m:11, m:13, r:58:11.
SE_tot = sqrt(SE_perm^2 + sigma_th^2), sigma_th = base^2 sigma_D (1+b)/sqrt(sum E^2 sum E'^2) (zero where Dbar is
exact).

**Rules.** For each of R1, R2, P3 separately: PASS iff |corr_meas - corr_pred| <= 3 SE_tot for all 13 families at
every measured n from 16 to 24 (117 comparisons; with exact predictions and Gaussian noise about 0.3 exceedances
are expected, so even a correct prediction passes with probability about 0.73). The J3 verdict is the R1 one.

**My side predictions (also registered).**
- S1: R1 FAILS, and the residual corr_meas - corr_R1 is positive in every family, equal to the b-term
  (+0.13 to +0.23 at n = 24, +0.21 to +0.37 at n = 20, table in p3_corr_table.txt) to within 30 percent at every
  n >= 20.
- S2: R2 is close: |corr_meas - corr_R2| < 0.25 * (b-term) for every family at n >= 20. Whether it passes the
  3-sigma rule I do not predict (it needs the per-configuration HL4 bias to be uniform to better than 1 percent).
- S3 (signs): the permutation test rejects "only the sign is free": at n = 24 at least one family has
  |corr_meas - null mean| > 3 SE_perm, and the families predicted most negative (a:18, s:18:7, r:18:7, m:7)
  are negative.
- S4: the leading 1/n correlation is zero: |corr_F| n stays below 0.25 for every family at n >= 20 (the
  degenerate term alone would give 4 S(k)/(n kappa), about 0.6 to 0.9 times 1/n ... i.e. corr ~ 0.2 at n = 20).

## Walsh spectrum (exploratory, no pass rule)

The spectrum |E^(a)|^2 is the transform of all the C(k) at once. Under free signs it is flat in expectation
(heteroscedastic noise with Var ~ S still has a flat spectrum). Under the four-point series every C(k) is
O(1/n^2) with k-dependent sign, so the spectrum should be flat to O(1/n^2) but not exactly; whether the Bragg
frequencies of S show an excess or a deficit I do not predict. Measured: CV of the power spectrum, mean power on
the 1 percent of frequencies with the largest |S^(a)|^2 relative to the mean, and the correlation of the power
with S^(a) and with |S^(a)|^2, each against the permutation null; the same for sign(E). Expectation stated:
E non-flat at Bragg frequencies (z > 3) at n >= 22; sign(E): no prediction.

## Clarification (2026-12-16 19:27 UTC, still before any measurement)

S4 contains a garbled sentence. Meant: the degenerate three-point term alone would give corr = 4 S(k) I/(N kappa)
= about 4 S(k)/(n kappa), i.e. corr n = 4 S(k)/kappa = 5 to 9 (0.29 for a:6 at n = 20). S4 predicts instead
|corr_F| n < 0.25 for every family at n >= 20. Nothing else changed.

Note on times: the two times above were typed by hand and are 2 to 3 minutes ahead of the system clock; the
system clock read 19:23:51 UTC when the clarification was saved. The first measurement run starts after this
line was written (19:23:59 UTC).
