# Experiment N: exact periodicities in F(n) and the golden law (2026-12-16)

Registrations: PREDICTIONS.md (20:32:24), PREDICTIONS_2.md (20:48:31), PREDICTIONS_3.md (20:49:37), each
frozen with sha256 before the numbers it predicts were computed.

## Verdicts

| rule | verdict | numbers |
|---|---|---|
| N1 count | PASS | 12,986 exact rational pairs over degree <= 12 (179 million pairs; about 11 expected by chance) |
| N1 separation | FAIL | the band 1e-13..1e-9 is not empty; at this many pairs chance alone puts hundreds there, and some exact small-denominator pairs (1/3, 3/5) sit at 3e-13 because of ill-conditioned roots. The clause was badly set |
| N2 Galois closure | PASS | 0 failures in 15,213,272 checks (degree <= 9) |
| N3 size | PASS | exactly periodic part = 19 percent of var F (degree <= 9), period 630, dominated by 1/5 and 2/5 |
| V1 frequency model | PASS | corr 0.99999, rms difference 0.0008 (first run gave 0.89 because my script read the wrong degree columns) |
| N5 denominators divide 2 exp(G_d) | FAIL | holds for 12,218 pairs, fails for 768 in 46 moduli: e.g. denominator 5 with G of exponent 1023, denominators 4, 12, 28, 336. Ratios are not character values |
| N6 exact proof | PASS | all 24 faithful characters of the three quartic primes: a^2 = (2 + zeta_5^e + zeta_5^-e) b exactly in Z[zeta_15]; e = 1 for chi^j with j = +-1 mod 5, e = 2 for j = +-2 mod 5 |
| N7 golden law on the irreducibles | FAIL as registered at n = 16, 18, 20; pass at all other n = 16..26 | the mod-5 pattern itself holds at every n = 12..26 (see table); the misses are the Mobius term psi(n/2; chi^2), relative size 2^(-n/4) = 6 percent at n = 16, which the 5 percent bar did not allow for |

## The golden law

For P = t^4+t+1 (and its two images under t -> t+1 and reversal) and the 8 faithful characters of F16^*, the
two zeros satisfy rho1 = zeta_5^(+-e) rho2 (proved exactly). Hence |pi(n;chi)|^2 n^2/2^n tends to
|1 + zeta_5^(en)|^2 = 4, golden^2 or golden^-2 according to n mod 5. Measured directly on the degree-n
irreducibles (normalised faithful imbalance over the 15 residue classes, characters with e = 1 / e = 2):

| n | 21 | 22 | 23 | 24 | 25 | 26 |
|---|---|---|---|---|---|---|
| e = 1 | 10.378 | 1.572 | 1.527 | 10.493 | 16.003 | 10.319 |
| e = 2 | 1.502 | 10.222 | 10.469 | 1.531 | 16.003 | 1.549 |
| predicted | 10.47/1.53 | 1.53/10.47 | 1.53/10.47 | 10.47/1.53 | 16/16 | 10.47/1.53 |

In kappa_sr this is an exact period-5 pulse: +0.227 at 5 | n, -0.057 otherwise, forever (amplitude
C * A, C = 0.7976, A = 0.2848 summed over all moduli containing a quartic prime with trivial character elsewhere).

## Post hoc, for a later registration

* The N5 exceptions fit a base-change pattern: an order-3 character on a degree-10 prime factors through
  the norm to F4 (10/2 = 5) and shows denominator 5; order 7 on a degree-9 prime (through F8, 9/3 = 3) shows
  3; order 7 on a degree-12 prime (12/3 = 4) shows 4. Hypothesis: when chi = chi' o Norm(F_2^e -> F_2^k),
  zero ratios include e/k-th roots of unity (Hasse-Davenport). The quartic case (order 15, no proper
  subfield lift) and order 9 on degree 6 do not fit this and need another explanation.
* 8 zeros (degree 10..12) are themselves sqrt 2 times a root of unity.
* Most frequencies of F stay irrational (81 percent of var F): the quasi-periodic part is real.

## Files

kn.c (zeros, pairs, rational test), pairs.py, analyse.py, n6.py (exact algebra), golden.c (direct count),
chars9.txt, mods9.txt, ratpairs9.txt, mods12.txt, ratpairs12.txt, kn12.err, recon.txt.
