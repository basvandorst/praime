# PRED_x35_2 (agent X35): half-pinned hybrids. Written before any hybrid number at x >= 2^18 exists.
State when written: cycle 1 still running; its exact regime is complete and (interim, frozen script) UNBIASED:
pooled eps_null = -0.008 +- 0.035 percent. Cycle 2 is only meaningful if cycle 1 ends UNBIASED in both regimes; if
not, it is run anyway and reported, but the next step is then the bias hunt.

## Remark that fixes the design (argument, exact)
* Translation: by the Chinese remainder theorem a random sieve by the primes l <= z0 is the pinned sieve (a_l = 0)
  translated by a uniform k0 mod P(z0). If P(z0) << x the window holds many periods and pinned = random up to boundary
  terms. So the control of cycle 1 ALREADY contains the deterministic small-prime structure for every W << x; pinning
  can only matter for P(z0) >> x, as "the window at the origin against a typical window".
* Hybrid A (the one asked for): f(n) = (w0/q) 1[(n, P(z0)) = 1] xi_n, xi independent Bernoulli(q), q = w0/ln x, the
  true sieve up to z0 with random thinning replacing the large primes. Its expectation is closed:
    E[sum_h E^2] = (1/q^2 - 1) D# + (1/q - 1) T3# + sum_h (M(h) - S_z0(h)(x-h))^2
  (D#, T3#, M: the unthinned pinned sieve), and the pipeline value D_e/q^2 + T3_e/q + T4_e is the same expression
  averaged over translates. So the hybrid's residual is a deterministic number with no thinning noise:
    eps_hyb(z0, x) = -100 q^2 [G_pinned - mean over translates of G] / D_e    (percent of the hybrid's diagonal),
  G = sum_h E^2 - sum_h L_2^2 of the UNTHINNED sieve (L_2 subtracted as in cycle 1; also reported without), plus a
  diagonal term -100 (1 - q^2)(D#_pinned - D_e)/D_e reported separately (it vanishes in X29's ratio convention).
  The pinned sieve is run once; "translates" = random residues for all l <= z0 (200 at 2^18 and 2^20, 120 at 2^22).
* Hybrid B (secondary): a_l = 0 for l <= z0, random residues for z0 < l <= z_main (the control with its small
  primes pinned), against 30 fixed random residue sets for l <= z0 with 40 realisations each; x = 2^20, z0 = 31,
  600 pinned realisations; analysis verdict2.py (Delta = pinned - translates, sd includes the between-translate sd).

## Data (q2.sh)
Hybrid A: x = 2^18, 2^20: z0 = 13, 19, 31, 47, 61, 101; x = 2^22 (an x of X34's prime data): z0 = 13, 31, 47, 101.
Only cases with u = ln x/ln z0 >= 4 enter the verdict (2^18: 13, 19; 2^20: 13, 19, 31; 2^22: 13, 31): below u = 4
the pinned sieve has a density mismatch (exact counts: +2.4e-4 at 2^18/z0 = 31, +1.9e-3 at 2^18/47, -1.7e-4 at
2^22/47, against |delta| <= 1.3e-4 for u >= 4), a first-order (linear, K_first-like) effect of sifting beyond the
fundamental-lemma range that the W = 2 subtraction does not remove. Those cases are reported as they come.

## Decision rule (verdict2a.py, frozen with this file)
* SMALL-PRIME ORIGIN if some case with u >= 4 has eps_hyb >= +0.5 percent (L_2-subtracted) with the pinned sieve at
  least 2.58 translate-sd below the translates.
* NOT FROM SMALL PRIMES if |eps_hyb| <= 0.35 percent in all seven cases with u >= 4.
* otherwise UNDECIDED.
Prediction: NOT FROM SMALL PRIMES (the dilution q^2 = 0.1 .. 0.25 times a translate scatter of a few percent leaves
no room for 1.4 percent; I expect |eps_hyb| < 0.2 percent for u >= 4), and for u < 4 a NEGATIVE eps_hyb (energy
excess from the density mismatch), growing with z0. Hybrid B: NO-EFFECT or UNDECIDED (its power is limited by the
between-translate scatter), not EPS-LIKE.
