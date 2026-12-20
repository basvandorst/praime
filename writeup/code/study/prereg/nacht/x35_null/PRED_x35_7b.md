# PRED_x35_7b (agent X35): the origin deficit towards u = 2 with the density mismatch divided out
Seen 18:00:56 (cycle 7, interim): the unnormalised statistic is already contaminated at 2^18/151 (ratio 1.03, rank 94
of 100, sum L_2310^2 at 218 times the translate mean) and at 2^18/211 (1.27): P7 is failing, as I feared in it.
Fix: every realisation, pinned or translate, gets the weight w = 2N/(its own number of survivors), so that its mean
is exactly 2 in its own window (null35d.c = null35c.c plus that one line, env SELF; with SELF unset the output is
byte-identical; with SELF set it was gated against a direct O(N^2) python sum at x = 2048, z0 = 13: diag, sum E^2,
sum L_W^2 and sum (E - L_W)^2 for W = 2, 210, 2310 equal to 11 digits). E = R - S_z0(h)(x-h) as before.
Data (q7b.sh): x = 2^18: z0 = 61, 101, 151, 211, 307, 509 (u = 3.04 .. 2.00; 100 translates); x = 2^20: z0 = 101, 211, 509,
1021 (u = 3.00, 2.59, 2.22, 2.00; 60 translates). At u = 2 the pinned set is the primes in (sqrt x, x] (and 1) with a
constant weight. Nothing of it seen.
P7b: in the six cases with z0 <= 211 the pinned sieve has rank 0 among its translates and pinned/mean in
[0.80, 0.95] at W = 2310. PASS if all six (posthoc7b.py). Confidence 65 percent.
For z0 = 307, 509, 1021 no rule: the deficit in percent of D is reported. If the fraction stays at 0.86 it will be
about 2 to 3 percent of D at u = 2; the primes' eps is 1.4. Known limit at u = 2: the constant weight leaves the
1/log n density profile of the primes in E (a smooth linear-type term, part of which leaks into Q_W as an excess).
