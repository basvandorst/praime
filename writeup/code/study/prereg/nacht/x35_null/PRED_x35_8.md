# PRED_x35_8 (agent X35): does the origin deficit carry the two fingerprints of the primes' residual?
X34's residual, in units of the D of each cell: by band of theta = h/x it is 2.00, 1.79, 1.22, 0.60 percent (B4/B1 = 0.30);
by class it is larger for 3 not| h than for 3 | h (r = -0.557 against -0.171 in units of the class W1, that is a
ratio of about 1.63 in units of the class D, since W1/D is twice as large for 3 | h).
Test: the origin deficit of sum (E - L_2310)^2 of the pinned sieve against its translates, resolved by band
(B1 .. B4, the same theta bands) and by class (3 | h or not), in percent of the D of the cell.
Code: null35e.c = null35d.c plus the cell sums (env CELLS; without it byte-identical; with it gated against a
direct O(N^2) python sum at x = 2048, z0 = 13: the eight cells equal to 11 digits). Self-normalised weights.
Data (q8.sh): 2^18/z0 = 101 (200 translates), 2^20/101 (120), 2^20/151 (120): the three clean cases with the largest
deficit (0.86, 0.83, 1.10 percent of D in total). Seen before this file: one tiny dry run (x = 8192, z0 = 31, 30
translates): total ratio 0.848, B4/B1 = 1.28, class ratio 0.85, each with errors as large as the values.
Rules (verdict8.py, pooled over the three cases as sum of deficits over sum of D):
* P8a (band profile like the primes): B4/B1 < 0.7.
* P8b (class weight like the primes): (3 not| h)/(3 | h) in [1.2, 2.2]. A deficit that is a plain fraction of D
  gives 1.0; a fraction of the bilinear energy with weight S^2 gives about 0.5.
SAME FINGERPRINT if both pass, DIFFERENT if both fail, MIXED otherwise.
My expectation: the reflection heuristic says the deficit is strongest at small h (P8a pass); the dry run says
flat. I give P8a 40 percent and P8b 35 percent. This is a test, not a forecast I would defend.
