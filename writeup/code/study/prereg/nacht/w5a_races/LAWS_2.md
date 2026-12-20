# W5a LAWS_2 (registered 2026-12-17, post hoc from n <= 120; test range n = 121..240 not yet computed)

Basis: exact counts n <= 120 (exact120_test.json, which was the LAWS_1 test set; these laws are fitted on it and
therefore are NOT out-of-sample for n <= 120). New test data: group-ring counts n = 121..240 (engine.py, run only
after this file is frozen). Predictions: PRED_2.json (sha256 in HASHES_2.txt).

## L2-1 periodic exact-tie partitions (LI failure made exact)
For every modulus except t^6 (64), the partition of the classes into exactly tied groups is periodic in n with the
period p found on n = 61..120: W 3; cubics 7; quartic primes (19, 25, 31) 60 (= period 30 plus one pair of period 20);
t^6+t^3+1 / 91 9; 109 1; W*cubic 21; t^2, (t+1)^2, t^2(t+1) 2; t^3, (t+1)^3 8; t^4, (t+1)^4, t^5 24; W^2 12; t^2 W 6;
(t^3+t+1)^2 14; degree 5/6 irreducibles without symmetry 1 (no ties at all).
Claim: for n = 121..240 the exact tie partition equals the one at n - kp in [61,120] (PRED_2 'ties'; 37,793 tied
pair-cases predicted, all others predicted untied). Zero tolerance.
Note on n = 61..120: of the exact ties there, 523 (quartic), 609 (t^4), 771 (t^5), 180 (W^2), 60 (t^3) pair-cases are
NOT explained by any symmetry a -> tau(a) y^n.

## L2-2 leaders at n = 121..240 (R2 repaired)
Same zeros-only predictor as R2, threshold |Lead| > 1e-6 (numerical floor; B(n) < 1e-9 here). Claim: all 2,760,045
predictions in PRED_2 'leaders' have the predicted strict sign. Zero tolerance.
(R2 failed only through 1,489 exact ties with |Lead| < 1e-9 but above B; no sign error.)

## L2-3 golden pair law
m = t^4+t+1: the classes t^2+t and t^2+t+1 (the two generators of F4^* inside F16^*) tie exactly iff
(n odd and n != 5 mod 10) or n = 0 mod 20. Holds for all n = 25..120. Claim for n = 121..240.

## Candidates
L2: 4 tried (periodic partitions; leaders with floor; golden pair; 'leading tie <=> exact tie' rejected: 3 + 12
exceptions at n = 61..120 in quartic and t^6), 3 registered.
