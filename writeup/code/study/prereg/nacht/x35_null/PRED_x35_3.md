# PRED_x35_3 (agent X35): how much does the HL reference depend on the primes above z_main?
Deterministic computations only (engines, no realisations). Motivation, seen at 17:15:56 from engine files:
the four-point sum with the product cut at z_main = x^0.56 differs from the full-product one by +17 percent of D
(+4.7 W1) at x = 2^17, 2^18. The primes' residual is 1.4 percent of D, so the question is whether the BILINEAR part
of the reference, HL[sum Q_W^2] = D + T3 + T4 - HL[sum L_W^2] (- 2 HL[sum L_W Q_W]), is robust against the primes
above z_main, or whether the residual lies inside that ambiguity.
Quantity: d(z) = (value with all products cut at z) - (value with the full product), constant weight ln x in both,
in percent of D.
* Part A, W = 2 (my exact two-point formula for HL[sum L_2^2], cross-checked against X34's hl3 with the product cut:
  9.32276e7 against 9.32325e7 at x = 4096, z = 101): x = 2^17 (z = 719, 2879, 11519, 65521, inf) and 2^18
  (1061, 4243, 16001, 131071, inf).
* Part B, W = 2, 210, 2310 (hl3z.c = X34's hl3.c with the product cut at z; O(x^3)): x = 8192 (z_main = 149) and
  16384 (z_main = 223); cross term (doB) at x = 8192, W = 210 only.
Honest state of knowledge: dry runs at tiny x were seen before this file: x = 4096, z = 101: d HLQ_2 = +4.1 percent
of D (+0.63 W1); x = 2048, z = 61: d HLQ_2 = +4.2, d HLQ_210 = +0.16 (with cross term +0.53), d HLQ_2310 = -0.05
percent of D. So this is an extrapolation test, not a blind one.
Predictions:
* P3a: at x = 2^17 and 2^18, d HLQ_2(z_main) lies in [+1.0, +3.0] percent of D (about +0.6 W1: the W = 2 bilinear
  part is NOT robust; it contains the linear modes of the characters mod q > 2).
* P3b: at x = 8192 and 16384, |d HLQ_W(z_main)| <= 0.35 percent of D for W = 210 and W = 2310 (cross term ignored):
  the bilinear reference that X34's r is measured against is ROBUST against the primes above z_main; the whole 17
  percent shift of T4 is linear.
If P3b fails, the 1.4 percent residual of the primes lies inside the ambiguity of the reference and the mechanism
hunt should start there.
