# W4b conjecture C2: pairwise additivity of the finite-size excess (registered before any 3-point sum is computed)

Context (all seen): two-point sum rule r2(n) := q^n [ I(I-1) / (base sum_{g>=1} S(g)) - 1 ] = (n+2) - q^n/I + O(q^-n)
-> 2 (exact identity, sum S = 2^n - n - 2). Four-point energy: r4(n) := q^n [ sumN4 / (base^2 Q4/q^n) - 1 ] =
12 + (zero fluctuation), confirmed out of sample at n = 26, 27, 28 (C1 in PREDICTIONS.md; lambda = 1.0015 +- 0.006
over n = 17..28). 12 = 6 pairs x 2.

C2: the excess is additive over pairs: a k-point count exceeds its Hardy-Littlewood sum by C(k,2) x (the two-point
excess). Testable prime-free at k = 3, where sum over ordered (g1,g2), g1 != g2, both != 0, of
N3 = #{P : P, P+t(t+1)g1, P+t(t+1)g2 all irreducible of degree n} equals I(I-1)(I-2) exactly. With base3 = I^3/q^(2n)
and S3 the triple singular series (local factor 4 at t and at t+1; (1 - nu_P/|P|)(1 - 1/|P|)^-3 at deg P >= 2),

    r3(n) := q^n [ I(I-1)(I-2) / (base3 sum S3) - 1 ]   ->   3 r2(n)  (about 6).

Verdict: compute r3 exactly (FWHT over subspaces of multiples of d, gcd correction by Moebius) for n = 10 .. as far
as possible (target n = 22). PASS if |r3 - 3 r2| <= 0.3 at each of the two largest n computed and the sequence
|r3 - 3 r2| is not increasing over the last four n. Named alternatives that FAIL C2: r3 -> 2 r2 (per distinct
difference counted once with weight 2/3...), r3 -> r2, r3 growing like n.
Tolerance reasoning: r2 itself carries -n eps_n (eps_n = 1 - nI/q^n, 2^(-n/2) at even n), which C2 multiplies by 3;
using the exact r2 at the same n absorbs this; the remaining O(n^2/q^n) terms are < 0.01 at n >= 16; 0.3 allows
for an unknown O(1/n) approach.
Gate: sum S over g computed by the same engine must equal 2^n - n - 2; direct brute force of sum S3 at n = 10, 11
(explicit factorisation of every pair) must agree to 1e-9.
