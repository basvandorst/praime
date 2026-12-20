# CLAIM_1 (X12, 2026-12-17): registered checks for the proof of Claim B

Written before the runs below. Seeds are fresh (not X11's 2026121711-34, 11, 12).
Note: e2check.py was run once with seed 2026121750 (200 trials, 0 failures) while debugging, before this file
existed; that run is reported as exploratory, not as a registered test.

## Test E (Lemma E of PROOF.md, an algebraic identity)
Over F_256, for V = 1 + c1 w + ... + c7 w^7 with c1 != 0 random, and w, w' the two roots of w^2 V(w) = sigma,
with p = w + w', n = w w': V(w) V(w') = 1 + (c2^2 + c1^4) n^2 + O(n^3).
Script e2check.py, seed 2026121751, 500 trials. PASS: 0 failures.

## Test B2 (Claim B at larger degree, outside X11's range d <= 14)
Claim B of x11_b0/CLAIM_1.md: q = 2^r, L monic of degree d = 2m, l_{d-1} != 0, u = l_{d-2}/l_{d-1}^2:
 m even: chi(b0) = (-1)^(r m/2); m odd: chi(b0) = (-1)^(r (m-1)/2) chi(u).
Script test_b2.py (uses x11_b0/gfq.py, chi(b0) = eps(F0) measured as in X11). q in {2, 4}; d in {16, 18, 20};
seed = 2026121760 + 3 r + (d - 16)/2 per (q, d); L drawn with l_{d-1} uniform in F_q^*, other lower coefficients
uniform; 6 L per (q, d) (36 L in total). Runs stop at 11:33 UTC; L not reached are reported as not run.
PASS: every L that was run matches. FAIL: any mismatch.
