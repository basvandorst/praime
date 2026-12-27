# h291 — the forced segment has a closed form (section 335)

Registered in `PREDICTION.txt`, hashed in `REGISTERED.sha256` before any run.

## Result

At the first piece of the band the forced segment t < T = ceil(sqrt(x0/M)) is an INTERVAL on
which the modulus is inactive, so psi(P(t)) is a polynomial in t and its sum is closed form:

    sum_{t<T} psi = (T-1)T(2T-1)/(6 x0) - T/2
                    + cT/x0 - c(T-1)T/(2 x0^2) + c(T-1)T(2T-1)/(6 x0^3),     c = Y - x0^2.

0 failures against the direct sum in exact rationals at Y = 1e14, 1e16, 1e18, 1e16+12345, 1e16+1.
With the segment removed, BR4's centred remainder is |E''| = 0.0019, 0.0029, 0.0010 (and 0.0088,
0.0029 at the two c != 0 scales) against 0.5263, 0.6266, 0.7311 before removal.

So section 334's "BR4 fails at the first piece" narrows to "BR4's statement needs one closed-form
term there", at O(1) arithmetic and no extra integer count.

## The thing I did not predict

The leftover cancels far better than square root: sum (u - 1/2) = 0.89, -0.84, 0.19 on S_- and
0.70, -0.27, -0.19 on S_+, against a random-set scale of 2.5, 3.6, 5.1. Five to twenty-five
times smaller, at three scales. Measured, unexplained, and deliberately not used — it is one
structured piece of one family, and Hypothesis K is about a different sum at generic pieces.

## Clauses

P1, P2, P4, P5 hold with 0 failures. P3 holds but its registered band [0.02, 0.45] was violated
on the floor (measured 0.0019-0.0088), because I assumed the generic scatter instead of deriving
it — the fourth band of this kind to fail in three sections.

Files: `closed.py` (P1, P2, P3, P5), `diag.py` (the item-3 diagnostic), `closed.json`.
