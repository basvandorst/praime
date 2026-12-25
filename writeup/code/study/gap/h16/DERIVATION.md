# Next-prime locator on window parities (loop 289, fork gapH16)

Oracle: PP(a, a+h] mod 2 = parity of the prime-power count of a window, by the squarefree-row lattice
decomposition of gapH13 (winpar.py), cost about x^(1/3) h^(1/6) up to the hull log. Wheel z = 31: the
candidates after p are the offsets d with gcd(p+d, 31#) = 1 ("rough").

## Variant b (incremental): exact
For consecutive rough offsets d_{i-1} < d_i (d_0 = 0) query the window W_i = (p+d_{i-1}, p+d_i].
(proved) W_i contains exactly one rough integer, p+d_i, by construction. Every other integer of W_i has a
prime factor q <= 31, so it is a prime power only if it is a power of such a q: the finite set SMALLPP
(q^e, q <= 31, e >= 2, below 10^16) is removed from the parity exactly. Hence parity(W_i) = [p+d_i is a
prime power]. If p+d_i is a perfect power (gmpy2.iroot, exponents 2..59) it is a prime power and not a
prime: skip. Otherwise parity 1 <=> p+d_i prime. The first such i gives p_{n+1} = p + d_i.
No candidate is tested for primality; the only per-candidate arithmetic is the gcd with 31# and the
perfect-power check. Expected queries per prime = 1/s_z (section 18 identity; the parity at p itself is
not needed here, so one query fewer than the full-count wheel locator).

## Variant c (certified bisection)
Block of K rough candidates after p; parity of the block; split by candidates; solve the left half first
(recursively); the right half's parity is the xor of the block's and the left's (no query). A window with
K = 1 is decided by its parity. A window with K >= 2 and parity 0 is NOT certified empty (it may hold 2
prime powers) and must be split: the oracle proposition of section 3 (parity alone cannot certify) applies
inside the block. So c can only lose against b: it pays for the block and the left halves and still
descends to single candidates on the way to the first prime. Measured: 5.1-5.9 queries per prime against
3.1-3.9 for b.

## Measurements (Python, ops = hull predicate calls as in winpar.py / parity.py; sympy.nextprime as reference)
See meas_*.txt and pilot_output.txt. Registration: PREDICTION.txt, sha e94254a3..., 11:09:56 UTC, before
the 1e12 and 1e14 runs.

## Cost law per prime
ops(b) = (1/s_z) * ops(window parity at tiny h) ~ (ln x e^{-gamma}/ln z) * c x^(1/3) log x.
The exponent per prime drops from 5/12 (full-count parity) to 1/3 (window parity), the query count is
the same 1/s_z. Each query is a candidate-free primality test of one number by a lattice count over a
window of length 2-6 around it.
