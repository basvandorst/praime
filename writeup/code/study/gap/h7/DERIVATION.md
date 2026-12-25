# Rung A endpoint: the gap law at the root (fork gapH7, loops 254-256, 25 Dec 2026)

Setting: x the cell centre, z = floor(x^(1/u)), 2 <= u <= 3. K = rank of the next prime among the z-rough integers after p
(K = 1: the first z-rough integer after p is prime). Given p mod z# (here: given the rough pattern), g and K determine each other.

1. (classical, Buchstab / Mertens second order) The z-rough integers near x with 2 <= u <= 3 are the primes and the products
   q q2 of two primes > z. Their density relative to the primes: 1 + sum_{z < q <= sqrt x} 1/(q ln(x/q)) * ln x
   = 1 + ln(u - 1) in the continuum (substitute q = x^v: integral of dv/(v(1-v)) from 1/u to 1/2). So
   s := P(a z-rough integer near x is prime) = 1/(1 + ln(u-1)) = 1/(u omega(u)), the Buchstab form; the Mertens form
   e^gamma ln z / ln x differs by the factor e^gamma / 2 at u = 2 (0.89) and is not used here.
2. (proved, telescoping) Over a range, mean K = (number of z-rough integers)/(number of primes) exactly. Checked on the
   pilot: measured E[K] - 1 equals the exact rough-composite count divided by the prime count to 4 decimals at all six u.
3. (derived; the registered primary prediction) For a cell [lo, hi) the expected rough composites are
   sum over primes q in (z, sqrt hi) of max(0, hi/q - max(lo/q, q)) / ln(xc/q): the cut q2 >= q matters near q ~ sqrt x and
   is the whole difference between the continuum form (2-12 % too many composites on the pilot) and the data (within 0.5 %).
   Only primes up to sqrt(hi) enter; no prime of the cell.
4. (heuristic: thinning rule; HL corrections 1 + O(1/z) for l > z are negligible at z ~ sqrt x) K is geometric:
   P(K = k) = s (1-s)^(k-1); E[K] = 1/s; the remaining bits R = H(K) = h(s)/s.
5. (derived) Endpoint: eps = u - 2, ln(1 + eps) ~ eps, so 1 - s ~ eps and
   R = h(s)/s ~ eps log2(1/eps) + eps/ln 2 + O(eps^2 log(1/eps)); dR/du ~ log2(1/eps) -> infinity as u -> 2+, R(2) = 0.
   Numerically R/leading = 1.000, 0.997, 0.988, 0.980 at eps = 0.001, 0.01, 0.05, 0.1 (check.py).
6. Registered clauses and result: PREDICTION.txt (sha a448a5f9..., 10:43:27 UTC), meas_c1.txt, meas_c2.txt: 40/40.
   Residual pattern: cell 1 (12428 primes) measured loss 0.002-0.005 below the primary prediction at u <= 2.4 and 0.002 above
   at u >= 2.7; cell 2 (88613 primes) 0.002-0.005 above at every u: inside 1 s.e. of each cell, no common sign.
   The asymptotic form sits 0.005-0.02 above the data at u >= 2.7 (the finite-x cut of item 3).
Labels: 1 classical; 2 proved; 3 derived; 4 heuristic (registered, 40/40); 5 derived.
7. Independent check (check.py, sympy, every 25th prime of cell 1, n = 498): loss 0.691 / 1.653 and E[K] 1.167 / 1.693 at u = 2.2 / 3.0 against the full-cell 0.725 / 1.634 and 1.179 / 1.679; within the subsample s.e. (about 0.06 bits, 0.03 in K).
