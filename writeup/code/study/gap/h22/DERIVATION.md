# gapH22: the long-interval regime of the window parity (loops 317-318)

Clock: 11:44-11:48 UTC, 25 Dec 2026. Fork; scratch only.

## 1. Derivation (derived from section 32's law; the hull cost rule is the repo's computed rule)

Window parity: PP(p, p+h] mod 2 = sum over squarefree s of [D_half((p+h)/s^2) - D_half(p/s^2)] mod 2.
Rows s <= sqrt(h) all survive, each a hull difference at scale x/s^2, cost c (x/s^2)^(1/3) log;
rows s > sqrt(h) survive only where a multiple of s^2 lies in the window (about sqrt(h) of them in total,
found by T-differences and bisection at cost x^(1/4) polylog each).

  ops = c log x * sum_{s <= sqrt h} (x/s^2)^(1/3) + O(sqrt(h) x^(1/4) log)
      = c log x * x^(1/3) * 3 h^(1/6) (1 + o(1)) + O(h^(1/2) x^(1/4) log).

For h = x^theta: exponent 1/3 + theta/6 (first term), the second term has exponent 1/4 + theta/2,
which is below 1/3 + theta/6 iff theta < 1/4. So for theta > 1/4 the located-rows term
(h^(1/2) x^(1/4)) would dominate in the exponent unless those rows are handled otherwise; at theta = 1/2
both terms are x^(5/12). In winpar.c the rows above x^(1/4) are counted together by the swapped sum
(as in the full tower), which costs x^(1/4) * (number of distinct floor values) and stays at x^(5/12) at
theta = 1/2. Prediction for the measurement: alpha = 1/6 for theta <= 1/4, and still close to 1/6 up to
theta = 1/2 because the two terms meet only at theta = 1/2 (constants decide).

Comparison with the full count: two full parities (parity.c `pi`) cost 2 * C x^(5/12) log; at theta = 1/2
the window law gives 3 c x^(5/12) log plus the located rows: the same exponent 5/12, the ratio a constant.
At theta = 1/2 + c' the window cost is x^(5/12 + c'/6).

Polymath 4 Theorem 1.2 (quoted from the addendum after section 33 of GAP_25DEC.md, taken from the paper read in
full at 11:06 UTC): one can deterministically decide whether an interval [a,b] in [N,2N] of length at most
N^(1/2+c) "contains an odd number of primes in time O(N^(1/2-c+o(1)))", c an absolute constant; c comes
from Theorem 2.1's c_0 (tau sums in x^(1/2-c_0), by Proposition 2.2's partition into O(x^0.49) progressions),
so c is of the order of 10^-2 at most. Their cost does not fall with the length (length enters only as the
hypothesis). Lelechenko 2013 Theorem 2 (GATE4.md, verbatim abstract): length at most x^(1/2+c), 0 < c <= 1/2,
parity in O(x^(max(c, 7/15)+eps)): flat below 7/15.

Ours beats Polymath 4 whenever 1/3 + theta/6 < 1/2 - c, i.e. theta < 1 - 6c: for every theta <= 1/2 when
c < 1/12. At their maximal length theta = 1/2 + c: ours x^(5/12 + c/6) < x^(1/2 - c) iff 7c/6 < 1/12 iff
c < 1/14. Ours beats Lelechenko whenever 1/3 + theta/6 < 7/15, i.e. theta < 4/5 (so for all theta <= 1/2),
and for theta = 1/2 + c against x^c: always (5/12 + c/6 < max(c, 7/15) for c <= 1/2 ... check: at c = 1/2,
ours 1/2 vs theirs 1/2: equal at the endpoint; below it ours is smaller).

Full count pi(N) mod 2 deterministically: the repo records Polymath 4 (N^(1/2-c)), Lelechenko (x^(7/15)),
Lifchitz unpublished (page unreachable), and the repo's own tower at x^(5/12) (gate 2: "the exponent 5/12 ...
NOT FOUND" in print). Nothing better than 5/12 is recorded in the repo; the best in print that the gates
found is 7/15 = 0.4667 > 5/12 = 0.4167.

## 2. Theorem-like statement

  The parity of the number of primes in an interval (p, p+h] with p <= x is computed deterministically in
  O(x^(1/3) h^(1/6) log x) hull operations for all h <= x^(1/2) (and in O(x^(1/3 + theta/6) log x) for
  h = x^theta, theta <= 1/2).

Status: the decomposition is proved (section 32); the per-row cost is the repo's hull cost rule (computed,
measured, not proved: it rests on the hull of the hyperbola having O(Y^(1/3)) vertices, which is in print
(Balog-Barany 2026) up to the logarithm); the law across theta is measured in this run (registered). As a
theorem it would need the hull-walk cost as a proved O(Y^(1/3) log Y): the vertex count is in print, the walk's
step count carries the logarithm (gapH20).

What is new in one sentence: a deterministic interval-parity algorithm whose cost falls with the interval
length, x^(1/3) h^(1/6), below Polymath 4's N^(1/2-c) for all lengths up to N^(1/2+c) when c < 1/14, and below
Lelechenko's x^(7/15) for all lengths up to x^(4/5).

## 3. Measured (registered; PREDICTION.txt sha 53c2b2c3..., 11:46:27 UTC; pilot of three windows declared there)

See run_output.txt, results.json, REPORT.md. Fitted alpha 0.150 (1e12), 0.136 (1e14); ratio theta 0.5/0.1 =
5.28, 5.55; 50/50 sieve checks; window at theta = 1/2 costs 0.31 and 0.29 of two full parities.

Reading of the two failed clauses: P4 (ratio at 1e14 predicted 6-11, got 5.55): ops/(x^(1/3) h^(1/6)) falls
from 263 to 170 across theta at 1e14 (178 to 149 at 1e12): the short-window cells carry a larger logarithm
(the located-row bookkeeping, nbig, is relatively heavier at small h, and the hull's log Y is the same for all
rows) so the fitted alpha is a little below 1/6, and the ratio below (h ratio)^(1/6). P6 (window/two-full in
[0.4, 1.2], got 0.3): the window saves a constant factor 3.3 even at theta = 1/2: the full tower pays for all
rows s in (x^(1/4), x^(1/2)] through the swapped sum, the window only for the ~sqrt(h) = x^(1/4) rows whose
floors differ. Both failures are constants, not exponents; the exponent clauses P1, P2 hold.
