# Two-faced window pair count (fork gapH15, loops 285-286, 25 Dec 2026, 11:04-11:08 UTC)

Window W = (p, p+h], P(W) = #{a < b : ab in W}. A_1 = floor(sqrt p), A_2 = floor(sqrt(p+h)), tri(n) = n(n+1)/2.

1. (proved) P(W) = sum_{a<=A_2} (floor((p+h)/a) - a) - sum_{a<=A_1} (floor(p/a) - a)
   = [F(p+h; 1, A_2) - F(p; 1, A_1)] - [tri(A_2) - tri(A_1)], F(Y; lo, hi) = sum_{a=lo}^{hi} floor(Y/a).
2. (proved) For every a: floor((p+h)/a) - floor(p/a) = floor(((p mod a) + h)/a). Write p = qa + r, 0 <= r < a;
   then (p+h)/a = q + (r+h)/a and floor(p/a) = q. So the rows a <= z of the window difference are an explicit
   function of the residues p mod a, a <= z (all integers a, not only primes; by CRT from the prime-power
   residues, or by z direct reductions). Residue part R_z = sum_{a<=z} floor(((p mod a)+h)/a), cost z.
3. (computed) Band part: F(p+h; z+1, A_2) - F(p; z+1, A_1), two hull walks started at the square root and
   walked down to z+1. The hull walker (repo hull.py) must start at the flat end: started inside the band it
   falls back to direct columns (band.py: hull-ops 2, direct-cols = whole band). Walked from the root, the cost
   per e-fold of a is 5.5-6.8 (2Y)^(1/3) ops, mildly decreasing toward the steep end (band2.py): the repo's rule
   vertices ~ (2Y)^(1/3) ln(A/z) with about 6 ops per unit.
4. (derived) C(z) = z + c (2x)^(1/3) ln(sqrt x / z), c ~ 6: minimum at z* = c (2x)^(1/3) ~ x^0.41 at 1e12.
   Measured sweep at 1e12 (sweep.py): ops/x^(1/3) = 60.5 (z = x^(1/3), equal to pure), 50.8 (x^0.40), 47.8
   (x^0.42), 47.7 (x^0.44), 53.3 (x^0.46), 103 (x^0.50). Pure hull (two full sums): 60.5.
5. (computed) Table ops/x^(1/3) per window, pure / two-faced at z = x^(5/12): 1e8: 34.9 / 27.2; 1e10: 47.1 /
   36.7; 1e12: 60.8 / 48.2 (h = ln x; h = 100 and 10^4 identical within 1 %). Saving 21-22 % in ops, 33 % in
   time at 1e12 (0.40 s -> 0.27 s). The growth of ops/x^(1/3) with x is the ln(A/x_min) factor of the rule.
   The exponent is the hull's; the residues shave the steep part only.
6. Checks: verify.py 1500 comparisons (300 windows at 1e8, h in {1,5,18,50,100}, four z values and pure) against
   brute force: 0 failures. check.py (sympy divisors, 60 windows at 1e8 and 1e9): 180 comparisons, 0 failures.

The near-divisor sub-problem (stated, open): given p, h, z, count N(p, h; z, A) = #{a in (z, A] : (-p) mod a < h}
= #{a in (z, A] : a divides some n in W}, about h ln(A/z) nonzero rows among A - z. Over Z the hull gives it in
(2x)^(1/3) ln(A/z); enumerating the nonzero rows directly is factoring the window numbers (section 23). The
F_q[t] twin (sections 22, 27) costs min(h q^d, q^m), i.e. the number of rows: here Z (x^(1/3) < x^(1/2) rows)
beats F_q[t] (q^m = rows); the asymmetry is convexity. A method reading only the nonzero rows would be the
first candidate-free count whose cost is in the window, not in the range.

Classical: hyperbola method, Sladkey hull walk, the repo's cost rule. Ours: the exact residue identity for the
window rows (trivial), the two-faced split with its measured constant, the band-cost measurement, the stated
sub-problem.
