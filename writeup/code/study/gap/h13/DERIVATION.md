# Window parity via the squarefree tower: cost x^(1/3) h^(1/6) (loops 277-279, fork gapH13)

Clock: started 10:55 UTC, 25 Dec 2026.

## 1. Identity (proved)

Let PP(W) be the number of prime powers in W = (p, p+h]. Repo identity 1: V(x) = #{u < v coprime, uv <= x}
= sum_{n<=x} 2^(omega(n)-1) == PP(x) (mod 2), and V(x) = sum_k mu(k) D_half(floor(x/k^2)), D_half(N) = #{a<b: ab<=N}.
Mod 2, mu(k) == |mu(k)|. Differencing:

  PP(W) == sum_{s squarefree} [ D_half(floor((p+h)/s^2)) - D_half(floor(p/s^2)) ]
        =  #{(s, a, b) : s squarefree, a < b, s^2 a b in W}                      (mod 2).

Checked: check2.py (direct enumeration, plain integers, trial division) 150 random windows p < 1e6, h < 60: 0 mismatches.

## 2. Where the window difference lives (proved)

For fixed s the term is nonzero only if a multiple of s^2 lies in W, i.e. floor((p+h)/s^2) > floor(p/s^2).
- s^2 <= h: always (possibly several multiples): a genuine shell count at scale x/s^2 with window h/s^2.
- s^2 > h: at most one multiple; it exists for about h/s^2 of the s (exactly: the s with s^2 | n for some n in W).
  Expected number of such s above sqrt(h): h * sum_{s > sqrt h} 1/s^2 ~ sqrt(h). Above s = x^(1/4) it is h/x^(1/4) << 1.
Each nonzero term with a single multiple n = s^2 m equals #{a<b: ab = m} = (d(m) - [m square])/2 (a divisor count).

## 3. Algorithm (winpar.py)

R = floor(x^(1/4)). Squarefree table up to R (cost R). For s <= R squarefree with differing floors: D_half by the
repo's hull (gcount.D: direct columns below 2(2Y)^(1/3), hull above; cost about (x/s^2)^(1/3) log).
For s > R: the pair count C = sum_{s>R} [floor((p+h)/s^2) - floor(p/s^2)] = T(p+h, R+1, .) - T(p, R+1, .) by the hull
on the curve m = Y/s^2 (cost about x^(1/4): the curve's curvature integral from R to sqrt x is (6Y)^(1/3) R^(-1/3) ~ Y^(1/4)).
If C > 0 the s are located by bisection on T-differences (log x more T calls), tested squarefree by trial division
(s <= sqrt x), and their terms added (D_half at size <= x/R^2 = sqrt x).

## 4. Cost law (derived; constants heuristic)

ops ~ 2 sum_{s <= sqrt h} (x/s^2)^(1/3)  +  2 sum_{s > sqrt h} (h/s^2)(x/s^2)^(1/3)  +  O(x^(1/4) log x)
    ~ 6 x^(1/3) h^(1/6) + 1.2 x^(1/3) h^(1/6) + ...  =  C x^(1/3) h^(1/6)   (times the hull's log factor),
against two full parities at x^(5/12) (log). Gain x^(1/12) h^(-1/6): the window parity is cheaper than the full
parity whenever h < sqrt x; for h ~ ln x the exponent of the next-gap query drops from 5/12 to 1/3.
This is the first h-dependent cost law of the day (alpha = 1/6 in the plan's h^alpha (log p)^beta).

Why the earlier verdict (section 4 of GAP_25DEC.md) missed it: it looked at the two-dimensional hull alone, where the
window gives no gain (the s = 1 term still costs x^(1/3)); the gain is in the square coordinate of the tower, where the
window kills all but about sqrt(h) of the x^(1/4) rows. The tower's higher levels (t_2^4 t_3^8 ...) are absorbed here
by the squarefree table for s <= R and by the pair count for s > R.

## 5. Measurements (pilot_ops.txt, meas_1e14.txt, check_*.txt)

ops/(x^(1/3) h^(1/6)): 59-67 at 1e9, 68-80 at 1e10, 80-89 at 1e11, 90-99 at 1e12, 118-124 at 1e14 (the hull's log).
Local x-exponent (h = 20): 1e9->1e12: 0.394; 1e12->1e14: log(9.077/1.477)/log(100) = 0.394. h-exponent at 1e14,
h = 20 -> 10000: 0.165 (predicted 1/6 = 0.167); at 1e12: 0.172.
Full route (repo parity.py, Python counter): 389k, 1.24M, 3.80M at 1e9, 1e10, 1e11 (ops/x^(5/12) = 69, 84, 99);
C counter (parity.c): 0.62M, 1.99M, 6.17M, 18.7M, 162.8M at 1e9..1e14; Python/C ratio 0.62, 0.62, 0.615.
Window route vs two full parities (same counter): 1e9: 97k vs 778k (8.0x); 1e10: 254k vs 2.47M (9.7x);
1e11: 609k vs 7.6M (12.5x); 1e14: 9.08M vs about 2 x 0.61 x 162.8M = 199M (21.9x, the full side estimated from the C
counter).
Registered (PREDICTION.txt, sha 8f04f330..., 10:58:33 UTC, before any run at 1e14): clauses (1) 9.077e6 in
[7.75e6, 9.3e6] pass; (2) 1.822e7 in [1.62e7, 1.94e7] pass; (3) h-exponent 0.165 in [0.12, 0.22] pass;
(5) ratio 21.9 in [18, 30] pass; (4) correctness: 0 mismatches on 200 windows at 1e9 and 200 at 1e10 (h <= 300);
1e14: 20 windows (h <= 300), 0 mismatches, mean ops 1.27e7. All five clauses pass.

## 6. H1/H2 framing (derived)

The residue wheel (section 18) and the sublattice/congruence form of the shell count are the ultrametric face over Z:
rows a <= z of the shell are fixed by p mod a (section 21), and a congruence condition n == c mod M on the window splits
the hyperbola count into phi(M)-many sublattice counts of size x/M^2, each costing (x/M^2)^(1/3): total x^(1/3) M^(1/3),
worse by M^(1/3); the congruence shrinks the universe but multiplies the hulls. In F_q[t] the quotient floor(g/a) is
constant on balls of radius 2j - n (derived: g = qa + r, q(a + delta) leaves the remainder below degree j iff
deg delta < 2j - n): runs are balls, exact; over Z runs are intervals, approximate, summed by convexity. Both faces are
"runs of constant quotient"; the two-faced algorithm over Z is wheel + hull (section 21), with the same exponent and a
constant gain. The real two-faced saving found here is of a third kind: the square coordinate s of the tower, where the
window difference is exactly zero for all but sqrt(h) rows (an exact uniform part, as in F_q[t]) while the surviving
rows are hull counts (convexity). The tower's square coordinate is where Z has both faces at once.
