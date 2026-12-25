# Z twin of the uniform-fibre split (fork gapH10, loops 265-266)

Window W = (p, p+h], x ~ p. Labels: proved / derived / computed / conjecture.

## 1. Pairs

S(W) = #{(a,b): ab in W} = sum_a [floor((p+h)/a) - floor(p/a)] = sum_a [h/a + E_a], E_a = {p/a} - {(p+h)/a}.

(proved) For each a, over p uniform mod a: mean E_a = 0 (both terms run over all residues), variance {h/a}(1 - {h/a}); for a > h: E_a = -h/a + [p mod a >= a-h], so the fibre holds 0 or 1 extra point with probability h/a.
(checked) check.py, exact fractions, a in {7, 100, 9973}, h in {1, 10, 100}: all true.
(computed) fibres.py, x = 1e8, 20000 random p: the sum E over a in [A1, A2] has mean 0 within s.e. in all 9 cases (|mean| <= 1.3 s.e.), variance equal to the per-a sum only for a >> h and narrow ranges (a in [9000, 10000]: 0.123 vs 0.105; 1.12 vs 1.05; 9.0 vs 10.4); for wide ranges the variance is 5 to 20 times the independent sum (h = 1, a in [2,100]: 21.5 vs 3.6; a in [100, 10^4]: 84 vs 4.6): the fibres are correlated, because sum_a E_a = (divisors <= A of the window numbers) - h H_A, whose variance is the variance of the divisor function over the window (~ (ln x)^3 for h = 1), not the sum of fibre variances.

Twin statement. In F_q[t] the fibre of a is exactly uniform when deg b >= m (section 22); over Z the fibre is uniform only in the mean over p, never exactly: there is no exact uniform part, the whole of S(W) - h H_A is fluctuation, and it carries the divisor structure of the window. (proved: mean; computed: correlations.)

## 2. Triples and the row law

T(W) = #{(a,b,d): abd in W} = sum_{n in W} d_3(n). With the ordering a <= b <= d the fibre coordinate is d and the rows are the pairs (a, b) with a <= b, ab^2 <= x.
(derived) R_3(x) = sum_{a <= x^{1/3}} (sqrt(x/a) - a + 1) ~ (3/2) x^{2/3}; in general for p-fold products with ordering, rows R_p(x) = #{a_1 <= ... <= a_{p-1} : a_1 ... a_{p-2} a_{p-1}^2 <= x} ~ c_p x^{1 - 1/p}.
(computed) R_3(10^e)/10^{2e/3} = 1.30, 1.36, 1.40, 1.43, 1.45, 1.47 for e = 5..10 (toward 1.5); local slopes 0.687, 0.680, 0.676, 0.673, 0.671 (toward 2/3). R_2 = x^{1/2} exactly. check.py: R_3(10^6) = 13600 by a double loop, agreeing with fibres.py.
(computed) mean d_3 over windows of 2000 after 10^6, 10^8, 10^10: 119.8, 194.5, 299.7 against (ln x)^2/2 = 95.4, 169.7, 265.1 (the second term 3 gamma ln x + ... accounts for the rest); mean d_2: 14.9, 19.4, 24.2 against ln x = 13.8, 18.4, 23.0. Shell sizes h (ln x)^2 / 2 and h ln x to leading order, as stated.

Dictionary (derived, both sides): the F_q[t] threshold "core only for windows below x^{1-1/p}" (section 26) and the Z row count x^{1-1/p} are the same statement. In F_q[t]: a tuple has a non-uniform fibre only when every coordinate has degree < m, i.e. the window must be smaller than x^{1-1/p} for any such tuple to exist, and the number of such tuples is the core. In Z: every tuple has a fluctuating fibre, their number is x^{1-1/p}, and the window enters only through the fluctuation's size.

## 3. Cost rule

(derived from the repo's slicing, PROOF_512 / RESEARCH.md) The hull counts a 2-dimensional slice of size Y in Y^{1/3}. For p-fold products slice by the p-2 outer coordinates (about x^{(p-2)/p} slices) and count each slice (size about x^{2/p}) by the hull: cost x^{(p-2)/p + 2/(3p)} = x^{1 - 4/(3p)}. p = 2: 1/3; p = 3: 5/9 (the repo's values). Relative to the rows: cost / rows = x^{-1/(3p)}: convexity saves a factor x^{1/(3p)} over summing the fibres one by one, and that factor shrinks with the dimension. (The guess "(2/3)(5/6)" in the brief is this: 5/9 = (2/3) - 1/9.)
(conjecture) no lower bound; Li 2026 shows 1/3 is not a floor for p = 2.

## 4. Verdict

Z has an order, F_q[t] a valuation. The hull uses convexity of the order (the fluctuation over x^{1-1/p} fibres summed in x^{1-4/(3p)}); the uniform fibres use the ultrametric property of the degree (the fluctuation is exactly zero on all but the core). Each is a (window/universe)-type saving in its own regime and neither transfers: F_q[t] is not an ordered ring (no total order on monic polynomials of fixed degree is compatible with multiplication by a fixed polynomial beyond t^k: multiplication by any non-monomial permutes the lexicographic order), and Z has no exactly uniform fibres (section 1). To break next: a structure with both faces, an ordered ring with a non-archimedean "size" on which fibres are exactly uniform; or, on the Z side, the mean-zero fibres with a > z organised so that their correlated sum over the window (the divisor structure of h numbers) is read from the residues of p and the hull on the band a in (z, sqrt x] only (constant-factor gain, same exponent, cf. section 21).
