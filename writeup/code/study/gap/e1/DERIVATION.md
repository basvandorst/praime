# Prescribed leading coefficients in F_q[t]: direct counts and their cost in m (loops 210-211, fork gapE1)

Setting: monic f of degree n, class c(f) = (c_1..c_m) = first m coefficients after the leading 1; the short interval
I(g, k), k = n - m, is one class. F_n(c) = #{a in F_(q^n) : charpoly of a over F_q has class c};
I_n(c) = number of irreducibles of degree n in the class.

1. (proved) Divisor recursion. a in F_(q^n) with minimal polynomial P of degree d | n has charpoly P^(n/d), so
   F_n(c) = sum_{d | n} d * #{P irreducible of degree d : class(P^(n/d)) = c},
   and class(P^e) = class(P)^e in G_m = (1 + t F_q[t]/t^(m+1)). Hence I_n(.) on G_m follows from F_d(.), d | n,
   at cost q^m * tau(n)^2 * poly(m). All the content is in F_n(c).
2. (classical: Carlitz) m = 1: F_n(c_1) = q^(n-1).
3. (derived here; classical in substance: Kuz'min, Yucas-Mullen, Cattell et al.) m = 2, q odd: Tr(a) = -c_1,
   Tr(a^2) = s = c_1^2 - 2 c_2; the trace form Tr(a^2) on F_q^n is nondegenerate with discriminant class (-1)^(n-1)
   (the field discriminant is a square iff Frobenius, an n-cycle, is even).
   p not | n: a = -c_1/n + b, Tr b = 0; on that hyperplane (dimension n-1, disc class (-1)^(n-1) eta(n))
       F_n = #{b : Tr(b^2) = s - c_1^2/n}  (standard count for a nondegenerate form; one term q^(n-2) plus one
       term of size q^((n-2)/2) or q^((n-3)/2) with a quadratic-character sign).
   p | n, c_1 != 0: F_n = q^(n-2).   p | n, c_1 = 0: F_n = q * #{b' in W : Tr(b'^2) = s}, W of dimension n-2 with
       disc class eta(-1)(-1)^(n-1).
   q = 2: with the Teichmuller lift, T(a) = c_1 + 2 c_2 mod 4, and sum_a i^T(a) = -(-1-i)^n, so
       F_n(c) = 2^(n-2) + Re(i^(-j) S_n)/2, j = c_1 + 2 c_2, S_n = -(-1-i)^n  (period 8 in n).
   verify.py: 565 class counts (q = 2 n <= 14, q = 3 n <= 9, q = 5 n <= 6, q = 7 n <= 5), 0 failures.
4. (proved, p > m) Identification. Truncated log gives G_m = F_q^m with coordinates the power sums p_1..p_m, so
   the characters of G_m (the Hayes short-interval characters) are exactly chi_u(f) = psi(u . p(f)), u in F_q^m, and
   sum over a in F_(q^n) of psi(Tr(u_1 a + .. + u_m a^m)) = sum_{d | n} d sum_{P, deg d} chi_u(P)^(n/d) = S_n(u):
   L(chi_u) is the L-function of the Artin-Schreier curve y^p - y = u(x), degree <= m - 1.
   So F_n(c) = q^(-m) sum_u psi(-u.c) S_n(u) IS the character sum of section 9, reorganised. For p <= m the group
   is not elementary abelian and the u are Witt-vector characters (q = 2, m = 2: the Z/4 lift above).
   The gain: the q^m L-polynomials do not depend on n. Once tabulated (cost q^m * poly(q, m)), every n costs
   q^m * m * poly(n).
5. (computed) Symmetries. x -> lambda x + b acts on u; distinct sequences (S_n(u))_n: q = 5: 2, 8, 25, 125 for
   m = 1..4; q = 7: 2, 10, 49, 297: about q^(m-1). |S_n| <= (m-1) q^(n/2) attained (0, 1.000, 2.000, 2.97).
   Class side: N_n(c) is constant on affine orbits (all tables), number of orbits about q^m/(q(q-1)) or more.
   Exponential in m either way.
6. (proposition) Long intervals are cheap: the number of irreducibles of degree n in an interval of size
   h = q^(n-m) costs q^m * poly(m, n) after a one-time table of q^m L-polynomials; for m <= 2 closed form, poly(n).
   For the next-irreducible locator m = n - O(log n) and q^m = x/h: the wall of section 9, unchanged.
7. (computed) Special centres, q = 2, f = t^n + g, deg g < k (special.py): the count is 0 for n = 8, k <= 4 and
   n = 16, k = 4 (Swan: even number of factors); otherwise within the range of 20 random centres or slightly
   below (n = 24, k = 11: 73 against 75-104; n = 32, k = 15: 966 against 1008-1059). No closed form seen; the only
   structure is the Swan parity, which is a statement on mu, not on the count.
