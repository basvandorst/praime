# Fork gapH8: the mod-3 twin of the window parity in F_q[t] (loops 257-259)

Setting as in gap/h3: monic f of degree n over F_q, class c in G_m = top m coefficients, window size h = q^(n-m).

## 1. Identities (proved; ident.py 3969 checks, check.py 363 + conic checks, 0 failures)
- 3^omega(f) mod 9 is 1, 3, 0 for omega = 0, 1, >= 2. For n >= 1 no f has omega = 0, so
  sum_{f in c} 3^omega(f) ≡ 3·#{prime powers in c} (mod 9), i.e. PP(c) ≡ (1/3) sum_{f in c} 3^omega(f) (mod 3).
- 3^omega(f) = #{ordered pairwise coprime triples (a, b, d) : abd = f} (Dirichlet series prod_P (1 + 3T/(1-T));
  checked by enumeration of coprime triples for n <= 5).
- Hence the count of irreducibles in a window mod 3 needs the coprime triple count mod 9; coprimality is removed by
  Theorem A mod 9 for 3^omega (RESEARCH.md: multiplicity 3 at k = 1, then square-type coordinates), not done here:
  the leading object is the plain triple count D(c) = #{(a,b,d) monic : abd in c} and its core.

## 2. Uniform fibres (proved; all 25 (q,n,m) cases with any degree >= m checked)
If deg a >= m, the top m coefficients of a run uniformly over G_m, so class(abd) = class(a)·class(bd) is uniform:
each class gets q^(n-m) = h per degree triple. The non-uniform core is the set of degree triples with all three
degrees < m, which exists iff n <= 3(m-1), i.e. m > n/3, i.e. h < q^(2n/3) = x^(2/3).
General law (same proof): for the count mod p read through p^omega (p coordinates), the core exists iff the
window is below x^(1-1/p): 1/2 for pairs (mod 2, section 22), 2/3 for triples (mod 3). The locator's windows
(h ~ n) are far below both thresholds.

## 3. Depth-1 core (computed; core.py, core2.py, check.py)
Core at m0 = floor(n/3) + 1 for equal degrees (j, j, j), n = 3j, m = j + 1:
- j = 1: D(c1, c2) = #{(r, s, t) in F_q^3 : e1 = -c1, e2 = c2} = affine points of a conic
  (plane r+s+t = e1 cut with r^2+s^2+t^2 = e1^2 - 2 e2). Law, verified for q = 5, 7, 11, 13, 17 (and 2, 3 special):
    q ≡ 1 (mod 3): q - 1 on the q(q-1) nondegenerate classes, 2q - 1 on the q degenerate ones (e1^2 = 3 e2);
    q ≡ 2 (mod 3): q + 1 on q(q-1) classes, 1 on q classes;
    q = 3: values 0, 3, 6.
  The points at infinity are the roots of u^2 + uv + v^2 = 0, which exist iff -3 is a square iff q ≡ 1 mod 3.
  Polynomial in q on each class type: cheap (poly(n)).
- j = 2, 3, 4 (m = j+1): two or three values, deviations from h equal to -h/q^k and (q-1)h/q^k with frequencies
  (q-1) : 1 (k = 1 or 2 depending on q), plus a zero-deviation set when q = 3. Polynomial in q again.
## 4. Depth 2 (core2.py)
Equal-degree triples at m = j + 2: q = 5, j = 2: 17 distinct values with deviations -19, -13, -12, -10, -7, -4,
-1, 2, 5, 6, 8, 11, 12, 14, 17, 20 from h = 25: not multiples of powers of q, sizes about sqrt(h)·(1..4):
consistent with Frobenius eigenvalues of curves (|a| <= 2 sqrt 5 = 4.47), not with a polynomial in q.
q = 3, j = 3, m = 5: deviations -18, -9, 0, 9, 18, 36 (multiples of 9 = q^2): still polynomial-looking.
q = 2: odd deviations at depth 2 and 3. Verdict: depth 1 is a quadric/conic count; from depth 2 the core carries
non-polynomial terms for q = 5 (eigenvalue-type), as the pair core does from depth 2 (section 22).

## 5. Verdict
In F_q[t] the mod-2 and mod-3 window counts have the same cost structure: uniform part explicit, a core below a
threshold (x^(1/2) resp. x^(2/3)), depth-1 core a quadratic-form count in poly(n), deeper cores with eigenvalue
content, and every general route costing min(h, q^m). The Z barrier (x^(5/12) for mod 2 against x^(5/9) for mod 3)
has no F_q[t] counterpart: it is a property of the geometric method (dimension of the convex region), not of the
arithmetic. What F_q[t] adds for mod 3: the threshold moves up to x^(2/3) (the core is wider), which is the
arithmetic shadow of the extra dimension.
Labels: 1-2 proved; 3 computed with a proved conic law for j = 1; 4 computed; 5 derived from 1-4.
