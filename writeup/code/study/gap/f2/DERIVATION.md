# Relations across the Artin-Schreier family: does one class see less than the family? (loops 222-224, fork gapF2)

Setting: q = p prime > m. F_n(c) = #{a in F_(q^n) : Tr(a^j) = c_j, j = 1..m}; irreducibles in the class follow from F_d, d | n (section 11).

## 1. Reformulation: what holds, what was wrong in the sketch
1. (proved) F_n(c) = q^-m sum_u psi(-u.c) S_n(u), S_n(u) = -sum_i alpha_i(u)^n (deg u >= 2), 0 (deg 1), q^n (u = 0).
   Verified: roots from fields of degree < m only, against enumeration: 5334 class counts, 0 failures (verify.py).
2. (proved) V_c = {Tr(a^j) = c_j} is the twist by the n-cycle of W_c = {p_j(a_1..a_n) = c_j}; W_c / S_n = A^(n-m).
3. (correction) Two different "numbers of eigenvalues" must be kept apart:
   - n-direction (degree grows, m and q fixed): F_n(c) = q^(n-m) + sum_alpha coef_c(alpha) alpha^n over the family's roots.
   - r-direction (base field F_(q^r), n fixed): the zeta function of the fixed variety V_c; this is the cohomology of W_c.
   The brief's sketch mixed them. Neither is by itself a cost; a cost needs a way to get the eigenvalues.
4. (proved, classical) For squarefree f of degree n: [f irreducible] = (1/n) det(1 - sigma_f | std) = (1/n) sum_i (-1)^i chi_(wedge^i std)(sigma_f),
   because det(1 - sigma | std) = prod over cycles (1 - T^l)/(1 - T) at T = 1 = n for one cycle and 0 otherwise.
   So the count in a window is (1/n) sum_i (-1)^i sum_(f in window) Tr(Frob_f | wedge^i std): only the n hook representations enter.
   The sketch's "Lefschetz for sigma alone" is not usable; the hook sum is the right statement.

## 2. n-direction: no collapse (computed, eig.py; check.py for q = 3, m = 2 by Hankel rank from pure enumeration)
One class sees (almost) every distinct eigenvalue of the family: table in the report. The coefficient of alpha is the
character sum of psi(-u.c) over the scaling orbit {u : alpha a root of L_u}, generically non-zero.

## 3. r-direction at k = 1 (window {g + s : s in F_q}, h = q): the per-window object is small (proved for n = 3, 4; derived in general)
- i = 1: sum_s (r_s - 1) = 0 exactly (each x in F_q is a root for exactly one s).
- n = 3: 3 * irr = q + sum_s chi2(disc(g + s)) - T, T = # s with a triple root; disc is quadratic in s: closed form. 218 windows exact.
- n = 4: 4 * [irr] = (2 - r_s)(1 - chi2(disc_s)) on unramified s (wedge^2 std = std (x) sign): 411 windows, 0 failures.
  Summed: q, the point count of y^2 = disc(s) (cubic in s: an elliptic curve) and of y^2 = disc(-g(x)) (genus <= 2 after removing g'(x)^2).
- general n (derived; Grothendieck-Ogg-Shafarevich, tame since p > n): the sheaf wedge^i std on the s-line is lisse outside the n - 1
  zeros of disc(s); dim H^1_c <= (n - 2) binom(n-1, i); total over the hooks <= (n - 2) 2^(n-1), independent of q.
  The family has q^m (m - 1) = q^(n-1)(n - 2) roots. Ratio (2/q)^(n-1): a collapse for q > 2, none for q = 2.

## 4. Cost law that follows (heuristic; nothing implemented)
The window count at k = 1 is a combination of point counts of about 2^(n-1) curves over F_p (the curves of i-subsets of roots).
Point counts of a fixed curve mod p cost p^(1/2) poly (Bostan-Gaudry-Schost, Harvey). So in the horizontal regime (n fixed, p large)
a window of size h = p is counted in about p^(1/2) 2^(O(n)), below h. In the vertical regime (q fixed, n large; this is Z) the
number of curves 2^n and their genus exceed the window h = q^k, k ~ log n: no gain; candidate testing costs h poly(n).

## 5. Obstacle
The S_n-symmetry cuts the cohomology of one window to the hook part: 2^n n classes instead of q^m. What is left is exponential in n,
the number of hook dimensions, and it is exponential because std has n - 1 dimensions: a prime of degree n is "an n-cycle", and seeing an n-cycle
needs all wedge powers. Assumptions: (i) the hooks are computed one by one; (ii) trace of Frobenius on wedge^i from point counts.
To break next: det(1 - Frob | std) as ONE object (a determinant, not a sum of 2^(n-1) traces): det(1 - sigma_f | std) = Res-type quantity
of f and x^q - x: prod over roots (1 - ...) is f-dependent only through x^q mod f: per f it is the Rabin test. The sum over the window of
this determinant is a sum over s of a polynomial expression in the entries of the Frobenius matrix of F_q[x]/(g + s): a matrix whose
entries are polynomials in s of degree <= q: degree too high. Over Z the analogue of "x^q mod f" is "a^(p-1) mod p": the same point.
