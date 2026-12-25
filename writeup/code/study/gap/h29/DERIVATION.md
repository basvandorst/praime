# Base-changed windows in F_q[t]: the window parity for all extensions from finitely many small counts (fork gapH29, loops 349-352, 25 Dec 2026, 12:03-12:10 UTC)

Setting (GAP_25DEC.md sections 22-27, 35). G monic of degree n over F_q, k >= 1. The base-changed window over F_{q^r} is
the Hayes class  W_r = { F in F_{q^r}[t] monic, deg F = n, coefficients k..n-1 of F equal those of G },  |W_r| = q^{rk} = h.
(For k = 1: W_r = {G + c : c in F_{q^r}}, the pencil of G.) PP(W_r) = number of prime powers (irreducible powers) in W_r.

## 1. The mod-2 tower as point counts (proved)

(a) In any UFD monoid of monic polynomials: 2^omega(f) = sum_{d^2 | f} mu(d) tau(f/d^2), and 2^omega(f) == 2 [omega(f) = 1] (mod 4)
for f != 1 (section 22). Summing over f in W (n >= 1, so 1 is not in W):
    2 PP(W) == sum_d mu(d) P(W/d^2) (mod 4),   P(W') = #{ordered monic (a, b) : ab in W'},  W/d^2 = {f : d^2 f in W}.
(b) P(W') = 2 Phalf(W') + Sq(W'), Phalf = unordered pairs a != b, Sq = #{a : a^2 in W'}; and sum_d mu(d) Sq(W/d^2)
    = #{f in W : f = g^2, sum_{d | g} mu(d)} = [1 in W] = 0. Hence PP(W) == sum_d mu(d) Phalf(W/d^2) (mod 2).
(c) mu(d) == [d squarefree] (mod 2), and [d squarefree] = sum_{t^2 | d} mu(t). Iterating (the mod-2 tower): define
    eta(1) = 1, eta(d) = sum_{t^2 | d} eta(t). By induction eta(d) == [d squarefree] (mod 2), and
    eta(d) = #{(u_1, u_2, u_3, ...) monic : d = u_1 u_2^2 u_3^4 ...}. Therefore, with integer terms throughout,
    PP(W) == sum_d eta(d) Phalf(W/d^2) = ( #Y(W) - #Z(W) ) / 2   (mod 2),
    Y(W) = {(u_1, u_2, ..., a, b) monic : u_1^2 u_2^4 u_3^8 ... a b in W},   Z(W) = {(u_1, u_2, ..., a) : u_1^2 u_2^4 ... a^2 in W}.
    Both are finite unions (over degree tuples with 2 deg u_1 + 4 deg u_2 + ... + deg a + deg b = n) of sets of F_{q^r}-points.
(d) Each degree tuple gives an affine variety over F_q: unknowns = the coefficients of u_1, u_2, ..., a, b (monic, so the
    equations are polynomial with coefficients in F_q), equations = "coefficients k..n-1 of the product equal those of G"
    (n - k equations). The F_q-structure is the point: G has coefficients in F_q, so the same equations define the
    varieties Y_alpha, Z_alpha over F_q, and #Y(W_r) = sum_alpha #Y_alpha(F_{q^r}), #Z(W_r) = sum_alpha #Z_alpha(F_{q^r}).
    (Section 35's X_G is the special case of the near-divisor form; the same construction applies to every count in the tower.)
(e) Per element: w_Y(f) = sum_{d^2 | f} eta(d) tau(f/d^2), w_Z(f) = sum_{d^2 | f} eta(d) [f/d^2 square] are multiplicative in f,
    with prime-power factors  sum_{a <= e/2} eta(pi^a)(e - 2a + 1)  and  [e even] sum_{a <= e/2} eta(pi^a);
    (w_Y - w_Z)/2 == [omega(f) = 1] (mod 2) for every f (checked on 2000 random exponent vectors against the Moebius form,
    and on every window element enumerated below: 0 failures). So N(r) := #Y(W_r) - #Z(W_r) = sum_{f in W_r} (w_Y(f) - w_Z(f)).

## 2. Theorem (base change): the window parity for all r from finitely many r

Statement. Let G be monic of degree n over F_q and k >= 1. Then
  (i) N(r) = #Y(W_r) - #Z(W_r) = sum_i epsilon_i alpha_i^r is a finite exponential sum in r, the alpha_i being Frobenius
      eigenvalues of the varieties Y_alpha, Z_alpha over F_q (Grothendieck-Lefschetz trace formula; classical);
      so N satisfies a linear recurrence with integer coefficients of order B = number of distinct eigenvalues with
      nonzero coefficient, |alpha_i| <= q^k, and N(r) for every r is determined by N(1), ..., N(2B) (Berlekamp-Massey over Q).
  (ii) PP(W_r) == N(r)/2 (mod 2) for every r (part 1).
  (iii) Hence the parity of the prime-power count of the base-changed window of size h = q^{rk} costs, after a precomputation
      depending on (q, n, G) only (2B counts by enumeration of the windows W_1..W_{2B}, cost sum q^{jk} poly(n) <= q^{2Bk} poly),
      O(B^2 log r) or O(B^3 log r) ring operations for any r: polylog(h) per window.
  (iv) The count PP(W_r) itself (not only its parity) is a Q-linear recurrence sequence in r (Chebotarev for the cover
      G(x) - c over F_q(c), Lefschetz for the isotypic components; classical in principle), so the exact count, not only
      the parity, follows from finitely many small windows.
Status: (i), (ii), (iv) are classical statements applied to our objects (proved given the trace formula); (iii) is a
corollary. The recurrence order B is found computationally and is "computed" until a cohomological bound is given
(stabilisation of the Berlekamp-Massey order, clause P5 below, is the test used).

## 3. Example, q = 2, n = 6, k = 1, three G (G written as bits of x^6 .. 1)

Sequences for r = 1..13 by enumerating W_r and factoring every element with PARI (run29.py, seq_*.json), per-element
identity 0 failures. Berlekamp-Massey over Q (predict29.py), then prediction for r = 14..20, registered (PREDICTION.txt,
sha256 80f397cd..., 12:03:51 UTC) BEFORE any run above r = 13; verification by enumeration and factoring (verify29.py).

| G | N: order B, |alpha| | PP: order, |alpha| | closed form of PP(r) (read off; checked on all 20 values) |
|---|---|---|---|
| 1000011 (x^6+x+1) | 4: 2, 2, 1, 1 | 4: 2, 2, 1, 1 | PP = (2^r + 1)/3 for odd r, 0 for even r |
| 1101101 | 6: 2, 2, sqrt2, sqrt2, 1, 1 | 4: 2, 2, 1, 1 | same as above |
| 1011011 | 5: 2, sqrt2, sqrt2, 1, 1 | 5: 2, sqrt2, sqrt2, 1, 1 | PP = (2^r + 1)/3 (odd r), (2^r + (-1)^{r/2+1} 2^{r/2})/3 (even r) |

Verification r = 14, 15, 16, 17, 18 for all three G, and r = 20 for the third (2^20 window elements factored, 128 s):
every predicted N(r) and PP(r) exact (16 of 16 rows; results_table.txt). Berlekamp-Massey order unchanged when the five
new terms are appended (p5_output.txt). Second check (check29.py): own F_{2^r} arithmetic (no PARI) reproduces the
prime-power count of the full window at r = 10 (352 = 352); the per-element identity on 2000 random exponent vectors against
the direct Moebius form: 0 failures.

Eigenvalue weights are pure (|alpha| in {1, sqrt 2, 2}): the weight-2 pair (2, -2) and the weight-0 pair (1, -1) encode the
parity of r (the constant field F_4 lies in the splitting field of G(x) - c; for G = x^6 + x + 1 the pencil has no
irreducible member over any F_{2^r} with r even), the weight-1 pair (+- i sqrt 2) is the genus part.

## 4. Where the dictionary places this (section 29)

Over F_q[t] the window has two parameters: the degree n (fixed) and the field F_{q^r} (enlarged). Base change keeps the
whole combinatorics (n, G, the equations) and only enlarges the coefficient field; the counts over all F_{q^r} are the
zeta function of a fixed variety over F_q, and the Weil conjectures make them a finite exponential sum. Over Z there is one
parameter: the window (p, p + h] moves along one line; there is no operation that keeps "the equations" fixed and changes
the "field". The nearest Z-side constructions do not have the property: windows with fixed top digits in base b,
{N : floor(N/b^k) = M}, are ordinary windows of length b^k (a different M for every window, nothing shared); shifting the
window p -> p + h changes the lattice hull locally at every shell row (section 45), so nothing is "the same variety". The
F_q[t] polylog result is therefore a statement about a fibre structure (a dimension-k variety over a tiny field, read over
its extensions) that Z lacks; in the dictionary it sits on the valuation side, as the extreme case of "uniform fibres":
the extension counts are rigid (finitely many eigenvalues), the Z fibres are only uniform in the mean (section 29).
Consequence for the plan: rung E's cost is reached in F_q[t] for a measure-zero family of windows (those defined over
the small field), by the Weil conjectures; it says nothing about generic windows over F_{q^r} (section 27's cost
min(h, q^L, q^m) stands for those) and nothing about Z.

## 5. What is new relative to section 35 (honest)

Section 35 computed #X_G(F_{2^r}) for r <= 13 and read the result as "the zeta function costs q^{rk} per count for r up to
2B + 1", which is the cost of the precomputation only. New here: (a) the observation that after 2B counts every larger r is
polylog, i.e. rung E's cost for the base-changed family; (b) the whole mod-2 tower (not only the near-divisor count) written
as point counts of varieties over F_q, so the window PARITY is an integer function of finitely many traces of Frobenius
powers (part 1, with the eta-weights and the per-element identity); (c) the registered verification at r = 14..20 (16/16);
(d) the remark that PP(W_r) itself is a recurrence sequence (Chebotarev), with the closed forms above; (e) the dictionary
statement of part 4. Classical: Grothendieck-Lefschetz, Weil, Chebotarev over function fields, Berlekamp-Massey; the
identity 2^omega = sum mu tau is Polymath 4's (2.1) transported to F_q[t] (section 22).
