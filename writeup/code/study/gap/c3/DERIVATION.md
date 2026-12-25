# F_q[t] laboratory for the next irreducible from counts (rung C(iii), loops 206-207, fork gapC3)

x = q^n the norm, I(g, k) = {f monic, deg n, deg(f - g) < k}, h = q^k, m = n - k.

## 1. Exact objects

(a) (classical, Gauss) #irreducibles of degree n = (1/n) sum_{d|n} mu(n/d) q^d. Checked, q = 2 (n <= 12), 3 (n <= 8), 5 (n <= 6).

(b) (proved; this is Hayes's short-interval characters written in the group algebra) For monic f of degree d put
c(f) = t^d f(1/t) mod t^(m+1), an element of G_m = {1 + a_1 t + ... + a_m t^m}, |G_m| = q^m, a_i = f_{d-i}.
c is multiplicative on monics, and I(g, k) = {f : c(f) = c(g)}. In Z[G_m][[u]]:
  L(u) = sum_d A_d u^d,  A_d = sum_{deg f = d} [c(f)],  A_d = indicator of {a_{d+1} = ... = a_m = 0} for d < m,
  A_d = q^(d-m) * (sum of all group elements) for d >= m  (so each nontrivial character's L is a polynomial of degree <= m-1).
  u L'/L = sum_n Psi_n u^n,  Psi_n = sum_{deg f = n} Lambda(f)[c(f)]:   n A_n = sum_{j=1..n} Psi_j * A_{n-j}  (group convolution).
  Psi_n = sum_{d|n} d Frob_{n/d}(Pi_d),  Pi_d = sum_{P irreducible, deg d} [c(P)],  Frob_e the push-forward of a -> a^e.
The coefficient of [c(g)] in Pi_n is the number of irreducibles in I(g, k). The character formula is the Fourier transform of
this over G_m. No irreducibility test and no enumeration of polynomials enters: only A_d (written down) and convolutions.
Verified against enumeration: q = 2, n <= 12, m <= 11: 12258 intervals, 0 failures; q = 3, n <= 8, m <= 7: 8184, 0; q = 5,
n <= 6, m <= 4: 2525, 0 (verify.py). Independent bitmask check (check.py): 584 intervals, 0 mismatches.

(c) (proved) A lexicographic prefix {index < y} is a union of at most n(q-1) aligned blocks I(g, k), and one vector Pi_n at
modulus m = n - k gives every aligned block of size q^k and, by summing fibres, every coarser one. So the prefix count N(y)
costs one vector at k = tz(y) (trailing zero digits of y).

Cost of one vector at modulus m: n^2/2 group convolutions; naive q^(2m) each (lib.py), q^m * m with the FFT of G_m (derived,
not implemented). So N(y) costs (x/h) * poly(n), h = q^tz(y): the time-bandwidth wall of Z (T ~ x/w), here exact.

## 2. Locator

Next irreducible after f = the least y with N(y) > N(f + 1), found by galloping and bisection on round points (most trailing
zeros). locator.py (q = 2, oracle by enumeration, same query pattern): all outputs correct; see run_output.txt.
The last step always asks N at an odd y (h = 1), cost x: a count at resolution 1 is a test of one polynomial that costs x.
Cost per irreducible: 2.1 to 2.4 x (41-47 % of it at h = 1), 5 to 7 queries.

## 3. Hypotheses

H1 (refining k+1 -> k cheaper than a fresh sum): the characters of G_m are those of G_{m+1} trivial on the kernel; refining
adds (q-1) q^m new characters, each with its own L-polynomial: the increment costs (1 - 1/q) of a fresh computation
(derived). One block's q sub-counts still read all q^(m+1) characters. No saving.

H2 (Swan). mu(f) = (-1)^n chi_2(disc f) for q odd: 1089 polynomials, q = 3, degrees 2-6, 0 failures. The interval Moebius sum
is sum over the box of chi_2(disc(g + r)): a quadratic character sum of a polynomial of degree about n in k variables; no
closed form; evaluating it term by term is h discriminants (poly(n) each): cost h * poly(n), no x at all. So the Moebius
function on a short interval is LOCAL in F_q[t] (cost h poly), like a candidate test, and it is the parity of the number of
prime factors, not of the number of primes. The prime count mod 2 still needs sum 2^(omega-1), same as over Z.
Over Z: mu(n) is not a character of a polynomial in the digits of n (no discriminant, no derivative).

H3 (code sanity, Keating-Rudnick): Var of the Lambda-sum over I(g, k) vs q^k (n - k - 1). At m = 2 the ratio is exactly
1 - 1/q (0.500, 0.667, 0.800, 0.857 for q = 2, 3, 5, 7): only primitive characters carry a zero. For m >= 3 ratios 0.5-1.6,
tending to 1 only as q grows (as the theorem says). Every |Psi - mean| is below (m-1) q^(n/2) (RH bound), max ratio 0.67.

## 4. Verdict

In F_q[t], with the zeros finite and exact, the counting route to the next irreducible costs x * poly(n) per irreducible
(x/h * poly per count at resolution h, and the last count is at h = 1). Candidate testing costs gap * poly(n) = poly(n).
So F_q[t] shows no way under the x/h wall; it shows the wall is exact: a window of size h is one class of a group of order
x/h, and its count is a sum over all x/h characters.
Assumptions: (i) the count is read character by character (or by convolution on the whole group); (ii) the L-polynomials of
the x/h characters are unrelated. To break next: (ii): the L-polynomials of G_m come in a tower (m -> m+1) and are
characteristic polynomials of Frobenius on Artin-Schreier-Witt covers; a formula for sum_chi conj(chi)(a) psi(n, chi) for ONE
class a that does not expand over chi would be a point count on one fibre: # of irreducibles in I(g, k) = (1/n) #{points of
degree n on the variety "f in I(g,k), f(alpha) = 0"} + lower terms, i.e. counting alpha in F_{q^n} whose minimal polynomial
has prescribed top m coefficients = prescribed first m elementary symmetric functions of the conjugates (e_1 = trace, ...).
For m = 1 this is the trace count (closed form, cost poly(n)); for m = 2, 3 closed forms are known in the literature for
small q (prescribed two/three coefficients). The wall starts where the prescribed-coefficient count stops being closed-form.
