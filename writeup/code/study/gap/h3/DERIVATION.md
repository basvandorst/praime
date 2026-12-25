# F_q[t] twin of the parity shortcut (fork gapH3, loops 238-241, 25 Dec 2026, 10:29-10:37 UTC)

Setting: monic f of degree n over F_q; window = class c in G_m = top m coefficients (f_{n-1}, ..., f_{n-m});
size h = q^k, k = n - m. Classes multiply (rev(ab) = rev(a) rev(b) mod t^{m+1}).

## 1. Identities (proved; checked by run1.py: q = 2, n <= 9, all m, all classes: 1004 checks, 0 failures;
##    q = 3, n <= 6: 537 checks, 0 failures)

- P(c) := #{ordered coprime (a, b), deg a + deg b = n, ab in c} = sum_{f in c} 2^omega(f)  (each f has 2^omega
  coprime ordered factorisations).  2^omega mod 4 = 2 iff omega = 1, else 0 (n >= 1), so
  #{prime powers in c} ≡ P(c)/2 (mod 2).
- U_cop(c, N) := P/2 = unordered coprime pairs (a != b automatic for N >= 1). U_all(c, N) := (D(c, N) - diag(c, N))/2,
  D = all ordered pairs with class(ab) = c, diag = #{a : class(a)^2 = c, 2 deg a = N} = perfect squares in the class.
  Exact Moebius: U_cop(c, n) = sum_{e monic} mu(e) U_all(c e^{-2}, n - 2 deg e)  (gcd pulled out; halving commutes).
- mod 2 tower (mu ≡ |mu| = sum_{g^2 | e} mu(g), iterated): U_cop(c, n) ≡ sum over all monic tuples (h, r_2, r_3, ...)
  of U_all(c h^{-2} r_2^{-4} r_3^{-8} ..., n - 2 deg h - 4 deg r_2 - 8 deg r_3 - ...)  (mod 2). No Moebius value left.
- Irreducibles from prime powers by the lower degrees (class(P^e) = class(P)^e), as in the repo.
- sum_{f in c} d(f) = D(c, n) ≡ #squares in c (mod 2)  (d(f) odd iff f square). So D mod 2 is trivial and the
  parity of the irreducible count needs D(c, N) mod 4, i.e. the pair count to within a multiple of 4.

## 2. Uniform fibres (proved; checked for every case run)
If j >= m the class of a monic a of degree j is uniform over G_m (fibres q^{j-m}); so for j >= m or n - j >= m,
D_j(c) := #{(a, b): deg a = j, deg b = n - j, class(ab) = c} = q^{n-m} = h, independent of c.
The non-uniform core is k < j < m: it exists only for m > n/2 (window below the square root).
Mean of D_j over c is h exactly (q^j q^{n-j} pairs over q^m classes).

## 3. Near-divisor form of the core (proved; checked on 12 classes per case, every j, all 25 cases: 0 failures)
For k < j < m and any g in the class: D_j(c) = #{a monic, deg a = j : deg(g mod a) < k}.
Proof: ab in c <=> deg(ab - g) < k <=> g = ab + rho with deg rho < k; given a, rho = g mod a and b = (g - rho)/a
is monic of degree n - j; adding to g a polynomial of degree < k changes g mod a by it. This is the exact twin of the
Z shell count #{a : x mod a < h} of GAP_25DEC.md section 4 (the hull vertices in the shell), with floor(x/a)
replaced by the quotient and {x/a} by the remainder. For k = 0 it is the number of divisors of degree j.

## 4. Structure of the core (computed; run2.py, run3.py, run4.py; second route check.py)
- Variance law (exact in all 25 cases, q = 2, 3, 5): Var_c D_j(c) = h (1 - 1/q) min(j - k, m - j).
- Depth 1 (m = n/2 + 1, j = n/2): three values. k even: D = h on classes that contain a perfect square,
  h(1 +- 1/q) in equal numbers on the others (q = 3, 5; q = 2 likewise). k odd: D = h(1 + (q-1)/q^2) on square classes,
  h(1 - 1/q^2) on the others, frequencies 1 : q - 1 (q = 3, n = 8; q = 7, n = 4). Gauss-sum pattern.
  Reason (derived, q odd): ab = ((a+b)^2 - (a-b)^2)/4, so pairs of equal degree in the class are representations of
  the top coefficients by the form u^2 - v^2: a quadratic-form count. This is the F_q[t] twin of the repo's 10d
  ("dual squares"). The depth-1 core is therefore computable in poly(n) time.
- Depth >= 2: the vector (D_j(c))_j is NOT a function of (its value on the parent class at level m - 1, #squares):
  ambiguous in every case tested (run4.py). No digit-by-digit recursion of that form.
- D(c) is constant on affine orbits (t -> lambda t + beta acts on the top coefficients alone; proved) and takes far
  fewer values than there are orbits (q = 2, n = 10, m = 9: 23 values on 272 orbits).

## 5. Cost law and verdict
- Harmonic-analytic route: D_j(c) is a convolution of two class histograms on G_m: q^m operations (FFT q^m m), the
  x/h wall. Near-divisor route: q^j per j, about q^{m-1}: the same wall. Enumerating the window: h poly(n), the sieve.
- What the Z hull uses: "ab <= Y" is a region (an inequality in an ordered ring), the window is a difference of two
  regions, and convexity turns the count into O(Y^{1/3}) hull edges. In F_q[t] the window is a coset of a subgroup
  and "deg = n" is uniform: there is no region and no convexity. What replaces it, partly: multiplication by a fixed
  polynomial is F_q-linear, so for pairs of equal degree the window condition is a quadratic-form count (depth 1,
  cheap). At depth d the fluctuation is a sum of d such units (variance law) but no recursion was found.
- Swan: parity of omega(f) is local (discriminant) and cheap per f; the window parity of the prime COUNT needs
  sum d(f) mod 4, i.e. the pair count, which is not local.
- Obstacle: the core pair count below the square root costs min(h, q^m) on every route tried. Assumptions:
  (i) counts read class by class or character by character; (ii) depth >= 2 has no recursion. To break next:
  derive the depth-d count as a quadratic-form count in more variables (u^2 - v^2 with degree constraints on
  u - v) and look for a Gauss-sum evaluation; the variance law h(1-1/q)d says d independent quadratic units.

Classical: Hayes short intervals, Swan, Gauss sums for quadratic forms over F_q, the hyperbola method over Z.
Ours (no prior-art search): the mod-2 tower in F_q[t], the uniform-fibre split, the near-divisor form, the variance
law, the depth-1 three-value law and its u^2 - v^2 reading.
