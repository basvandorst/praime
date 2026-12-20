# THEORY_x36: fixed totals with two species, second order (agent X36, 2026-12-18, written before any data)

Notation: x33 RESULTS section 2 (cluster expansion, pinned orders), x16 THEORY sections 2, 3 (pair excess from the sum
rule, pair additivity), x34 (f, R, E, D, T3, T4, W1, L_W, Q_W; eps defined by sum_h E^2 = D(1+T3+T4-eps) + K_first W1).

## 1. The expansion
Grand-canonical ensemble = Hardy-Littlewood (HL): species a = 1 (primes), a = 2 (products of two primes above z,
z > x^(1/3), the only other z-rough numbers), densities rho_a, totals N_a in the window, C_ab = Cov_HL(N_a, N_b).
Canonical ensemble: the totals have a smaller covariance C'_ab (C' = 0 if exactly fixed). For any observable A
(Lebowitz-Percus-Verlet, two species)

    <A>_can = <A>_HL - (1/2) sum_ab (C - C')_ab d^2<A>_HL / dN_a dN_b + O(third cumulants x third derivatives).   (1)

First order, A = pair count R(h) = rho_1^2 S(h)(x-h): the correction is uniform in h; with the sum rule it is the
pair excess 2b/x of x16 (b = (gamma + log 2 pi)/2), and kappa = q/(q-1) in F_q[t] (x33 section 2, item 1). Pair
additivity (x16 section 3) puts C(k,2) of it on every k-point function: that is c_K, already inside X34's and X33's
bookkeeping.

## 2. Second order, A = sum_h E(h)^2
The HL value is D(1+T3+T4), homogeneous of degree 2 in the prime total at fixed weights (D = sum_h sum_n
Var(n) Var(n+h) is "trace squared"). Species 2 enters only through N_1 = N_R - N_2 (N_R = number of z-rough numbers;
each rough number is a prime or a species-2 number), so d^2 A/dN_a dN_b = +-2A/N_1^2 for all a, b and (1) gives

    delta A / A = - (Var_HL(N_1) - Var_can(N_1)) / N_1^2 = - kappa' / N_1,   kappa' <= 1.                          (2)

Splitting species 2 further (by its smaller prime factor p, by residue class, ...) changes nothing: only the
variance of the total N_1 enters. Equivalent statement in linear algebra: projecting m orthonormal modes out of
white noise on N_s sites lowers D by the relative amount 2m/N_s.
Numbers: x = 2^18 over Z: N_1 = 23000 primes, N_s = 131072 odd sites: (2) gives eps_P,literal <= 0.004 percent of D.
F_3[t], n = 9: I = 2186: <= 0.05 percent of Poisson (measured: 2.68). So:

  RESULT A (derived). A finite number of fixed totals, of however many species, gives eps = O(1/N_1): at most
  0.004 percent of D at x = 2^18 and 0.05 percent in F_3[t] at n = 9. The literal form of (P) ("the count of
  products of two large primes is a second fixed total") cannot make eps = 1.4 percent. This agrees with x33
  ("nothing of r_K is a zero-mode effect") and x34 (constraint on sum_h Q: relative 1/x).

  RESULT B (derived, same algebra). To take the fraction eps off D one must pin m = eps N_s/2 independent
  position-dependent linear modes: m = 917 at x = 2^18 (N_s = 131072), m = 264 of 19683 in F_3[t] at n = 9. So (P)
  can only be true as a statement about a pinned FAMILY of modes whose number grows like x, not about a total.
  I have no derivation of that family or of its size within the 15 minutes. (For scale: the counts of multiples
  of d in the window are fixed to O(1) for every d <= x; pi(sqrt x) = 97 at 2^18; squarefree d <= x made of primes
  in (z, sqrt x] are far more than 917. Which of them are independent after the linear part L_W is removed is the
  open point.)

## 3. How firmly are the totals fixed in a shifted window (known theorems / conjectures, used as the scale for (P))
Z: Var psi(y, y+x) = x (ln y - ln x) (Goldston-Montgomery, 1 < x < y), Poisson value x ln y: unpinned fraction
1 - theta, pinned fraction theta = ln x / ln y. F_q[t] (Keating-Rudnick, exact as q -> infinity; for N = n + 1 exact
for every q): Var(sum Lambda over f0 + {deg < n}) = q^n (N - n - 1), Poisson q^n N: pinned fraction 1 - (N-n-1)/N.
In particular at N = n + 1 the prime-power-weighted count is still exactly the same in every interval (and for
p not| N the q intervals are images of each other under t -> t + c). N = n and N = n + 1 are equally "pinned".

  FORM P' (phenomenological, NOT derived): eps is proportional to the pinned fraction:
      Z:      eps(k) = 1.40 theta_k,  theta_k = ln x / ln((k+1) x)     (theta_0 = 1 at the origin window)
      F_q[t]: phi(N) = phi(n) [1 - (N-n-1)/N].
  Sign: removing a pinned subspace can only LOWER the energy, so under (P) eps >= 0 and phi >= 0 everywhere,
  also in F_9[t].

## 4. (O), origin symmetry (X35's heuristic), what it says quantitatively
The boundary error at the left end cancels only when the left end is the centre of the reflection n -> -n. For
k >= 1 both ends of [kx, (k+1)x] are generic: eps(k) = 0 for every k >= 1 (no dependence on k). In F_q[t] every
modulus of degree <= n has EXACTLY q^(n - deg) multiples in every interval f0 + {deg < n}: there are no boundary
errors at any N, so the mechanism (O) predicts no deficit in F_q[t] at any N, including N = n. X33's phi = 0.0268
at N = n (q = 3) is therefore outside (O) already; the operational form of (O) for cycle 4 (given in the brief)
is "phi drops below a quarter at N = n + 1".
