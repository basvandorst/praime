# Rung D tested: how many zeros locate the next prime (loops 198-199, fork gapD1, 25 Dec 2026)

## 1. Identity (classical: Weil explicit formula; checked numerically)

Test function g(u) = G_s(u - L) + G_s(u + L), G_s the unit-mass Gaussian of standard deviation s, L = ln y.
Its transform is h(r) = 2 cos(rL) exp(-s^2 r^2 / 2). The explicit formula gives

    A_s(y) := sum_n Lambda(n) n^(-1/2) G_s(ln n - L)
            = 2 cosh(L/2) e^(s^2/8) - 2 sum_{gamma>0} cos(gamma L) e^(-s^2 gamma^2/2) - y^(-1/2) + O(y^(-5/2)).

(the last terms are the archimedean part; the value -y^(-1/2) is read off numerically: differences 0.0316,
0.0100, 0.0058 at y = 1000, 10007, 30011, equal to y^(-1/2) to 3 digits; t0.py.)
Normalised: B(y) = A_s(y) sqrt(y) s sqrt(2 pi) / ln y = sum over prime powers n = q^k of (1/k) exp(-(n - y)^2 / (2 w^2)),
w = s y the width of the kernel in x. Each prime is a bump of height 1 and width w.

## 2. Truncation (derived)

Zeros above T enter with weight exp(-s^2 gamma^2/2). Their sum is at most
(2 ln T / pi) exp(-kappa^2/2) / (s kappa), kappa = s T, and in B (random phases) about
sqrt(w ln T / kappa) exp(-kappa^2/2) / ln y. So the truncation is harmless once kappa = s T is 2.5 to 3,
whatever x: T = kappa / s = kappa x / w.            (*)
The error does NOT carry a factor h (window length): the plan's "h T^-1 log^2 p" is wrong. The truncated sum is the
prime measure convolved with a kernel of width w = kappa x / T in x; a window is seen only to that resolution.
(Same statement without smoothing: psi(x) truncated at T has error x ln^2 x / T; differences over a window of
length h do not cancel it because the error oscillates at frequency T in ln x, period 2 pi x / T in x.)

## 3. What width is needed (derived; constants measured)

(a) ALL: every odd candidate n in (p, p_next + 2] decided, |B(n) - 1_prime(n)| < 1/2. A prime at distance 2
contributes exp(-2/w^2) to its neighbour: below 1/2 iff w < sqrt(2/ln 2) = 1.70. With twins on both sides a little
less. So w_ALL = 1.6-1.7 and  T_ALL = kappa x / 1.7 = 1.5 x for kappa = 2.5  (measured 1.64-1.68 x on a grid of ratio 1.12),
independent of the gap. Number of zeros (T/2pi) ln(T/2pi e): about 0.24 x ln x.
An exact window count is the same problem at the two window ends (a prime within w of an end is counted fractionally):
w below the distance from the ends to the nearest prime power, at best w ~ 1, T ~ x.

(b) LOC: only the position of the first bump after p (the bumps of the primes <= p are known and subtracted).
An isolated Gaussian bump has its maximum at the prime for every w; what moves the maximum is the NEXT prime
p_next + g2: the two bumps merge when w > g2/2 roughly. So w_LOC ~ g2 / c and T_LOC = kappa c x / g2:
measured T_LOC g2 / x = 5.9 (median; c = 2.4 at kappa = 2.5), with a floor T = 0.35 x for large g2 set by the
decision tolerance of the peak rule (peak curvature 1/w^2 against a tolerance 0.05: w < 6.2).
The gap g itself does not enter (exponent 0.03 +- noise): p is known.
LOC is not a certificate: it assumes the first bump is one prime. A pair (q, q+2) and wider patterns give the same
bump up to O(1/w^2); a certificate is ALL.

(c) The plan's law T >> g ln^2 p: at x = 2e5 it gives T about 1200; measured: at T = 74000 (0.37 x) only 6 of 50
primes are located and none certified.

## 4. Corrected rung D sentence

Given the zeros to height T = 1.5 x (about 0.24 x ln x zeros) the next gap after p ~ x is certified from the smoothed
explicit formula; with T = 6 x / g2 it is located without certificate. Cost: Odlyzko-Schonhage T^(1+o(1)) for the
zeros plus T per evaluation point, so x^(1+o(1)): worse than the parity engine (x^(5/12) per query, about ln x
queries) and than Lagarias-Odlyzko (x^(1/2+eps): kernel of width x^(1/2), T = x^(1/2), the edges repaired by sieving
x^(1/2) integers). No regime where the zeros win: a large gap lowers nothing in ALL, and in LOC only the gap after
the next prime helps.

## 5. Obstacle, its assumptions, what to break next

Obstacle: resolution w in x costs frequency x/w, i.e. (x/w) ln x zeros. Assumptions:
1. the band-limited sum S(L) = sum_{gamma <= T} cos(gamma L) is evaluated zero by zero. But S is a smoothed
   -zeta'/zeta on the critical line seen at "time" L = ln y: by the explicit formula in the other direction it is a
   sum over prime powers n <= e^(something)... the dual sum has length ~ T = x/w again (it IS the smoothed prime sum).
   An approximate functional equation for sum_gamma e^(i gamma L) with L near ln T (the Landau-Gonek regime, where
   the sum is -T Lambda(n)/(2 pi) at prime powers) would be the object to compute in o(T).
2. the kernel is a single bump. Lagarias-Odlyzko break this: wide kernel plus exact local correction. The correction
   is a sieve of the window ends; replacing it by parity queries (cost x^(5/12) each, O(1) of them per end) gives a
   hybrid: zeros to T = x^(1/2+eps) for the bulk, lattice parities for the ends. That bounds, without any sieve, the
   exact count pi(y) - pi(p) only mod 2 per query, so it does not yet beat the parity engine alone.
3. one L-function. The window (p, p+h] can be cut out by characters mod a smooth q ~ x/h instead of by height:
   primes in a residue class... that is the Legendre/Gauss dual of rung C(ii), with q ~ x/h characters: same budget.
All three say the same thing: time-bandwidth product x/h. A route below it must use arithmetic structure of the
window, not Fourier resolution.

Labels: section 1 classical + checked; 2 derived; 3 derived, constants measured and registered (PREDICTION.txt);
4 follows; 5 heuristic.
