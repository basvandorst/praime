# Slicings of the 3-d window set S_W (loops 377-379, hand-off, 25 Dec 2026, 12:16 UTC)

S_W = {(s, a, b) : s squarefree, a < b, s^2 a b in W}, W = (p, p+h], x ~ p. By section 32,
#S_W == PP(W) (mod 2) (mu(s) == 1 mod 2 for squarefree s). Check: `check.py`, 12 random windows at
p ~ 1e5, h in {1, 5, 20, 50}: the three counts (by n, by s, by a) agree and have the parity of the
prime-power count, 0 failures (`check_out.txt`).

## 1. The sliced hull model

An evaluation of #S_W mod 2 chooses one coordinate c (or a product of coordinates), and for each value
of c evaluates the 2-d count of the fibre. Fibres with at least two lattice points of the shell are
counted by a hull walk at cost Theta(affine perimeter) (section 38, 54); fibres with 0 or 1 points
("0/1 rows") are not walked but must be LOCATED, by range counts over c (bisection), each range count
being itself a 2-d hull count of the swapped order. Cost = sum over dense rows of Omega(row) +
(number of nonzero 0/1 rows) x log x (cost of one range count).

Range-count cost for a coordinate entering with exponent e (c^e * rest in W): the swapped curve is
m = Y / c^e, m'' = e(e+1) Y c^(-e-2), affine perimeter from c = r1:
  Omega_e(r1) = (e(e+1) Y)^(1/3) * int_{r1}^inf c^(-(e+2)/3) dc
  = (e(e+1)Y)^(1/3) * 3/(e-1) * r1^((1-e)/3)   for e >= 2;   = (2Y)^(1/3) ln(sqrt Y / r1)  for e = 1.
(proved: affine perimeter of a graph is int |f''|^(1/3) dx; the integrals are elementary.)
So locating 0/1 rows is cheap only for coordinates with exponent e >= 2 (the tail converges);
for a linear coordinate every range count costs the full x^(1/3) of the hyperbola band.

## 2. The slicings

(i) By s (section 32, exponent e = 2). Dense rows s <= sqrt h: each a D_half difference on the hyperbola
at scale x/s^2: Omega = (2x/s^2)^(1/3) ln(...), two endpoints: 2 sum_{s<=sqrt h, sqfree} (x/s^2)^(1/3)
~ x^(1/3) h^(1/6) (sum s^(-2/3) ~ 3 h^(1/6)). 0/1 rows: about sqrt h of them nonzero (h/s^2 each),
those with s <= x^(1/4) are found by the floors directly (an O(x^(1/4)) scan, trivial ops), those above
x^(1/4) by bisection with T = range count on m = Y/s^2 from r1 = x^(1/4): Omega_2(x^(1/4)) =
3 (6Y)^(1/3) x^(-1/12) = 3 * 6^(1/3) x^(1/4) (this is the x^(1/4) of winpar.py), log x calls per row.
Total: C_s = 2 sum_{s<=sqrt h} (x/s^2)^(1/3) + sqrt h x^(1/4) log x.
At x = 1e12, h = 20 (affine units): dense 4.2e4 (s = 1, 2, 3), location <= 8.9e4 (upper bound; in
practice far fewer T calls since few rows exceed x^(1/4) at h = 20). Measured ops in section 32:
1.48e6 (the hull walk's step count carries the log factor and the constant 6 ops per vertex).

(ii) By a (the smaller linear coordinate, e = 1). Fibre a: #{(s, b) : s sqfree, b > a, s^2 b in W/a},
W/a = the window numbers divisible by a, |W/a| = floor(h/a) or so. For a <= h the fibre is a 2-d shell
count under b = (Y/a)/s^2 (e = 2 in s) with the squarefree condition on s handled by a Mobius tower in d
with its own window filter (rows d with d^2 > h/a are 0/1): Omega_a ~ 2 * 3 * 6^(1/3) (Y/a)^(1/3) *
(h/a)^(1/6) = 10.9 (x/a)^(1/3) (h/a)^(1/6) (the factor 3 * 6^(1/3) = 5.45 is int_1^inf (6)^(1/3) s^(-4/3) ds).
Sum over a <= h: ~ 21.8 x^(1/3) h^(2/3). For a > h the fibre is 0/1 (at most one n in W divisible by a
... more precisely at most one m = n/a, and then at most a few (s, b)), nonzero iff a | some n in W: the
near-divisor set of section 34; locating them by range counts over a costs Omega_1(h) = (2x)^(1/3)
ln(sqrt x / h) per call: the hyperbola band hull, x^(1/3). Total C_a >= 21.8 x^(1/3) h^(2/3) + (2x)^(1/3)
ln(sqrt x/h) * log. At 1e12, h = 20: dense 1.36e6, location >= 1.4e5: 35 times the s-slicing.

(iii) By b (the larger linear coordinate, e = 1): rows b <= h cost like (ii) (x^(1/3) h^(2/3)); rows
b > h are 0/1, nonzero iff b | some n in W with b in (h, Y]: location by range counts over b up to Y:
the full hyperbola's hull, >= (2x)^(1/3) ln(sqrt x) per call, and the nonzero rows number ~ h ln x.
Worse than (ii).

(iv) By m = s^2 a (the "powerful part", mixed exponent): rows m <= h dense (few), rows m > h are 0/1,
nonzero iff m | n for some n in W with m = s^2 a of the right shape; m runs up to Y^(3/4); the range
count over m of #{b : m b in W} is a hyperbola band count in (m, b): e = 1: x^(1/3) per call. Location
dominates: >= x^(1/3) ln, with ~ h ln x nonzero rows to find: C_m >= h ln x * x^(1/3) / (bisection
sharing) ... at best x^(1/3) log^2: no better than (i) and without the h^(1/6) structure.

(v) Mixed: slice s <= S0 by s, the rest by a. The a-rows of the remainder still include the 0/1 rows a > h
(location at x^(1/3) per call, e = 1), so the mixture inherits (ii)'s location term. Within the dense part
the optimum of 3 x^(1/3) S0^(1/3) + 21.8 x^(1/3) h^(2/3) S0^(-1/3) is 16 x^(1/3) h^(1/3) > the pure
s-slicing's ~ 6 x^(1/3) h^(1/6) for h >= 2. No gain.

## 3. Theorem (sliced hull model)

Let the cost of an evaluation of #S_W mod 2 be sum over dense fibres of their affine perimeter plus
(number of nonzero 0/1 fibres) x (affine perimeter of one range count). Then for every choice of slicing
coordinate (s, a, b, s^2 a, or a mixture) the cost is at least c x^(1/3), and the minimum over slicings is
Theta(x^(1/3) h^(1/6)) + O(sqrt h x^(1/4) log x), attained by the s-slicing with the window filter, for
h <= x^(1/6) (where the first term dominates).
Proof sketch. (1) Lower bound x^(1/3) for every slicing: the fibre s = 1 of the s-slicing is the window
pair count, a direct divisor-pair encoding, Omega = Theta(x^(1/3)) (section 54 (iii), Balog-Barany); for
any other slicing coordinate, the pairs (a, b) with s = 1, ab in W, are distributed over 0/1 fibres
(a > h or b > h) whose location requires range counts over a linear coordinate, each costing Omega_1 =
(2x)^(1/3) ln(.) (Section 1), or over dense fibres whose perimeters sum to >= x^(1/3) h^(2/3) (ii). (2)
Upper bound: the s-slicing's cost formula (i). (3) Optimality of s among single coordinates: a and b have
exponent 1 (location at x^(1/3) per call plus dense x^(1/3) h^(2/3)); m has a dense part of O(1) rows but
its 0/1 rows are located over a linear coordinate (b or m itself enters linearly in the swapped count):
x^(1/3) per call with ~ h ln x rows; mixtures inherit the worst location term. QED (model).
Status: the model's cost assignments are the repo's (section 38: cost = affine perimeter, computed with a
derived constant in section 52; section 54: direct encodings). The exponent arithmetic is proved; the
constants (5.45, 21.8, 10.9) are derived from the affine-perimeter integrals.

Corollary (why the square coordinate is the one that helps): the dense part sum_{c<=h^(1/e)} (x/c^e)^(1/3)
= x^(1/3) sum c^(-e/3) is x^(1/3) h^(2/3) for e = 1, x^(1/3) h^(1/6) for e = 2, x^(1/3) ln h for e = 3,
x^(1/3) O(1) for e >= 4; and location is cheap iff e >= 2. The mod-3 tower (section 42) has only linear
coordinates: x^(1/3) h^(2/3) is its best slicing. A tower with a cube coordinate would cost x^(1/3) ln h,
but the x^(1/3) of the s = 1 (or c = 1) fibre never moves: the h-dependence is a side show, the floor is
the base fibre.

## 4. The 3-d hull alternative (no slicing)

`hull3d.py`: Pareto-maximal lattice points of {s^2 a b <= Y} (the hull vertices of a downward-closed set
are among them), Qhull convex hull, vertex count V3(Y):

| Y | Pareto points | V3 | V3 / Y^(1/2) | 2-d hull of ab <= Y (V2) |
|---|---|---|---|---|
| 1e4 | 757 | 435 | 4.35 | 90 |
| 1e5 | 2845 | 1342 | 4.24 | 218 |
| 1e6 | 10349 | 3811 | 3.81 | 530 |
| 1e7 | 36794 | 11242 | 3.56 | 1290 |
| 1e8 | 128746 | 31759 | 3.18 | - |

Local exponents of V3: 0.489, 0.453, 0.470, 0.451 (V2: 0.384-0.386 = 1/3 plus the log). V3 grows like
Y^(1/2) up to a slowly varying factor (V3 ln Y / Y^(1/2) = 49, 53, 57, 59), consistent with Barany-Larman
in dimension 3 (volume^(1/2); volume here ~ Y ln Y). A 3-d hull walk would cost Y^(0.45-0.5) >> Y^(1/3):
the unsliced hull is worse than every slicing. (Computed; the exponent 1/2 is the classical order.)

## 5. What the model excludes

Per-candidate arithmetic (AKS, factoring: section 41, 51); straight-line programs with data-dependent
floor denominators (no lower bound known, section 41); indirect encodings (regions whose lattice points
are not the divisor-pair shell, section 50-51); weighted combinations that cancel across fibres (the
model charges each fibre separately; a cancellation making a dense fibre's count unnecessary is not
excluded, but the s = 1 fibre's parity is needed in every slicing since it is the only fibre that sees
the squarefree window numbers... more precisely every n in W with mu(n)^2 = 1 contributes only through
s = 1); exponential-sum evaluations (equivalent to the hull, section 41).

Classical: the hyperbola method and its hull, Barany-Larman (dimension dependence), the affine perimeter
of graphs. Ours: the exponent rule for the dense sum and the location cost (e = 1 vs e >= 2), the slicing
theorem in the model, the 3-d hull measurement, the three-way check.
