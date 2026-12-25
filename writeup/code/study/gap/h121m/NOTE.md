# Accelerated hull walk: O(log Y) operations per vertex, measured (fork h121, hand-off, 25 Dec 2026, 23:15 UTC; recorded by the fork itself, reviewed by the main session)

Object: the lower convex hull of b+(x) = (x, floor(Y/x) + 1) over the band z < x <= A, A = isqrt(Y), z = floor(Y^(1/3)),
the chain the locator walks (Theorem D, GAP_25DEC.md sections 149-151).  Code: `accel_walk.py`.

## 1. Algorithm (derived)

At a vertex (x0, y0) a primitive direction (q, p), p >= 0, is *feasible* when (x0 + q)(y0 - p) >= Y + 1 and x0 + q <= A.
The next hull edge is the steepest feasible direction D*: every feasible direction gives a lattice point in the region,
which lies on or above the hull, so its slope is at most the edge slope; the edge direction itself is feasible.

Stern-Brocot descent with a bracket L (feasible) < R (infeasible), Farey neighbours, started cold at L = (1, 0), R = (0, 1):

- Mediant M = L + R.  If M is feasible the whole run L + kR, k = 1..k*, is tested at once: F(k) = (x0 + qL + k qR)(y0 - pL - k pR) - (Y + 1)
  is a concave quadratic in k with F(0) >= 0, so the feasible k form an interval from 0 and k* is read off one integer square root
  (exact: two guard comparisons after the floor).  Then L := L + k* R.
- If M is infeasible the run kL + R, k = 1, 2, ... is infeasible up to the first feasible k, again the root of a concave quadratic;
  then L := kL + R, R := (k-1)L + R.  No feasible k (within q <= A - x0): D* = L.
- Termination: qL + qR exceeds A - x0, or exceeds qmax(L) = the largest q for which a direction steeper than L can be feasible
  (a third quadratic), which bounds the denominator of any direction strictly between L and R.
- The edge is then extended by the largest k with (x0 + kq, y0 - kp) feasible (fourth quadratic).

Every run of equal partial quotient costs O(1); the number of runs is the number of partial quotients of the edge slope,
O(log Y).  This is the mechanism of Theorem 1.3 of Alcantara-Blanco-Criado-Santos (arXiv 2501.19193), implemented
independently from the statement.  `--unit` replaces each quadratic by a unit scan (the naive unit-mediant walk).

A "warm start" R = previous edge direction with L = (1, 0) is unsound: the pair is not a Farey pair, and the walk
returns wrong hulls (V = 12 at 1e6).  It is kept behind `--warm` only to document this.

## 2. Verification (computed)

`accel_walk.py 1e6 1e7 1e8 1e9 1e10 --check` compares the vertex list with the monotone-chain hull of all band points:

| Y | V_band | identical vertex list | vertices are b+(x) |
|---|---|---|---|
| 1e6 | 165 | yes | yes |
| 1e7 | 430 | yes | yes |
| 1e8 | 998 | yes | yes |
| 1e9 | 2460 | yes | yes |
| 1e10 | 6068 | yes | yes |

The counts agree with h115 (165, 430, 998, 2460, 6068, 33013 at 1e12).  The unit mode gives the same lists.

## 3. Cost (computed; `run_accel.txt`, `run_unit.txt`)

Weighted operation count: feasibility test 4, mediant update 2, quadratic with isqrt 25, unit step 4.

| Y | V_band | B_band | B/V | accel ops / vertex | time (s) | unit ops / vertex |
|---|---|---|---|---|---|---|
| 1e6 | 165 | 462 | 2.80 | 177.0 | 0.00 | 1893 |
| 1e7 | 430 | 1147 | 2.67 | 186.6 | 0.00 | 5220 |
| 1e8 | 998 | 3156 | 3.16 | 193.5 | 0.00 | 16211 |
| 1e9 | 2460 | 7582 | 3.08 | 201.8 | 0.01 | 46671 |
| 1e10 | 6068 | 17991 | 2.97 | 210.6 | 0.02 | 135380 |
| 1e11 | 14116 | 44712 | 3.17 | 218.1 | 0.06 | |
| 1e12 | 33013 | 105973 | 3.21 | 226.1 | 0.16 | |
| 1e13 | 77493 | 246345 | 3.18 | 233.9 | 0.39 | |
| 1e14 | 178237 | 585477 | 3.29 | 241.5 | 1.00 | |
| 1e15 | 412719 | 1369507 | 3.32 | 249.2 | 2.34 | |
| 1e16 | 945474 | 3195174 | 3.38 | 256.9 | 5.79 | |

Fit over 1e6-1e16: ops/vertex = 2.353 log2 Y + 132.0 (linear in log Y, as Theorem 1.3 states).  V_band / law
(0.692543 Y^(1/3) ln(A/z)) = 1.03-1.06 throughout.  Total cost of the band walk at Y = 1e16: 2.4e8 weighted
operations, 5.8 s in pure Python, i.e. Y^(1/3) (0.0025 log2^2 Y + 0.14 log2 Y) up to the vertex-law constant.

The naive unit-mediant walk grows like Y^(0.46) per vertex: it is dominated by the vertical run L + k(0, 1) at the
cold start, whose length is the edge slope ~ Y/x0^2, up to Y^(1/3) at the band's lower end.  This is NOT the
locator's unit-step walk (winpar.c keeps the previous direction and pays B, the lattice length, B/V = 2.7-3.4 above);
it only shows what the quadratic runs remove.

## 4. What this adds to Theorem D (derived)

Theorem D counted hull vertices.  With this walk the count becomes a measured operation count of our own code:
at every Y in the band, vertices x O(log Y) = Y^(1/3) log^2 Y operations (the hull bound 8.205 Y^(1/3)(log2 Y + 2)
times 2.35 log2 Y + 132), with no probabilistic input.  For the window parity at a prime p the per-window cost is
the same with p for Y, summed over the squarefree s up to p^(1/4) as in sections 149-151.  Exponent p^(1/3+o(1)) at
every prime, now run rather than cited.  Labels: algorithm derived (the steepest-feasible-direction characterisation
and the concave-quadratic runs are proved above), identity of vertex lists computed to 1e10, cost law computed to 1e16.

Not done: the warm start (would need the Stern-Brocot ancestor stack), and the window sum itself at a large prime.
