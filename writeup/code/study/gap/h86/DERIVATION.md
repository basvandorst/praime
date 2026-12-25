# gapH86: integer-N transfer of the 3-d facet law (registered test)

Claim tested (FACET_THEOREMS_3D_25DEC.md, "Integer radii", last sentence): for the closed ball
x^2 + y^2 + z^2 <= N with integer N, the facet count f_2(N) averaged over N follows the real-radius law
f_2 = C_3 * 4 pi N^(3/4), C_3 = 0.4900 (finite-r values 0.480-0.490 at r = 30-1000).

## Method (proved criterion, exact arithmetic)
`facets_int.c` (from h50/facets.c): for every primitive v in Z^3 with |v|^2 <= V2max the lattice planes
<x, v> = m are the cosets m w + L_v; m0 = floor(sqrt(N |v|^2)) (integer sqrt) is the first plane meeting the
closed ball; a facet with outward normal v exists iff the first plane holding a point of the closed ball
(membership x^2 + y^2 + z^2 <= N in integers) holds 3 non-collinear points. Differences from h50: closed ball
(h50 used n2 < r^2 for real r, which is the open ball; lattice points on the sphere matter for integer N),
integer m0, and the 48-fold symmetry of the ball (signed permutations preserve Z^3 and the ball) used to
enumerate 0 <= a <= b <= c with orbit weights. Direction cutoff |v|^2 <= 100 sqrt(N), i.e. mu = sqrt(N)/|v|^2 >= 0.01;
at N = 1e6 the cutoffs 25 r, 50 r, 100 r give f_2 = 194756, 194996, 195044 (+0.15 %, +0.02 %), so the
cutoff error at 100 r is below 0.01 %.

Validation against `hull3_int.py` (scipy ConvexHull on the exact extreme-z surface points of the closed
ball, triangles merged by exact primitive normal and offset): N = 200: 350 = 350; N = 500: 722 = 722;
N = 1000: 1082 = 1082. Exact match 3/3 (clause 1). f-vectors (f0, f1, f2): (276, 624, 350), (600, 1320, 722),
(1008, 2088, 1082).

Cost: 0.13 s at N = 1e6 (V2max = 25 000), 0.5 s at N = 1e7 (V2max = 79 000), about 4 s at N = 1e7 with
V2max = 316 000; the whole registered run took about 5 minutes.

## Registered clauses (PREDICTION.txt, sha256 d380e60e..., 18:14:36 UTC, before the run)
Random N from numpy default_rng(86); ratio = f_2(N) / (4 pi N^(3/4)).

| clause | statement | result | pass |
|---|---|---|---|
| 1 | per-direction = Qhull at N = 200, 500, 1000 | 350, 722, 1082 all equal | pass |
| 2 | mean ratio over 40 N in [1e6, 1.1e6] in [0.46, 0.52] | 0.49054, sd 0.01104, se 0.00175 | pass |
| 3 | mean ratio over 40 N in [1e7, 1.1e7] in [0.46, 0.52] | 0.49006, sd 0.00506, se 0.00080 | pass |
| 4 | r_3(N) = 0 vs r_3(N) > 0 (20 each, [1e6, 1.1e6]) within 3 % | 0.49129 +- 0.00229 vs 0.49296 +- 0.00254, diff -0.34 % | pass |
| 5 | 10 perfect squares r = 1000..1045 within 5 % of clause 2 | 0.48605 +- 0.00341, diff -0.91 % | pass |

5 of 5. Individual square ratios: 0.4908, 0.4983, 0.4818, 0.4927, 0.4713, 0.4667, 0.4870, 0.4905, 0.4820, 0.4994.

## Reading
- The integer-N average equals the real-radius constant: 0.4905 +- 0.0018 at r ~ 1000 and 0.4901 +- 0.0008
  at r ~ 3162 against C_3 = 0.4900 +- 0.0004 (section 95). The N-to-N scatter falls from 0.011 to 0.005
  (factor 2.2 for r x 3.16), as expected from the single-radius fluctuation.
- Lattice points on the sphere (r_3(N) > 0, about 5/6 of all N) make no measurable difference: -0.34 % +- 0.7 %.
- Perfect squares (integer radius, Pythagorean directions frozen) show a deficit of -0.9 % +- 0.8 %, i.e.
  not significant at this size; the plane's integer-radius deficit (section 93) was an (R, H)-dependent
  -0.02 relative at much larger radii. A larger run (100 squares at r ~ 3000) would be needed to resolve it.
- Labels: criterion proved and verified; constants computed; the transfer claim passes its registered test
  (computed, not proved: the manuscript's argument is the N-type step |v|/(2r) << 1 of the depth phase).

## Files
facets_int.c, facets_int (binary), hull3_int.py, run.py, run_out.txt, results.json, PREDICTION.txt,
REGISTERED.sha256, and the unchanged h50 copies facets.c, hull3.py.
