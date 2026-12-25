# gapH23: can Li-type edge factoring be applied to the window (two hyperbolas at once)?

Clock: 11:44-11:50 UTC, 25 Dec 2026. Fork, scratch only. Loops 321-322 used.

## 1. Status of Li 2026 in this repo (recalled / unsure)

The repo holds only the abstract (gate/GATE2.md, GATE3.md): "Computing the divisor summatory function in N^(9/28+o(1))",
randomised, analytic; credits the first N^(1/3+o(1)) to Polymath and the O(N^(1/3))-time O(log N)-space algorithm to Sladkey;
remarks "R = 3 cannot improve on 1/3 by this scheme". No copy under references/web. The description "long edges = good rational
approximations; a Voronoi-type/B-process transform over blocks of edges; factoring edge-length-type integers" is the parent's
reading (section 38) and I cannot confirm it from a primary source: **recalled / unsure**. Everything below that needs Li is
therefore conditional and framed on the well-defined model problem.

## 2. Model problem and a proved locality statement

Point sets: S_Y = {(a, b) integer : a in (z, A], ab > Y}. The lower hull H(Y) of S_Y is the object every hull walk computes.

**Lemma 1 (proved).** S_{p+h} = S_p minus the bottom points (a, floor(p/a)+1) of the shell rows {a : floor((p+h)/a) > floor(p/a)}
= {a : (p mod a) + h >= a} (section 34's identity; checked by plain integers at 1e6..1e12, `check.py`).
Proof: for a > h the floors differ by at most 1, and they differ exactly when the bottom point above p lies on or below p + h.

**Lemma 2 (proved).** Removing a point v from a finite set S changes the lower hull only on the arc between the two hull
neighbours of v, and only if v is a vertex of H(S). Proof: a non-vertex removed leaves every supporting line intact; if v is
a vertex with neighbours u, w, then u and w are extreme in S and remain extreme in S \ {v} (hull of a subset lies inside the
hull), so H(S \ {v}) coincides with H(S) outside the arc (u, w), where it becomes the lower hull of the points of S strictly
between u and w in a-coordinate.

Hence (derived): H(p+h) = H(p) with one local re-routing per shell row that is a vertex of H(p), and no change elsewhere.
The difference D(p+h) - D(p) over the band is exactly the number of shell rows: the information "where do the two hulls
disagree" and "what is the window count" are the same information. A method that finds the disagreements without walking
would be the window count itself; the hull of p+h "knows" the shell rows only as its deviations.

## 3. Measured (walk polygon = Sladkey-type successive approximation, as the pilot defined it; registered 6/6)

Registered before the 1e9/1e10/1e12 runs: PREDICTION.txt, sha256 cef27566..., 11:47:00 UTC.

| x | h | shell rows | shell rows that are vertices | identical fraction | differing edges per shell row | clusters |
|---|---|---|---|---|---|---|
| 1e8 | 20 | 21 | 21 | 0.922 | 4.14 | 20 |
| 1e9 | 20 | 48 | 48 | 0.928 | 4.27 | 40 |
| 1e10 | 20 | 36 | 36 | 0.978 | 4.19 | 32 |
| 1e12 | 20 | 44 | 44 | 0.9948 | 4.48 | 44 |
| 1e8 | 1000 | 1582 | 545 | 0.000 | - | 1 |
| 1e10 | 1000 | 2136 | 1898 | 0.188 | 2.66 | 331 |

P1 (0.978 in [0.93, 0.98]) pass; P2 (4.19 in [3, 6]) pass; P3 (100 % >= 95 %) pass; P4 (32 clusters vs 36 rows, 11 % < 30 %) pass;
P5 (0.188 < 0.30) pass; P6 (0.9948 in [0.96, 0.995]) pass. 6/6.

The walk polygon has 10-12 % more vertices than the exact lower hull (`check.py`: 568 vs 508 at 1e8, 19329 vs 17128 at 1e12):
Sladkey's polygon is an inner approximation, not the hull. The same comparison on the EXACT hull (`hullcmp_exact.py`, monotone
chain on the column-minimal points, post-registration) gives the same picture: identical fraction 0.919, 0.929, 0.978, 0.9949 at
1e8..1e12 (h = 20); 3.73-3.93 differing edges per shell row; clusters 20/21, 40/48, 32/36, 44/44; every shell row a vertex;
h = 1000: 0, 0.002, 0.193, 0.758 (the last at 1e12 where 2 p^(1/3) = 20000 >> h). Rule (computed): the two hulls agree except at
about 4 edges around each shell row (re-routings reach up to 17-80 columns at 1e10-1e12), and all shell rows are vertices as long
as h is well below the vertex strip width 2 p^(1/3) (Balog-Barany); for h above that width the hulls share nothing.

## 4. Would a block transform pay the h-dependence once? (derived)

Any method of the Voronoi/B-process type evaluates Sigma_a floor(Y/a) over a block of a's as a main term plus a dual sum whose
terms depend on Y through phases of the form e(m Y / a) (or psi(Y/a) Fourier modes). For the window one needs the difference at
Y = p and Y = p + h: term by term the dual sums differ by the factor e(m h / a) - 1, which is small only for m << a/h; the NUMBER
of dual terms (set by the block length and Y/a^3) is unchanged, so the window costs two full evaluations of the band. The
h-dependence does not reduce the band cost under any block transform; it only reduces the rows s > sqrt(h) of the tower
(section 32), which is already in the x^(1/3) h^(1/6) law.

Conditional theorem (derived, conditional on Li 2026 as stated in its abstract: D(Y) in Y^(9/28+o(1)), randomised):
replace the hull by Li in every row of the section-32 tower. Rows s <= sqrt(h) cost Sigma (x/s^2)^(9/28) ~ x^(9/28) h^(5/28);
rows s > sqrt(h) cost Sigma (h/s^2)(x/s^2)^(9/28) ~ x^(9/28) h^(5/28) as well. So

  PP(p, p+h] mod 2 in x^(9/28+o(1)) h^(5/28)   (randomised, conditional on Li),

and the next-prime locator's query exponent is 9/28. Note the h-exponent: with row cost theta the tower gives h^((1-2 theta)/2):
1/6 at theta = 1/3, 5/28 at theta = 9/28 (the brief's h^(1/6) was for theta = 1/3 only). Not verified: Li's algorithm has not
been implemented or read here.

## 5. The sub-problem, stated precisely

Along a hull edge from vertex (a, b) with direction (dx, dy) the residuals of the lattice points on it are
r_j = (ab - p) + j (a dy - b dx) - j^2 dx dy, a quadratic in j (proved by expansion); an edge carries a shell point iff r_j in (0, h]
for some integer j in its range: O(1) per edge. Across edges (a, b, dx, dy) evolve by the Stern-Brocot process on the slope p/a^2.
"Find the first a below A with (-p) mod a < h" = "find the first edge whose quadratic hits (0, h]" = find the first vertex of H(p)
with residual <= h. Bulk comparison of the two walks is therefore the problem: predicting, without visiting the edges, which edge
first has a vertex in the strip 0 < ab - p <= h. A Li-type method (if it is a block transform) computes the COUNT of points under
the curve over many edges at once but not the LOCATION of a vertex in a given residual strip; the open sub-problem is a
"strip-filtered vertex listing": list the vertices of H(p) with residual <= h in time below the number of edges. No tool for it is
known to me; a positive answer would give the window count in the number of shell rows times polylog.

Classical: Sladkey/Polymath hull walk; Balog-Barany vertex strip; Voronoi/B-process; Li's abstract. Ours: Lemmas 1-2 for the window,
the measured 4-edges-per-shell-row rule with registration, the h-exponent correction 5/28, the strip-filtered listing statement.
