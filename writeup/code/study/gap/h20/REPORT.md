# H20 REPORT (loops 305-312), 11:43 UTC

Task: near-divisor count N(p,h;z,A) attacked three ways; scratch only, no git.

Part 1 (FT = hull): proved the divided-difference lemma for g(a) = ceil(p/a): three shell rows spanning D with
D^3 p/(4a^3) + 2hD/a < 1 are collinear (0 violations, 191 forced triples). The FT block scale (4a^3/p)^(1/3) is the
hull-edge scale; true hull vertices / int (p/a^3)^(1/3) da = 0.74-0.79 constant from 1e8 to 1e14 (0.78 at 1e12, 1e14);
the walk's step count grows by a logarithm (steps/vertex 3.6 -> 4.1), which made registered P1 fail (3.06, 3.23 vs [2.6,3.0]).
Edges per shell row at h=20: 2482 (1e12), 2726 (1e14). The x^(1/3) is the count of empty blocks visited.

Part 2 (linearisation): exact identity f = tangent + eps, eps = p(a-a0)^2/(a a0^2); wrong rows per block = sum_j min(kappa j^2, 1)
registered and measured 0.993-1.001 at L = 0.5..4 x^(1/6) (1e12, 400 blocks each); exactly-linear blocks have length ~2.3 x^(1/6),
so the Euclid floor-sum route has the hull's x^(1/3). Shell-indicator mismatch law 2 min(eps, h/a): measured 0.97-1.07 at h=1000.
The linearised count has O(1) error on blocks of length a/(2h) (only 2h ln(A/z) blocks!) but locating the errors is the thin-shell count
along the parabola with eps'' = f'': the problem in affine disguise (section 38 again). Finding shell rows = finding the hull of Y=p
without walking it = computing D(Y) below Y^(1/3) (Li's edge factoring is the only known step). Bulk edge-skipping via Stern-Brocot: refuted
(directions carry p/a^2, not p mod a).

Part 3 (per-number arithmetic): deterministic factoring is per number: PS/CHN x^(1/4), Hittmeir x^(2/9), Harvey x^(1/5) (verified:
Math. Comp. 2018, 2021, 2022). Table: primality tests h polylog; Harvey h x^(1/5); lattice x^(1/3) h^(1/6); crossover h = x^(4/25).
Batched PS: implemented (Kronecker polynomial arithmetic, product/remainder trees, self-test 0/60 failures). CRT batching costs the
same bit-work as h separate runs (measured ratio 0.88; wall time worse); shared integer block products cost x^(1/2) (M blocks of M log x bits) -
the brief's h-independence claim is REFUTED (derived and measured; bit-work ratio h=100/h=20 = 5.00). Measured at 1e12/1e14:
hull 0.17/0.90 s; PS per number 0.064/0.25 s -> factoring wins only for h <= 2-3; lattice vs AKS: x^(1/3) vs polylog for the next gap.
Checks: 8 runs x 3 methods against brute force, 0 failures (P6).

Registration: 5 of 7 clauses passed (P1 and P7 at 1e14 failed by the same Stern-Brocot logarithm in the step count).

Next sub-problem: the shell rows are the lattice points on the lower hull of Y=p within h/a of the curve; a method that lists hull vertices
of a hyperbola without walking them (Li-type edge factoring on the band, randomised x^(9/28)) is the only known step below x^(1/3).
Classical: FT lemma, Lenstra/CHN, PS, Hittmeir/Harvey. Ours: the identification FT blocks = hull edges with the constant 0.78 measured,
the linearisation laws (registered), the mismatch law for the shell indicator, the refutation of batching.

Sources: https://doi.org/10.1090/mcom/3658 (Harvey, exponent 1/5), https://arxiv.org/abs/2010.05450, https://arxiv.org/abs/2105.11105 (Harvey-Hittmeir log-log speedup).
Files: /tmp/claude-1000/s/369893850648/scratchpad/gapH20/ (DERIVATION.md, PREDICTION.txt/.sha, ps.py, compare.py, ft_stats.py, verts.py, lin_test.py, lin_shell.py, walk.py, outputs).
