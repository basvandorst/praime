# Lab: beating exponent 1/5 (deterministic factoring)

## Round 1 (28 Nov 2026): rebuild Harvey's N^(1/5) algorithm, measure constants

Method (Harvey 2021, arXiv 2010.05450):
- Lehman: for N = pq with p >= sqrt(N/r) there are coprime a, b, ab <= r, with
  x = aq + bp in [ceil(sqrt(4abN)), ... + sqrt(N)/(4 r sqrt(ab))).
- alpha^(aq+bp) = alpha^(aN+b) (mod p). Baby steps alpha^i, i < m; giants
  alpha^(aN+b-x0-jm). Collision mod p is found by gcd(N, f(v)), f = prod (X - alpha^i).
- p < sqrt(N/r): Pollard-Strassen up to B = sqrt(N/r), cost ~2 sqrt(B) = 2 N^(1/5)/c^(1/4).

Predictions (written before the run):
- P1 Lehman-BSGS factors every N with p >= sqrt(N/r); the oracle check of the
  Lehman lemma (true p, q, used only after the search) never fails.
- P2 elements (baby + giant + pairs) / N^(1/5) grows like ln N, value 5-25 at r = m = N^(1/5).
- P3 Pollard-Strassen covers the rest at ~2 N^(1/5) / c^(1/4) evaluation points.
- P4 plain s-BSGS (Pollard 1978, hash) steps / N^(1/4) ~ 2|R^(1/4) - R^(-1/4)| x (doubling overhead ~1.5-3),
  R = q/p; it wins on element count below ~20 digits, Harvey above.

### Results round 1 (run1.txt, seed 3; scan.py seed 7; validate.py)
- P1 confirmed: 48/48 factorisations correct (sympy, p*q = N); Lehman lemma as implemented
  holds on 2231 semiprimes with p >= sqrt(N/r) (12-24 digits), 0 failures.
- P2 confirmed: total elements / N^(1/5) = 6.9 (10 digits) -> 10.6 (24 digits), slow log growth.
  Best scan point r = 0.25 N^(1/5), m = 2 N^(1/5) (16 and 20 digits); r = m = N^(1/5) costs 1.5-2x more.
- P3 confirmed: Pollard-Strassen part 2.83 N^(1/5) = 2/0.25^(1/4).
- P4 confirmed: Pollard s-BSGS steps / N^(1/4): balanced 0.1-1.6, p ~ N^0.42: 7-25.
  Element counts cross near 20 digits (9.5e4 vs ~1.1e5 for balanced).
- Lesson 1 (by reasoning): every torus T_k gives access to the same linear forms aq + bp
  (mod p: p acts as Frobenius, q as Frobenius^-1 of N); group order never enters the cost.
- Lesson 2 (by reasoning): quadratic forms a q^2 + c p^2 have windows (sqrt(a) q - sqrt(c) p)^2,
  no division by x + 2 sqrt(abN): a factor ~sqrt(N) worse than linear forms.
- Lesson 3 (measured): the cost is one giant point per Lehman pair (~0.6 r ln r pairs) plus window
  points plus babies. Window offsets E_ab = aN + b - ceil(2 sqrt(abN)) look additively unstructured,
  so no difference-set cover beats 'one point per pair'. The lever for exponent < 1/5 is exactly here.
- Mediant check (derivation): for Farey neighbours (a,b), (a',b') with ab' - a'b = 1,
  E(A,B) - E(a,b) - E(a',b') = -2 sqrt(N) (sqrt(AB) - sqrt(ab) - sqrt(a'b')) ~ -sqrt(N)/(4 a b' sqrt(AB)),
  which is r/(ab') times the window: additive up to a KNOWN correction larger than the window.

## Round 2: can Lehman pairs share giant points? (reasoning first)

Picture: exponents are linear in (a, b, c): e = aN + b - c. A collision mod p detects a lattice
point on the unknown PLANE x = q a + p b (X_ab = aq + bp is linear in (a,b)). The Lehman lower
bound f(a,b) = 2 sqrt(abN) is the envelope (cone) of all these planes. A difference set G - U can
cover a block of pairs only where f is affine within the window tolerance K.
f is homogeneous of degree 1: exactly linear along rays, curved across them
(f - L = sqrt(N) (a rho0 - b)^2 / (4 a rho0^(3/2)) to leading order).
Claim C1 (flatness = redundancy): pairs in a region where f is affine within K all have
q* = sqrt(b/a) sqrt(N) close together, so their q-coverage overlaps: a flat block covers about
what its best single pair covers with window K.
Claim C2 (prize): if the offset set S = {aN + b - c : k = c - f in [0, w_ab)} were a difference set,
cost ~ sqrt(|S|) ~ N^(1/4) / r^(1/4); with r up to ~N^(1/3) (windows >= 1) that is N^(1/6).

Predictions (before the run):
- T1 the mediant correction x0(A,B) - x0(a,b) - x0(a',b') equals sqrt(N)/(4 a b' sqrt(AB)) to <5%,
  and is >= the window w_AB for every pair with ab' < r.
- T2 for pairs in a flat strip (f affine within K = m), union of q-coverage / best single <= 3,
  while sum / union grows like the number of pairs in the strip.
- T3 for Harvey's own pair set (ab <= r), sum / union of q-coverage stays O(1) (~1-3): little waste.

### Results round 2 (r2.py, N = 58557740025342264479, r = 2246, m = 17970)
- T1 confirmed: the mediant correction equals sqrt(N)/(4 a b' sqrt(AB)) to 1% once a b' > 50
  (38% for the smallest pairs, where the expansion is crude); on all 12,304 neighbour pairs
  the correction exceeds the window. Pairs never add up within tolerance.
- T2 confirmed (C1, flatness = redundancy): in flat strips around rays 1.37, 2.9, 7.3 with up to
  31,185 pairs, the union of q-coverage is at most 1.42x the best single pair, while sum/union
  grows with the pair count (up to 1046). Sharing points along a flat region buys nothing.
- T3: Harvey's own pair set wastes little: sum/union of q-coverage = 1.37, union reaches
  sqrt(r) sqrt(N) exactly as needed.
- Conclusion: inside 'linear exponents + difference-set collisions + Lehman windows',
  Harvey's cover is within ~1.4x of loss-free; geometric sharing is ruled out (heuristic argument
  + measurement, not a proof). The only exit left in this framework is C2: an offset family
  with ARITHMETIC (not geometric) additive structure. Prize if found: N^(1/6).
- Checked by reasoning and dropped: same-product pairs (shared x0(k)) need #pairs babies;
  square pairs (u^2, v^2) make x0 = 2uv sqrt(N) additive but windows grow to ~sqrt(N/r).
- Polynomial-evaluation tests are limited the same way: a degree-m baby polynomial has <= m
  roots mod p, X^m - c only re-encodes one exponent difference (or Pollard p-1 smoothness).

## Round 3: additive energy of the Lehman offsets

Offsets E_ab = aN + b - x0(a,b), coprime ab <= r. Since |b - x0| <= 2 sqrt(rN) << N,
E1 - E2 = E3 - E4 (within m) iff a1 - a2 = a3 - a4 exactly and y1 - y2 - y3 + y4 in [-m, m],
y = b - x0. Energy E_m = #ordered quadruples. Trivial part 2K^2 - K.
Known structure: same-product pairs share x0(k): quadruples with a1b1 = a3b3 and a2b2 = a4b4
(and a1 - a2 = a3 - a4) match automatically (y differences only through b <= r < m).
Random model: same a's, y uniform on the same range.

Predictions (N = 58557740025342264479, r = 2246, m = 17970, K ~ 12,300):
- R1 nontrivial energy beyond same-product structure is of the size of the random model
  (estimate K^3/r * 2m/range ~ tens), not >= K^3 / 1000 (~1.8e9) which BSG would need.
- R2 same-product quadruples are ~1e8-1e9, comparable to the trivial 2K^2 ~ 3e8, and carry no
  usable sharing (shown in round 2).

### Results round 3 (r3.py, r3b.py)
- Energy beyond trivial: Lehman offsets 2.84e7, random y (same a's) 2.8e6 (my estimate 'tens'
  was wrong: the small-a groups are large; failed estimate, recorded). BSG scale K^3/1000 = 1.9e9:
  the offsets are a factor ~65 below anything BSG could use. R1 holds in substance.
- The 10x excess is the same-product structure: one pair per product -> ratio 1.52 of random;
  one per product and squarefree products -> 1.36. Square classes (ab = c t^2) add little.
  Beyond the (unusable) same-product classes the offsets are additively random.
- Average case (reasoning): for random rho the best pair needs window ~ (9/64) sqrt(N)/r^(3/2),
  the same scale as the lemma at ab ~ r; an average-case schedule keeps exponent 1/5.

### Synthesis: the theta law
Both N^(1/5) algorithms have the same shape: a preparation of cost X shrinks the final
search interval W by X^(-theta), then BSGS costs sqrt(W):
  Harvey/Lehman: pairs r, total window sqrt(N) r^(-1/2) (Dirichlet), theta = 1/2;
  Shanks class number (GRH): Euler product to B, error h B^(-1/2) (character sums), theta = 1/2.
Cost X + N^(1/4) X^(-theta/2) -> exponent 1/(4 + 2 theta): theta 0 -> 1/4 (Pollard-Strassen),
theta 1/4 -> 2/9 (Hittmeir 2020, Lehman with a time-space tradeoff), 1/2 -> 1/5, 1 -> 1/6.
Inside 'exponent collisions + Lehman' theta = 1/2 is forced by: linearity (round 1),
flatness = redundancy (round 2), random offsets (round 3). Beating 1/5 needs a preparation
with theta > 1/2 from outside this framework.
Ideas checked by reasoning and set aside: Coppersmith as final step (absolute precision N^(1/4)
on p; per-pair cost grows like N^(1/4) sqrt(r)); bivariate Coppersmith on (x0+t)^2 - y^2 = 4abN
(bound needs r >= N^(4/7)); CM elliptic curves (pi_p -> 1 mod p gives forms a N/pi_p + b pi_p,
one extra unknown: the angle of pi_p); class-number side needs L(1, chi_-4N) better than B^(-1/2),
i.e. beyond square-root cancellation of a real character (zeros needed, cost sqrt(N)).

## Round 4: the optimal cover in the Harvey model (exact, by interval-cover DP)

Ideas 1 (sieve on pairs) and 3 (batch of N) dropped by reasoning: a prime removes a constant
share (-> 1/2) of residues, so the gain is subpolynomial (the known log-log result); shared
babies mod prod N_j cost the same bits as separate babies.

Model: babies m consecutive exponents; pair (a,b) with window w = j m costs j giant points and
covers the real q with aq + bN/q <= 2 sqrt(abN) + w, i.e. center (x0+w)/(2a), half-width
sqrt(4 sqrt(abN) w + w^2)/(2a). Cover q in [sqrt(N), 2 sqrt(N)] (q/p in [1,4]).
Min-cost cover of a segment by weighted intervals is exact (sweep + heap). Total = m + min cost,
minimised over m. Compare with Harvey's set (coprime ab <= r, lemma windows) in the same model.

Variational estimate (before the run): Farey gaps near small-denominator fractions force
enlarged windows; cost ~ A^2 + kappa/A with kappa = sqrt(N)/m -> A = kappa^(1/3), cost ~ N^(1/5).
Predictions:
- O1 optimal total / N^(1/5) is bounded (fitted exponent 0.20 +- 0.01 over N = 1e14..1e30).
- O2 the optimum beats Harvey's lemma choice by a constant factor 1.5-4, not growing with N.

### Results round 4 (r4.py, r4_check.py)
- O1 confirmed: optimal cover (q/p in [1,4]) = 0.962 / 0.957 / 0.954 N^(1/5) at N = 1e14 / 1e18 / 1e22,
  best m = 0.5 N^(1/5). Unchanged with 8x more candidates (cap 32, Amax 4 N^0.1): robust.
  N = 1e26 ran out of memory (candidate lists); not needed for the fit.
- O2 partly failed: Harvey's lemma choice (best r, m on a grid) = 1.227 / 1.204 / 1.198 N^(1/5):
  only 1.26-1.28x above the optimum (predicted 1.5-4x). Harvey's parameterisation is near-optimal.
- Check: the sweep DP equals an exact ILP (scipy milp, HiGHS) on N = 1e10 (47 = 47, 30 = 30),
  ILP cover verified; 1e12 ILP ran out of memory.
- Status: in this model the exponent 1/5 is computed-optimal (not proved); escape requires breaking
  a model assumption: (1) babies an interval (shown optimal: coverage density ~ 1/sqrt(k) is
  decreasing), (2) one pair per giant (rounds 2-3), (3) worst case over real q (deterministic needs it;
  integrality only gives the subpolynomial sieve), (4) exponent collisions only (integer-side
  Strassen covers p-length m per point, far less than sqrt(m) N^(1/4) at the cone bottom).
- Tori with explicit Galois action (sigma = Frobenius) give exponents in Z[omega] -> Z/Phi_3(p),
  omega -> p: still linear forms in p, q. No new primitive.

### Round 5: orientation of pairs (r5.py, r5_check.py, r5_scan.py)
- One giant point alpha^(aN+b-c) tests aq+bp (mod p) AND ap+bq (mod q); for q > p the Lehman pair
  always has b >= a (b < a gives a rho - b >= 1). Pairs with b < a are redundant.
- Measured on 48 semiprimes (14-20 digits): success 48/48 both ways; giant+pairs 3.38 -> 1.70 N^(1/5),
  total 7.92 -> 6.23. sympy check 96/96; restricted lemma 2250 semiprimes, 0 failures.
  Retuned best (r = 0.25, m = 1.5 N^(1/5)): 6.03 (18 digits), 7.23 (22 digits) vs 8.99 / 10.0 before.
- PRIOR ART: this halving is in Hittmeir 2006.16729 Sec. 5 (a <= b, both forms found at once).
  Known; our first implementation simply missed it.

### Prior-art gate on rounds 2-4 (agent, 28 Nov 2026)
- C-A theta law (Harvey and Shanks-GRH 1/5 with one mechanism): not found. Harvey Remark 3.4 has the
  Lehman side ('square-root speedup over the entire search space'); Shanks N^(1/5) only cited.
- C-B optimal cover 0.96 N^(1/5), Harvey within 1.26x: not found; Harvey-Hittmeir Remark 3.2 says
  constants are not optimised. Their cell scheme (Alg 4.3) is a second model for the DP.
- C-C additive energy / flatness = redundancy: not found.
- Harvey p.8 open question: 'whether it is possible to obtain a fully square-root speedup for
  Lehman's original choice r ~ N^(1/3). This would presumably lead to ... N^(1/6+o(1))' = our C2.
  Rounds 2-3 are evidence for why the naive routes to it fail.
- Hales-Hiary 2209.15586 Sec. 7 (N = p^r q, exponent 1/(3+2r)) fits the law with theta = r - 1/2
  formally (exponent matched, mechanism not checked).
- GitHub paulklemstine/Lean issue #516 (Oct 2026, informal AI log) calls N^(1/5) a 'minimax saddle';
  contains an error on the small-factor cost. Not a source.

## Round 6: Harvey's open question (full square-root speedup at r ~ N^(1/3) -> N^(1/6))

Reasoning (before any run):
- Curvature lemma at r = N^(1/3): a block of S neighbouring pairs stays within tolerance only if
  S <= 2 sqrt(ab/r), i.e. S ~ 1. Every pair is its own island; no local additive structure.
- y-picture: y = aq - bp is linear, alpha^(aN-b) = alpha^y (mod p); the box a, b, y is a sumset,
  but Minkowski needs volume ~ q, so BSGS costs N^(1/4). The x-picture compresses y^2/(4 sqrt(abN))
  and loses additivity. No intermediate coordinate keeps both (y -> y^2 is the compression).
- Multiplicative structure: x0 = 2 sqrt(N) sqrt(a) sqrt(b). Products s*t in exponents can be
  batch-tested only (i) with known group order (giants gamma^(1/t)) or (ii) via polynomials in
  X^t, cost ~ (#t) * max t: with t ~ lambda sqrt(b) that is >= (r sqrt(N))^(1/2). Square classes
  (a,b) = (c1 u^2, c2 v^2) make x0 = 2uv sqrt(cN) bilinear and the offset a perfect square
  (u sqrt(c1 N) - v sqrt(c2))^2, but most pairs have u = v = 1.
- Shifts by multiples of N+1 equal shifts by multiples of s = p+q mod o_p: they move (a,b) along
  (1,1), i.e. the linearity we already use. Rings with explicit Frobenius (Z[sigma], tori) map
  sigma -> p: still linear forms aq + bp + const*N.
Prediction R6: at r = N^(1/3), tolerance m = N^(1/6), oriented pairs merged by product, the
additive energy is at the level of random sets (ratio <= 1.5) for N = 1e10..1e12.

### Results round 6 (r6.py)
- R6 confirmed: at r = N^(1/3), tolerance m = N^(1/6), oriented pairs merged by product, energy
  excess / random = 1.23 (N = 1e10, K = 2154) and 1.24 (N = 1e11, K = 4642). N = 1e12 ran out of
  memory. NOTE: here random sets already exceed K^3/1000 (the a-coordinate is a short interval and
  the tolerance is wide), so the BSG scale is not a useful yardstick; the ratio to random is.
- General redundancy lemma (derivation, replaces C1): f = 2 sqrt(N) sqrt(ab) has Hessian
  -2 sqrt(N) w w^T / (4 (ab)^(3/2)), w = (b, -a): rank 1, null direction radial. Offsets are affine
  within tolerance tau on a region R iff sqrt(N) (a rho0 - b)^2 / (4 a rho0^(3/2)) <= tau on R,
  so the ratio span of R is at most 4 rho^(3/4) sqrt(tau / (A sqrt N)) = twice the zone of ONE pair
  of denominator ~A with window tau. A BSGS cover of R costs >= 2 sqrt(|R| m); 2-3 single pairs
  with window m cover the same span at cost ~3. This holds also when the pair windows are << m
  (the case r ~ N^(1/3)), which round 2 did not cover.
- Reformulation of Harvey's question in this framework: for each a, y_b = b - ceil(2 sqrt(aNb)) is a
  convex sequence in b; N^(1/6) at r ~ N^(1/3) needs the union of these convex sequences (K ~ N^(1/3)
  elements, windows ~1) inside G - U with |G|, |U| ~ N^(1/6). Plain energy bounds cannot exclude
  this (a sumset cover needs only ~K^(3/2) nontrivial coincidences, far below the trivial K^2);
  what would settle it is a bound on translate-richness (how many large subsets of S have a
  translate inside S), where results on convex sets (Elekes-Nathanson-Ruzsa |A+A| >> |A|^(3/2),
  Shkredov's energy bound) are the natural tools. Not attempted yet.

## Round 7: an Erdos-Newman lower bound for covering Lehman's candidates (r ~ N^(1/3))

Prior art: Erdos-Newman 1977 (J. Number Theory 9): any B with {t^2 : t <= n} in B + B has
|B| >= n^(2/3 - o(1)). Our offsets are near-squares: aN + b - 2 sqrt(abN) = (sqrt(aN) - sqrt(b))^2.

Lemma EN (proof in full, elementary): let S* be a finite set of integers, S* in G - U, |U| = u.
Let tau = max number of elements of S* sharing a product k = ab, and r' = max over d != 0 of the
number of ordered pairs (s, s') in S*, different k, with s - s' = d. Then
  |G| >= K^2 / (K (1 + tau) + u^2 r'),  K = |S*|,
hence |G| + |U| >= min( K / (2 (1 + tau)), (3/2) (K^2 / r')^(1/3) ).
Proof: fix one representation s = g - u per s; t_g = #s using g. Sum t_g = K, sum t_g^2 >= K^2/|G|.
Ordered pairs s != s' with the same g have s - s' = u' - u in (U - U) \ {0}: at most K tau pairs
with the same k, plus at most (u^2 - u) r' others. So K^2/|G| - K <= K tau + u^2 r'. Minimise
u + K^2/(2 u^2 r') over u when u^2 r' > K(1+tau).
Use: ratios rho = q/p in [1,4] outside the zones of pairs with ab <= r/16 (these have big windows)
are served only by single-element candidates of pairs with r/16 < ab <= r (lemma window < 1 at
r = N^(1/3)). A greedy set of M such ratios, no candidate zone containing two of them (zones taken
as supersets), forces |S*| >= M for S* = covered candidates. r' and tau are measured on all large
pairs (upper bounds for S*).
Predictions: r' <= 3, tau <= 4; bound ~ 1.5 M^(2/3), above sqrt(M) by a factor >= 2 that grows with N.

### Results round 7 (r7.py, r7_check.py)
| N | large pairs K | tau | r' | M | bound | sqrt(M) | bound/sqrt(M) |
| 1e9  | 397  | 3 | 5 | 179 | 22.4 | 13.4 | 1.67 |
| 1e10 | 852  | 3 | 6 | 391 | 44.1 | 19.8 | 2.23 |
| 3e10 | 1230 | 4 | 7 | 560 | 53.3 | 23.7 | 2.25 |
| 1e11 | 1831 | 5 | 7 | 841 | 69.9 | 29.0 | 2.41 |
- r7_check.py (plain Python, dict counting, own grid greedy, explicit packing check) reproduces K, tau, r'
  exactly at 1e9 and 1e10; its coarser greedy gives M = 166 / 372 (bound 20.8 / 42.7), packing valid
  (0 zones with two points). Both greedy sets are valid; the bound holds with either.
- Predictions: r' <= 3 FAILED (5-7, slowly growing); tau <= 4 failed at 1e11 (5); bound/sqrt(M) >= 2
  and growing: held from 1e10 on.
- Meaning: in the difference-set model (G - U must contain Lehman's own candidates; this is also
  the structure of polynomial-evaluation BSGS), covering Lehman's r ~ N^(1/3) candidates costs
  >= (3/2)(M^2/r')^(1/3). If r' = N^(o(1)) (conjecture; measured 5 -> 7 over 1e9 -> 1e11), this is
  M^(2/3 - o(1)) = N^(2/9 - o(1)): a full square-root speedup at r ~ N^(1/3) (Harvey p.8) is impossible
  in this model, and at that r BSGS cannot even reach N^(1/5).
- Not covered: algorithms that use candidates outside Lehman's set (other pairs, longer windows) -
  that is how Harvey gets N^(1/5). Lemma EN is a classical Erdos-Newman counting argument; its use
  for Lehman candidates was not checked against print.

## Round 8 (30 Nov 2026): deepen each topic (Fable plans, Opus sub-tasks)
Four independent deep dives, one per finding:
- A (proof-writer): bound r' = max_d #{distinct-product Lehman candidates with E-E'=d} at r=N^(1/3).
  Prove r' = N^(o(1)) (Weyl/van der Corput on 2 sqrt(kN) mod 1) or give the honest obstruction.
  Makes Lemma EN unconditional -> N^(2/9) lower bound for Lehman-candidate covers.
- B (proof-writer): the theta law. Derive Harvey leg (theta=1/2) and Shanks-GRH leg (theta=1/2,
  truncated Euler product for L(1,chi)) from scratch; confirm exponent 1/(4+2 theta); place
  Pollard (0), Hittmeir 2/9 (1/4), Hales-Hiary p^r q (r-1/2). Read Schoof mcpaper for the Shanks leg.
- C (adversary): attack Lemma EN and round 7 with own code. Is the greedy packing a valid lower
  bound on ANY cover? Is 'zone superset' sound? Does Erdos-Newman already appear for factoring?
- me (inline): derive the optimal-cover constant 0.96 N^(1/5) in closed form; check vs r4 (0.954).

### Round 8 results (agents + inline)

#### B. The theta law (proof-writer agent; chk.py in scratch)
- Law is a faithful bookkeeping identity (PROVED given two cost terms): preparation of X objects
  cuts the final window to W = sqrt(N) X^(-theta); collision step costs sqrt(W) = N^(1/4) X^(-theta/2);
  balance -> runtime N^(1/(4+2 theta)). theta = -log(W/sqrt N)/log X.
- Harvey leg theta=1/2: window #candidates = Sum_{k<=r} ceil(N^(1/2)/(4r sqrt k)) = N^(1/2)/(2 sqrt r)+O(r),
  from Sum k^(-1/2) = 2 sqrt r + zeta(1/2)+...; X = #coprime pairs ab<=r = (6/pi^2) r ln r. Checked to
  <1.6% at N=1e20. This X^(-1/2) is UNCONDITIONAL and Diophantine.
- Shanks leg theta=1/2 (GRH): h = (sqrt|D|/pi) L(1,chi) ~ sqrt N; truncate Euler product at B primes,
  GRH tail ~ h B^(-1/2); exact h by group-BSGS in a window sqrt N B^(-1/2), cost N^(1/4) B^(-1/4);
  balance B=N^(1/5). The X^(-1/2) here is RH-type square-root cancellation, CONDITIONAL.
- Hittmeir 2/9 = theta=1/4 is a DERIVED descriptor of a two-parameter (xi,eta) scheme, not a primitive;
  Harvey's single BSGS upgrades the SAME preparation from theta=1/4 to theta=1/2. (clean insight)
- Hales-Hiary N=p^r q: 1/(3+2r) = 1/(4+2(r-1/2)), theta=r-1/2 (exponent only).
- VERDICT: same skeleton, same endgame (BSGS over sqrt N X^(-theta)), same theta=0 fallback
  (PS = unconditional Shanks), but the sqrt(preparation) has DIFFERENT origins (Diophantine vs
  analytic/GRH): a structural RHYME, not literally one mechanism. NOT found in print (Harvey only
  cites Shanks' 1/5, never links them). Could NOT read Schoof (scanned JPEG2000); GRH error from
  standard literature, not a primary text this run.

#### C. Adversary on Lemma EN / round 7 (own full reimplementation, mine.py/grow.py/fit.py/robust.py)
- Lemma EN re-derived and CORRECT; every table number reproduced exactly; packing valid (0 viol);
  every approximation runs in the conservative (bound-weakening) direction. M <= |S*| is a valid
  lower bound on distinct candidates (packing<=covering duality; superset zones only weaken it).
- CORRECTIONS (overclaims to retract):
  F1: "at r~N^(1/3) BSGS cannot even reach N^(1/5)" is FALSE at every tested N - the proven bound is
      BELOW N^(1/5) (162 vs 398 at 1e13). True only asymptotically under the conjecture. DROP IT.
  F2: N^(2/9) is the r'=const LIMIT, not the measured behaviour. Extended data: r' = 8,9,9,12 at
      3e11,1e12,3e12,1e13 (grows 5->12). Fits r'~N^0.086 OR r'~0.67 ln N - 9.4, indistinguishable.
      Measured effective bound exponent ~0.19-0.21 (straddles 1/5, below 2/9).
  F3: margin over N^(1/6) is thin: bound/N^(1/6) = 0.71..1.13 over 1e9..1e13 (below 1 at 1e9).
      Constants robust (band 0.8-4.4 vs 0.5-8, split 16/8/32: r',tau unchanged, K <7%): margin is real.
  F4 (REFRAME, valuable): the 2/9 limit exactly equals Hittmeir's KNOWN N^(2/9) UPPER bound. So the
      result EXPLAINS why the single-offset BSGS route at r~N^(1/3) lands at Hittmeir's 2/9 instead of
      Harvey's hoped-for 1/6 -- not a fresh barrier, but a matching lower bound for that route.
  F5: say "impossible IN THIS MODEL" in the same sentence; it does not touch Harvey's real N^(1/5).
- Prior art: EN cited accurately; sharper source arXiv 0711.1604. EN applied to a FACTORING lower
  bound: NOT found in print (printed BSGS lower bounds are all discrete-log, generic-group).
- CORRECTED STATEMENT: in the single-offset difference-set model at r~N^(1/3), covering Lehman's large
  candidates costs (3/2)(M^2/r')^(1/3), M = Theta(N^(1/3)); IF r' = N^(o(1)) (conjecture; measured
  5->12 over 1e9..1e13, convexity-motivated) this is N^(2/9-o(1)) > N^(1/6), so a full square-root
  speedup at r~N^(1/3) is impossible IN THIS MODEL. This matches Hittmeir's 2/9 (F4).

#### me. Optimal-cover constant (r8_const.py, continuous relaxation)
- Second independent model (continuous intervals, greedy min-cover) gives cost/N^(1/5) = 0.937,
  0.937, 0.930, 0.930 at N=1e13..1e19, m* = 0.40 N^(1/5). r4 lattice DP gave 0.954. Two models agree
  ~0.93-0.95. Closed form for the constant: OPEN (the N^(1/5) optimum needs Farey mixing of
  denominators; single-denominator tiling degenerates to the N^(1/4) branch). 1e21 OOM (not needed).

#### A. r' equidistribution (proof-writer agent; rp2.py/batch.py/brute.py in scratch) — DECISIVE
- STATUS: r'(N) = N^(o(1)) is OPEN (well-supported conjecture, NOT a theorem). So the N^(2/9) lower
  bound for Lehman-candidate covers is CONDITIONAL on this conjecture, not unconditional.
- Reproduced r' = 5,6,7,7; independent O(K^2) brute force (no delta trick) agrees. delta-pinning confirmed.
- Only clean UNCONDITIONAL upper bound: r' <= K = O(N^(1/3)) (F has derivative ~sqrt N, <=1 b' per b).
- tau = N^(o(1)) IS a theorem (divisor bound tau <= d(ab) << r^(o(1))). r' is the sole open link.
- Reduction (PROVED steps 1-3): with F(a,b) = 2 sqrt(N) sqrt(ab) - b, E-E'=d <=> a-a'=round(d/N) exactly
  AND F(a,b)-F(a',b') in (L-1,L+1). So r' = the MAX over shifts L of near-coincidences of {2 sqrt(kN)}
  mod 1, k<=r, window ~ 1/r ~ N^(-1/3). Max is always at delta=a-a'=0 (same-a clustering).
- OPEN/HEURISTIC: r'=N^(o(1)) <=> shift-UNIFORM power-saving equidistribution of 2 sqrt(kN). van der
  Corput 2nd-derivative gives NO power saving (window forces completion length H>=r~N^(1/3)). Poisson
  predicts max ~3-4, MEASURED ~14-17: real super-Poisson clustering at sqrt(N)-near-rational resonances
  (sharpest at powers of 10). o(1) proof out of reach; a small true power N^eps, eps<~0.08, not excludable.
- Generic-N data (15 random N/scale): r' grows ~LINEAR in ln N (median ~0.70 ln N - 9, max ~0.87 ln N - 12);
  local exponent d ln(max r')/d ln N falls 0.114 -> 0.090 -> 0.026 (the o(1) signature), but whole-range
  secant exponent ~0.077 > 1/15 = 0.0667, the threshold the weak conclusion needs. Margin thin.
- CONSEQUENCE: cover cost >= N^(2/9) * r'^(-1/3+o(1)). "No full sqrt-speedup at r~N^(1/3)" (beats N^(1/5),
  i.e. exponent > 1/6+...) needs only r' < N^(1/15); the stronger N^(2/9-o(1)) needs r' = N^(o(1)).
  Both conditional; label accordingly.

### Round 8 synthesis (FINAL for this study)
Four not-in-print structural results, none a beaten record, all conditional/model-bound as noted:
1. theta law: runtime N^(1/(4+2 theta)); Harvey (Diophantine, unconditional) and Shanks (GRH) are a
   structural rhyme, not one mechanism. Hittmeir's single-vs-multi-BSGS = theta 1/4 vs 1/2 on one prep.
2. Model optimality: Harvey's cover is within 1.26x of the exact optimum 0.93-0.95 N^(1/5) (two models).
3. Conditional matching lower bound: single-offset difference-set covers of Lehman's candidates at
   r~N^(1/3) cost N^(2/9) r'^(-1/3+o(1)); if r'=N^(o(1)) this is N^(2/9-o(1)) > N^(1/6), EXPLAINING why
   this route lands at Hittmeir's known 2/9, not Harvey's hoped-for 1/6 (adversary F4). Not a fresh barrier.
4. REDUCTION (the cleanest new object): Harvey's open question "full sqrt-speedup at r~N^(1/3) -> N^(1/6)?"
   reduces, for every single-offset BSGS method, to a concrete analytic problem: shift-uniform
   equidistribution of {2 sqrt(kN)}_{k<=N^(1/3)} mod 1 at window N^(-1/3). Measured super-Poisson
   clustering suggests the answer is NO (route stalls at 2/9), but it is open.
Honest size: did NOT beat 1/5; no README row. Value is the unification + the reduction of a published
open problem to a crisp equidistribution conjecture, plus the model-optimal constant. Needs a 2nd
independent referee of the theta law's Shanks leg (Schoof unread) before any external claim.

## Round 9 (30 Nov 2026): r' is a run length along a stationary half-integer resonance line

New structural reduction of round-8A's open object r' (r9.py; reproduces published r'=5,6,7 at 1e9/1e10/1e11 exactly).

Derivation (PROVED, algebra). For large Lehman candidates the offset is E_{(a,b)} = aN + b - ceil(2 sqrt(abN)).
Consecutive-b offsets differ by
  E_{(a,b)} - E_{(a,b+1)} = G(a,b) - 1,  G(a,b) = ceil(2 sqrt(a(b+1)N)) - ceil(2 sqrt(abN)) = floor(sqrt(aN/b)) + O(1).
So a repeated E-difference d <=> a repeated gap G <=> sqrt(aN/b) ~ G <=> b/a ~ N/G^2 (a FIXED rational slope). Hence
  r'(N) = max_G #{candidates (a,b): ceil(2 sqrt(a(b+1)N)) - ceil(2 sqrt(abN)) = G},
and the maximising cluster is an arithmetic progression (a,b) = (a0,b0) + t*(q,p) of lattice points on the line of
slope p/q = N/G^2, inside a <= sqrt(r) = N^(1/6). This REFINES 8A: the max is at delta = a-a' = 0 (confirmed), and the
coincidences are not generic {2 sqrt(kN) mod 1} hits but points on one explicit near-rational line.

Two measured structure facts (13 N: powers of 10 and random 7e12, 1e13+37, 3e14+1):
- (R9-1) The resonant slope is ALWAYS a half-integer: N/G^2 in {5/2, 7/2}, i.e. step (da,db) = (2,odd), q=2.
  G is the integer making 2N/p nearly a perfect square (this IS the sqrt(N)-resonance). [measured, not proved]
- (R9-2) First-order stationarity: along pa = qb the ratio a/b is constant to first order, so sqrt(aN/b) stalls and
  G persists for a long run. The run is cut only by the +/-1 jitter of the two ceilings ceil(2 sqrt(abN)) -- i.e. by the
  drift of {2 sqrt(abN) mod 1}. So r' = run length along one stationary resonant line; the o(1) question of 8A reappears
  here as "how long can that run be", a sharper and more local form.

Data (r9.py): r' = 5,6,7,9,12,13,14,18,19 at N = 1e9,1e10,1e11,1e12,1e13,1e14,1e15,1e16,1e18.
r'/N^(1/6) = 0.158 -> 0.019 (monotone down): r' is SUB-POLYNOMIAL, consistent with r' ~ c log N (powers-of-10 max line
steeper than the generic 0.7 ln N - 9 of 8A). Still NOT a proof of N^(o(1)); the run-length bound is the missing step.

Status: reduction PROVED; half-integer resonance (R9-1) and stationarity-cut (R9-2) MEASURED/derived; r'=N^(o(1)) OPEN.
Next build: derive the run length from the second-order drift of {2 sqrt(abN)} along the (q,p)=(2,odd) line -> a predicted
r'(N) and, if the drift gives a power saving, settle the weak threshold r' < N^(1/15) (enough to beat N^(1/5), Harvey).

## Round 10 (30 Nov 2026): run-length law -- CF form refuted; r' is sub-polynomial (evidence for N^(o(1)))

Pushed round 9's run-length question (run_cf.py, fit.py, hi.py; r' measured exactly over 1e9..1e24 powers of 10
plus 7 random null N of matched size). Three results, one of them a correction of round 9.

Mechanism (PROVED, algebra -- sharpens R9-2). On the winning line step (a,b)->(a+2,b+p), p odd, write b=(pa+delta)/2
with delta=2b-pa invariant along the line. Then exactly
  2 sqrt(abN) = sqrt(2N(p a^2 + delta a)) = a*sqrt(2pN) + (delta/(2p)) sqrt(2pN) + O(1/a),
so the ceiling jitter is {2 sqrt(abN)} = {a*alpha + beta}, a PURE ROTATION with alpha = sqrt(2pN), beta const.
And G = ceil(2 sqrt(a(b+1)N)) - ceil(2 sqrt(abN)) = Gamma + (c(ab) - c(a(b+1))), Gamma = sqrt(2N/p), c(k)=1-{2 sqrt(kN)}.
Coprimality does NOT cut the run: on b=round(pa/2) with p odd, every ODD a has gcd(a,b)=1 (since 2*gcd(a,(pa+-1)/2) |
gcd(2a, pa+-1)=1), and the cluster steps a->a+2 (one parity = all odd = all coprime). The exact line delta=0 (a even,
b=pa/2) carries only the single coprime point a=2; the real cluster sits at |delta|=1 (e.g. N~1e12 cluster on p=5 has
(43,107), delta = 2*107-5*43 = -1). So R9's "max at delta=0" was the wrong delta; coprimality forces |delta|>=1.

(R10-1) The clean three-gap / continued-fraction law is REFUTED. If r' were a CF convergent denominator (or
three-distance run) of alpha=sqrt(2pN), a large partial quotient would give a proportionally long run. Counter-example:
N=1e21 has sqrt(2pN) with partial quotient 129 (dist-to-integer 1/||alpha||=130), yet r'=29, not ~130. The rotation
governs that G is nearly constant, but the run is cut well before the rotation's own near-return. Why it is cut at
~r' is the remaining open mechanism.

(R10-2) Growth is SUB-POLYNOMIAL -- corrects round 9's "r' ~ c log N" guess AND my own first (power-law) reading.
Global log-log fit over 1e9..1e24 + randoms (23 pts): ln r' = 0.054 ln N + 0.69, i.e. exponent c = 0.054 +- 0.003.
But the LOCAL exponent DECREASES: c = 0.081 for N <= 1e16, c = 0.030 for N >= 1e16. A fixed power has constant local
slope; a decreasing slope is the signature of N^(o(1)). So the honest reading is: r' grows sub-polynomially (consistent
with a power of log, not a fixed power of N). Power vs log cannot be separated in value-space over 15 decades (the log
model r'=-14+0.85 ln N even has lower RMS), but the deceleration settles the DIRECTION.
Data r' (1e9..1e24): 5,6,7,9,12,13,14,18,19,19,22,29,29,26,31,30. Randoms track the same curve (no powers-of-10 effect).

(R10-3) Consequence for the open problem (the point of the whole thread). The weak threshold to beat Harvey's N^(1/5)
in the single-offset model was r' > N^(1/15) (cost N^(2/9) r'^(-1/3+o(1)) < N^(1/5) <=> r' > N^(1/15)). Measured
r'/N^(1/15): 1.26 (1e9) rising to ~1.6 (1e13-1e16), then FALLING monotonically through 1 at ~1e22 to 0.75 at 1e24.
So r' does NOT clear N^(1/15); the data says the single-offset BSGS route CANNOT reach, let alone beat, N^(1/5).
This is empirical evidence FOR r'=N^(o(1)) and thus for the conditional lower bound N^(2/9-o(1)) being the true wall of
this route (a genuine stall, negative answer to the sqrt-speedup question for this method -- not a proof).

Status: mechanism (rotation + odd-a coprimality) PROVED; CF closed form REFUTED (R10-1); sub-polynomial growth with
decelerating exponent MEASURED over 15 decades incl. nulls (R10-2); r' < N^(1/15) asymptotically indicated (R10-3).
r'=N^(o(1)) still not PROVED. Open mechanism: why the rotation-constant-G run is cut at length ~N^(0.03..0.08) rather
than at the rotation's near-return (the partial quotient). Scripts: run_cf.py (CF test), fit.py/hi.py (exponent).

## Round 11 (30 Nov 2026): the run-length law derived -- r' is BOUNDED (O(1)), resolving the sub-question in the negative

This answers round 10's open mechanism ("why is the run cut at ~N^(0.05)?") and SUPERSEDES round 10's "sub-polynomial
exponent 0.057" reading. Scripts cut.py (high-precision D(a) along the line), scale.py (scaling test).

What the cluster actually is (measured, cut.py). The max-count G-bin is a near-contiguous band of ODD a on one line
b = (p a + delta)/2, with delta = -1 for EVERY N tested. Along it D(a) := 2 sqrt(a(b+1)N) - 2 sqrt(abN) drifts smoothly
and MONOTONICALLY by < ~2 over the whole band; H(a) = ceil(2 sqrt(a(b+1)N)) - ceil(2 sqrt(abN)) = D(a) + {v1}-{v2} is
the integer in that band. r' = #a with H = the modal integer = one integer-band of D, minus drop-outs from the jitter
{2 sqrt(abN)} (never additions). So the cut is the DRIFT of D, not the rotation's near-return (round 10's CF guess,
already refuted).

Derivation of the drift (PROVED, algebra). With b=(pa+delta)/2,
  D(a) = sqrt(2N) sqrt(a) [ sqrt(pa+delta+2) - sqrt(pa+delta) ] = Gamma * (1 - (delta+1)/(2 p a) + ...),  Gamma=sqrt(2N/p).
The first-order term vanishes EXACTLY at delta = -1 -- this is why the system selects delta=-1 (first-order stationary,
and odd-a coprimality forbids delta=0). At delta=-1 the next term gives
  D(a) = Gamma (1 + 1/(8 p^2 a^2)),   dD/da = -Gamma/(4 p^2 a^3),   |Delta D| per step (da=2) = Gamma/(2 p^2 a^3).
One integer band of D therefore spans
  r' ~ 1/|Delta D| = 2 p^2 a^3 / Gamma = sqrt(2) p^(5/2) (a/N^(1/6))^3 = sqrt(2) p^(5/2) rho^3,   rho := a/N^(1/6).

Confirmation (scale.py, 1e9..1e22 powers of 10 + 6 random nulls). rho is CONSTANT ~0.48-0.52 for all N (the optimal
cluster centre sits at ~half of N^(1/6)); p is pinned at 7 (occasionally 5); r'/(sqrt(2) p^(5/2) rho^3) wanders in
0.55-1.26 with NO trend over 14 decades (jitter drop-outs account for the <1 factor). Predicted value ~23 at rho=0.5,
p=7; measured r' oscillates 19-31 around it.

Consequence -- r' = O(1). Two hard caps of the method bound r' independently of N:
  a <= sqrt(r) = N^(1/6)  (BSGS giant-step range)  =>  rho <= 1;   b/a = p/2 <= 4.4  (Lehman window)  =>  p <= 7.
Hence r' <= sqrt(2) * 7^(5/2) ~ 180 for ALL N. r' does not grow as any power of N; it is a bounded constant whose slow
apparent rise is rho and p creeping toward their caps. This is STRONGER than r'=N^(o(1)): it is O(1). So the single-offset
BSGS lower bound N^(2/9) r'^(-1/3+o(1)) = N^(2/9-o(1)) holds, and this route provably (modulo the heuristics below) CANNOT
reach, let alone beat, Harvey's N^(1/5). The round-8A/round-9 sqrt-speedup question is answered NEGATIVE for this model.

Honest caveats (not yet a theorem). (1) The jitter-drop-out step is heuristic: I argue {2 sqrt(abN)} only shortens the
band, which bounds r' above by the drift count, but have not proved the modal bin equals the full band. (2) rho ~ 1/2 is
MEASURED, not derived -- I have not shown the optimum cannot be pushed to rho->1 (which would still give O(1), <=180).
(3) The O(1) bound is for the large-pair regime r9 computes (matches published r'); a different candidate family is not
excluded. Turning (1)-(2) into a proof would make "single-offset BSGS cannot beat N^(1/5)" a theorem.

Status: drift law dD/da = -Gamma/(4 p^2 a^3) and r' = sqrt(2) p^(5/2) rho^3 PROVED (algebra) and CONFIRMED (14 decades +
nulls); delta=-1 selection PROVED (first-order stationarity + coprimality); r'=O(1) DERIVED from the two caps (heuristic
on jitter + rho). Negative near-resolution of the open question. Scripts: cut.py, scale.py (this round); r9.py, run_cf.py,
fit.py, hi.py (rounds 9-10).

## Round 12 (3 Dec 2026): the sqrt(N)-resonance as a preparation -- exponent-neutral (theta=1/2), route closed

Rounds 1-11 reduced "beat Harvey's N^(1/5)" to one positive lever: a PREPARATION with theta > 1/2 from outside the
exponent-collision framework (theta law: runtime N^(1/(4+2 theta)); theta=1/2 -> 1/5, theta=1 -> 1/6). Round 8A measured
super-Poisson clustering of {2 sqrt(kN)} mod 1 (max ~14-17 vs Poisson 3-4) and left open whether that deviation from
square-root cancellation is a usable exponent. Round 12 tests exactly that.

Reduction (PROVED, algebra). 2 sqrt(kN) ~ integer m  <=>  s_k := |m^2 - 4kN| = dist(4Nk, nearest square) small; this is
the Lehman near-miss at product k, and a single such k localises q to a window W ~ s_k. A preparation scanning k <= X
gives window W(X) = min_{k<=X} s_k; by the theta law W(X) = sqrt(N) X^(-theta_eff). Since dist(4Nk, square) ~
4 sqrt(Nk) * ||2 sqrt(Nk)|| (||.|| = dist to integer), one has theta_eff > 1/2  <=>  min_{k<=X} ||2 sqrt(Nk)|| decays
FASTER than X^(-1), i.e. the clustering is an exponent effect, not a bounded constant.

Pre-registered predictions (round12.py header): P12-1 theta_eff = 0.50 +- 0.05, no upward trend; P12-2 local slope does
not steepen toward -1; P12-3 structured N (power of 10) = larger constant, same exponent; P12-4 control calibrates to the
random baseline; P12-5 escalate only if some N shows theta_eff >= 0.55 with a rising local slope.

### Results round 12 (round12.py first cut; round12b.py, round12c.py clean; s_k exact via integer isqrt)
- Two NULL mistakes found and fixed (recorded): (a) round12.py's control measured dist-to-integer of a uniform, not
  dist-to-square -- wrong statistic; (b) round12b.py's null (uniform random integers in [4N, 4N X]) can sample
  small-magnitude integers with tiny square-gaps that the arithmetic progression {4Nk} never reaches, so it is NOT
  matched (it gave a spuriously steep null theta ~ 0.8-1.0). The MATCHED null is {4N' k} for random N' of the same size:
  identical AP + range, only the arithmetic of the modulus differs.
- Matched-null ensemble (round12c.py, X <= 1e7, 20 log-spaced checkpoints, running-min LSQ slope):
  SEMIPRIME N (6x 60-bit): theta_eff = 0.459 +- 0.066  (0.491, 0.525, 0.331, 0.493, 0.496, 0.418).
  RANDOM N'  (6x 60-bit): theta_eff = 0.491 +- 0.094  (matched null).
  CHALLENGE N (50-bit): theta_eff = 0.567 (small-N, inside the band of the larger ensembles).
  semiprime vs random-N': z = -0.68  -> NO difference.
- VERDICT: theta_eff ~ 1/2 UNIVERSALLY; semiprimes are not special (z=-0.68). The sqrt(N)-resonance is EXPONENT-NEUTRAL:
  the super-Poisson clustering of round 8A is a bounded CONSTANT (the ~3-4x count enhancement), which lowers the N^(1/5)
  CONSTANT but leaves the exponent at 1/5. It is NOT a theta > 1/2 preparation. P12-1/2/3 confirmed; P12-5 not triggered.
- Honest caveats: running-min LSQ is a high-variance estimator (sd 0.07-0.09; one semiprime dipped to 0.331), X reaches
  only ~3 decades (1e7). As in round 8A I cannot PROVE theta=1/2 (a true power eps < ~0.08 is not excluded by this data),
  but there is NO signal above the matched null -- the burden-of-proof direction (a usable exponent) is unsupported.

Assumption it rests on, and the next lever (builder note). The resonance lever dies because {2 sqrt(kN)} obeys ordinary
square-root cancellation generically (matched null confirms: every N behaves alike at theta=1/2). To get theta > 1/2 one
needs cancellation that is NOT that of a single real sequence: (i) a FAMILY / second-moment average with a provable
sub-square-root error (the Shanks leg's L(1,chi) is one sequence -> theta=1/2; a moment over a family of chi could in
principle beat it, but must still pin the ONE factor), or (ii) a non-analytic (algebraic/geometric) preparation entirely
outside the dist-to-square object. Those are the live doors; the resonance door is now closed by measurement.

Independent reproduction logged this round (rprime_fast.py): a from-scratch re-implementation of round 9's r' (different
band pruning) reproduces the published r' EXACTLY at N = 1e9..1e18 (5,6,7,9,12,13,14,18,19) and at 1e20 (29), 1e22 (26);
round 11's law r' = sqrt(2) p^(5/2) rho^3 holds with ratio 0.80-1.27, no trend. Hardens round 11's r'=O(1) (2nd script).

Status: reduction PROVED; resonance preparation measured EXPONENT-NEUTRAL (theta=1/2, matched null, z=-0.68) -> the last
named escape from the N^(1/5) barrier in this framework is closed by evidence (not a proof that theta=1/2). r'=O(1)
independently reproduced. Scripts: round12.py, round12b.py, round12c.py, rprime_fast.py.

## Round 13 (3 Dec 2026): family / second-moment preparation for the Shanks leg -- exponent-neutral (theta=1/2)

Tests door (i) named at the end of round 12: can a FAMILY / second-moment estimator beat single-character
B^(-1/2) for the FIXED character chi_{-N}, giving the Shanks class-number leg theta>1/2 (-> N^(1/6))? Pinning
L(1,chi_D) to < pi/sqrt|D| pins the integer h=qfbclassno(D), and an ambiguous form then factors (CLASNO).
Exact ground truth: L(1,chi_D)=2*pi*h/(w*sqrt|D|) (Dirichlet class number formula), so truncation error is
measured to machine precision. Fast chi via gmpy2.kronecker; h via PARI qfbclassno.

Estimators from the same B primes (cost X~pi(B)): (1) single Euler product P(B); (2) cesaro running mean of
P(B'); (3) Richardson 2P(B)-P(B/2); (4) moment2 = geometric mean over a twist family {chi_D, chi_{D*d0}}.
theta from the error-decay exponent. Scripts: round13.py (first cut), round13b.py (escalation, local exponent
by B), round13c.py (envelope-max per half-decade -- the correct observable for a sign-oscillating error).

### Results round 13
- First cut (round13.py, 5 N, B<=2e6): single theta=0.544+-0.132 (~1/2), cesaro theta=0.688+-0.216 (TRIPPED
  the pre-registered gate theta>=0.60 and converges to L), richardson 0.575+-0.083, moment2 ~0.002 (biased).
- ESCALATION (round13b.py, 8 N, B<=1e7): point-fit theta swings wildly for BOTH single (-0.21..0.96) and cesaro
  (-1.08..2.33) because |P(B)-L| oscillates in sign (sqrt-cancellation) -- point-to-point log-slopes are
  meaningless. Cesaro LOCAL exponent does NOT hold high: 0.67 -> 0.87 -> 0.33 -> 0.40 across B (no stable >=0.8
  trend). Gate trip identified as fit-noise, not acceleration.
- CLEAN CLOSE (round13c.py, envelope = max|relerr| per half-decade, asymptotic bins): single theta_env =
  0.581+-0.083, cesaro 0.657+-0.182. Cesaro exceeds single by only 0.076 << its own spread 0.18 -> NOT an
  exponent gain. The ~0.08 excess over 0.5 in both is the log-factor + finite-range (few decades) bias.
- Theory (derivation, matches): the running Cesaro mean error = (1/B)|Sum_{B'<=B} eps(B')| ~ (1/B) * sqrt(B)*logB
  = B^(-1/2) logB -- SAME exponent as single (the prime-sum fluctuation Sum_{p<=B} chi(p) ~ sqrt(B) survives the
  mean). So Cesaro cannot beat 1/2 for a single L at s=1; confirmed.
- moment2 (twist family): relerr stays O(1), theta~0 -- the geometric mean converges to the geometric mean of the
  twist L-values, NOT to L(chi_D). CONFIRMS the core obstruction: a family average targets the WRONG number; it
  is orthogonal to pinning the specific chi_{-N} that factors N.

VERDICT: no family/second-moment estimator gives a theta>1/2 preparation for chi_{-N}. The Shanks leg stays at
theta=1/2. Door (i) (analytic family average) is CLOSED by measurement + derivation: the factor lives in ONE
L-function, and super-square-root savings exist only for AVERAGES over a family, which do not pin that one L.
P13-1/2/3 confirmed; the P13-4 gate trip resolved negative on escalation. This leaves door (ii) from round 12:
a NON-analytic (algebraic/geometric) preparation entirely outside the single-L / dist-to-square objects.

Solver-found formula (this round, drift_pslq.py; honoring "use SAT to find formulae and validate"): the round 11
drift coefficient was re-derived by a symbolic solver rather than by hand -- sympy large-a series gives
D/Gamma = 1 + 1/(8 P^2 A^2) EXACTLY (A=a), matching round 11's hand-algebra; the odd-order terms vanish at
delta=-1 (the stationarity). (PSLQ on the truncated numeric y=D/Gamma-1 did not lock the integer relation [8,-1]
at 60 dps because of the O(1/a^4) tail; the symbolic series is the decisive, exact confirmation.)

Status: door (i) CLOSED (theta=1/2, measured 3 ways + derived). Drift law independently re-derived by symbolic
solver. Open: door (ii) non-analytic preparation. Scripts: round13.py, round13b.py, round13c.py, drift_pslq.py.

## Round 14 (3 Dec 2026): infrastructure / regulator preparation (real field Q(sqrt N)) -- the MIRROR, theta=1/2

Tests door (ii) from rounds 12-13: does the REAL-field infrastructure give a theta>1/2 preparation? The factor
sits at the palindrome-centre (distance R/2) of the principal CF cycle; SQUFOF walks it in O(N^(1/4))=O(sqrt(cycle
length)). Beating N^(1/5) needs R estimated with theta>1/2. Two routes. Scripts: round14.py, r14_B.py. Ground
truth R, h from PARI (quadregulator, qfbclassno).

### Results round 14
- (A) ANALYTIC route -- truncate L(1,chi_D), D>0 (= round 13 with a real character): envelope theta = 0.659 +-
  0.206 over 6 N (1.0, 0.60, 0.61, 0.63, 0.33, 0.77). Same noisy ~1/2 as round 13's single-character (0.581);
  no clean exponent gain. It IS the same L-truncation -> theta=1/2 (sqrt-cancellation holds for D>0 too). MIRROR.
- (B) NON-ANALYTIC route -- the CF/infrastructure itself (r14_B.py, 9 N, full CF period computed):
  * Regulator R ~ sqrt N: log R / (0.5 log N) = 0.70-0.97 (geom. mean ~0.89), wide fluctuation (small-R outliers
    R=531, 1251 -> short cycles, the lucky-easy D). So generically R=Theta(sqrt N): the principal cycle is LONG,
    no structural shortcut shrinking it below the sqrt-BSGS law. (P14-2 confirmed.)
  * CF period scaling L(D) ~ N^0.534 (predict 0.5): cycle length Theta(sqrt N), SQUFOF = sqrt(period) = N^(1/4).
  * Gauss-Kuzmin deviation (|P(a=k)-GK| for k=1..4) mean = 0.007 over 9 N: the CF partial quotients are
    MAXIMALLY RANDOM (Gauss-Kuzmin). No additive / difference-set structure in the infrastructure distances ->
    the infrastructure BSGS is sqrt-optimal (generic-group sqrt lower bound applies) -> no theta>1/2. (P14-3 conf.)
- Gate P14-4 not triggered: (A) theta not robustly >=0.6, R not << sqrt N, partial quotients not structured.

VERDICT: door (ii)-via-infrastructure is the real-field MIRROR of the closed doors -- theta=1/2. Route (A) is the
same L-truncation as round 13; route (B) hits the same additive-randomness wall as the Lehman offsets (rounds 3-7,
r'=O(1)), now seen as Gauss-Kuzmin randomness of the CF. The regulator can be estimated with theta=1/2 only (via the
analytic L), giving N^(1/5); the infrastructure's own arithmetic adds no exploitable structure.

### Study synthesis after rounds 12-14 (the unified wall)
Every named lever to beat N^(1/5) is now closed, and for ONE reason:
  - Lehman/BSGS interior (rounds 1-11): r'=O(1) -> stalls at N^(2/9).
  - resonance preparation (round 12): exponent-neutral (theta=1/2), a bounded constant not an exponent.
  - family/second-moment (round 13): theta=1/2; family averages pin the WRONG number (orthogonal to chi_{-N}).
  - infrastructure/regulator (round 14): the real-field mirror, theta=1/2, Gauss-Kuzmin-random CF.
DEEP REASON (unifying statement): any preparation that pins a SPECIFIC N's factor extracts information from ONE
object (one L-function / one search interval / one CF cycle), and single-object information costs square-root
cancellation -> theta=1/2 -> N^(1/5). Family/average tricks give sub-sqrt error only for AVERAGES, which do not
pin the one object. This is the sqrt-cancellation barrier of analytic number theory, not a fresh factoring-specific
wall -- and NOT a proof that factoring needs N^(1/5) (no lower bound exists; factoring may be in P). It is the honest
statement of why every KNOWN deterministic lever lands at >= 1/5. Beating it needs an object whose factor-relevant
information does NOT reduce to single-object square-root cancellation -- none is known, and none survived rounds 1-14.

## Round 15 — RELATION COLLECTION (the real arena): build SIQS, measure the baseline yield
Pivot OUT of the deterministic single-object arena (rounds 1-14, closed at theta=1/2 -> N^(1/5)).
The family of SMOOTH RELATIONS x^2 == smooth (mod N) is the object that genuinely escapes the sqrt-cancellation
wall -- it is WHY QS/NFS reach L[1/3] not N^(1/5). This round builds our own Self-Initializing Quadratic Sieve
and establishes the baseline we would have to beat: the smooth-relation yield, which is governed by Dickman's rho
(Canfield-Erdos-Pomerance). No new-lever claim yet -- RC15 is infrastructure + baseline; new levers are RC16+.

Factoring link: Q(x) = (a x + b)^2 - N == (a x + b)^2 (mod N), with g(x) = Q(x)/a of size ~ M*sqrt(N/2).
If g(x) is B-smooth we get a relation; enough relations -> GF(2) nullspace -> x^2 == y^2 (mod N) -> gcd(x-y, N).
SIQS reuses one a = prod of FB primes for 2^(s-1) polynomials (b = sum of +-B_i), amortizing setup.

PRE-REGISTERED PREDICTIONS:
 P15-1 CORRECTNESS: SIQS factors random semiprimes 40-70 bit; a second independent check (sympy) confirms the
       two factors multiply back to N and are prime. GATE: must factor >=5/5 test N or the round is void.
 P15-2 YIELD = DICKMAN: the smooth-hit fraction among sieve survivors matches rho(u), u = log(M*sqrt(N/2))/log(B),
       within a constant factor (0.5x-2x). I.e. our yield is CEP-governed -- the honest baseline, no free lunch.
 P15-3 COST LAW: time-to-factor grows subexponentially, consistent with L_N[1/2, 1] = exp(sqrt(ln N ln ln N)),
       NOT the N^(1/5) polynomial wall -- demonstrating the family escapes the deterministic barrier in practice.
 P15-4 CROSSOVER: SIQS overtakes Brent rho / SQUFOF (our N^(1/4)-class tools) somewhere in 50-70 bit; record where.
 GATE for RC16 (new lever): a candidate lever must beat baseline relations/sec OR total-work-to-factor by >=1.5x
       on matched N, reproducibly, else it is logged negative and we move to the next.
 Expected: a correct, CEP-governed SIQS -- the platform. The real question (can any lever beat CEP yield) is RC16+.

### Round 15 verdict -- SIQS built, baseline is Dickman/CEP (the platform is live)
Code: writeup/code/study/factor/siqs.py (sieve + GF(2) nullspace), measure.py (baseline measurement).
- P15-1 CORRECTNESS **PASS**: factors random semiprimes 40,48,56,64,72-bit, 5/5; every factor confirmed prime
  and product == N by a second check. 72-bit in ~43s on 2 cores. Relation: (ax+b)^2 == a*g(x) (mod N), one
  a = prod of s FB primes reused for 2^(s-1) b-values; GF(2) nullspace -> x^2==y^2 -> gcd(x-y,N). GATE passed.
- P15-2 YIELD IS DICKMAN/CEP: the REAL SIQS relations-per-polynomial vs the Dickman prediction
  pred/poly = sum_x rho(ln|g(x)|/ln B): obs/pred = 0.39, 0.10, 0.44, 0.05, 0.23 (40..72-bit), geomean 0.18,
  range [0.05,0.44]. Same law, one O(1) constant with size-noise -> the yield is smoothness-density-governed.
  THIS IS THE FLOOR any RC16 lever must beat. (The standalone single-b count_smooth_one_poly in measure.py
  under-counts -- integer-rounded logs + one b-value -- so its obs/pred~0.02 is a measurement artifact, discarded;
  the trustworthy number is relations/poly from the validated sieve itself.)
- P15-3 SUBEXPONENTIAL IN PRACTICE: SIQS wall-time over 48..88-bit grows as ~N^0.116 (ln-time slope 0.116/bit),
  vs N^0.25 for the rho/SQUFOF class: 85x over 48->88 bit where N^(1/4) predicts 1024x. The family-of-relations
  method grows SLOWER than the deterministic N^(1/4)/N^(1/5) wall -- it genuinely escapes rounds 1-14's barrier.
  (N^0.116 is a small-size effective exponent, not the asymptotic L[1/2,1]; the point is sub-N^(1/4) scaling.)
- P15-4 CROSSOVER NOT YET: Brent rho beats our SIQS at every tested size 48..88-bit (rho <0.4s vs SIQS 1.6-140s).
  Our Python trial-division constant is large; an optimized MPQS/SIQS crosses rho near ~100-110 bit. Honest: this
  is a correct platform whose WIN is the scaling law (P15-3), not toy-size speed. Optimizing the constant
  (targeted trial division via stored sieve hits; large primes) is the first engineering lever.

PLATFORM ESTABLISHED. The real question opens as RC16: can ANY lever beat the Dickman/CEP yield floor (P15-2)?
Candidate levers to pre-register next: (1) large-prime / cycle harvesting (1LP, 2LP) -- known big constant win;
(2) multiplier (Knuth-Schroeppel) -- raise QR density of small primes; (3) a genuinely-new smooth-yield idea.
Per the unified wall (rounds 1-14), beating the yield EXPONENT (not just the constant) is the open frontier.

## Round 16 — LEVERS on the yield (RC16): (1) large primes, then (3) the exponent attack
Platform = RC15 SIQS. Baseline yield is Dickman/CEP (P15-2). RC16 tests levers against that floor.

### RC16a -- single large prime (1LP)
Accept a candidate g(x) whose cofactor after FB trial division is a single prime pL <= lp_bound (not just 1).
Two partials sharing the same pL multiply to cancel pL -> a full relation; k partials with one pL give k-1 fulls.
Lower the sieve threshold by ~log2(lp_bound) so partials pass. Large prime enters Y (pow(pL,e//2,N)); it has
even exponent in any combined relation so it is absent from the GF(2) parity mask.

PRE-REGISTERED PREDICTIONS (RC16a):
 P16-1 YIELD: usable relations/poly (full + combined) with 1LP >= 1.5x the no-LP baseline on matched N (GATE).
 P16-2 BIRTHDAY: partial-pair cycles accumulate super-linearly as partials pile up (marginal yield accelerates).
 P16-3 TIME: net time-to-factor improves >= 1.5x at 56-72 bit.
 P16-4 EXPONENT UNTOUCHED (pre-registered NEGATIVE): 1LP is a CONSTANT win; the Dickman yield EXPONENT is
       unchanged. This is the control that sets up RC16c -- if even large primes cannot move the exponent, the
       exponent is the real target.
 GATE to RC16c: once (1) banked, attack the exponent -- an idea that makes smooth-prob decay slower than rho(u).

### RC16a verdict -- 1LP works algorithmically; wall-time needs resieving; EXPONENT untouched
Code: writeup/code/study/factor/rc16_lp.py. Matched N, no-LP vs 1LP (lp_bound=128*B):
  bits  no-LP rel/poly   1LP rel/poly   gain    partials  combined   wall-time
   52       31.90           79.75       2.50x     2492       411       0.34x (slower)
   60       70.00          105.00       1.50x     3168       225       0.16x (slower)
   68       36.89           93.47       2.53x     5251       902       0.24x (slower)
- P16-1 YIELD **PASS**: 1LP gives 1.5-2.5x usable relations per polynomial (gate >=1.5x met at all sizes), and
  needs far fewer polynomials (e.g. 68-bit: 15 vs 38). Correctness: factors 3/3, and a hard invariant check
  (Aval^2 == prod(fact) mod N) passes on 100% of relations AFTER fixing the combine bug (the shared large prime
  pL^2 was dropped from the merged factorization -> 203/302 violations; adding pL^2 -> 0 violations).
- P16-2 BIRTHDAY **seen**: combined relations are a large, growing share (411/638, 225/630, 902/1402) and partials
  pile up (2.5k-5.3k); the pairing yield rises as the partial pool grows (birthday-paradox harvesting).
- P16-3 TIME **FAIL (implementation-bound)**: wall-time got WORSE (0.16-0.34x). Cause is OUR platform, not 1LP:
  to catch partials we lower the sieve threshold by ~log2(lp_bound), which floods survivors (thousands/poly), and
  our baseline re-TRIAL-DIVIDES every survivor over the whole FB. The standard fix is RESIEVING (recover each
  survivor's factors from the sieve instead of dividing) -- then partials are near-free and the 1.5-2.5x yield
  becomes a real wall-time win. Logged as the first engineering lever (RC16b, deferred).
- P16-4 EXPONENT UNTOUCHED **confirmed (pre-registered negative)**: 1LP multiplies the usable-relation CONSTANT;
  the smooth-probability still decays as Dickman rho(u) -- the YIELD EXPONENT is unchanged. Large primes do not
  bend the curve. This is exactly the control that makes RC16c the real target: to beat subexponential you must
  make smooth-probability decay SLOWER than rho(u), which no relation-collection trick (incl. large primes) does.

### RC16c -- THE EXPONENT ATTACK (the real frontier): can any cheap family beat rho(u)?
The subexponential exponent (QS L[1/2], NFS L[1/3]) is set entirely by the SIZE Y of the numbers you test for
smoothness: smooth-prob = rho(u), u = ln Y / ln B. QS tests Y~sqrt(N); NFS shrinks Y via number-field norms ->
L[1/3]. Below L[1/3] is OPEN with no known approach. RC16c asks the sharp question in our own lab: does ANY
cheaply-generatable, factor-relevant family beat rho at its own size, or produce usable values with Y < sqrt(N)
cheaply? Test our round-12 NEAR-SQUARE family s_k = m_k^2 - 4kN (m_k=round(sqrt(4kN))), which gives valid
relations m_k^2 == s_k (mod N) since 4kN == 0 (mod N).

PRE-REGISTERED PREDICTIONS:
 P16c-1 CONTROL: random integers of size Y are B-smooth with density rho(ln Y/ln B) (validates the measurement).
 P16c-2 QS: QS values have |Y|~sqrt(N), smooth-density = rho(u_QS). L[1/2]. (baseline)
 P16c-3 NEAR-SQUARE: s_k are valid relations; predict TYPICAL |s_k| ~ sqrt(kN) >= sqrt(N), smooth-density on the
        rho(u) curve with u >= u_QS -> NO exponent gain (same L[1/2] class or worse; resonant small s_k too rare).
 P16c-4 EXPONENT WALL: no cheap family beats rho at its own size; the exponent moves ONLY by shrinking Y, and the
        only known cheap sub-sqrt(N) shrink is the NFS number-field norm. Nothing in rounds 1-16 touches L[1/3].
 GATE (escalate / real signal): a family with smooth-density systematically ABOVE rho(u) at its size, OR usable
        values with u < u_QS at comparable generation cost. Expected: WALL confirmed (honest likely-negative).

### RC16c verdict -- the exponent wall is SIZE x SIEVEABILITY (sharper than "Dickman-governed")
Code: writeup/code/study/factor/rc16c_exponent.py. N=60-bit, B=10000, 20k samples/family:
  family       geomean|Y|   u     emp_density   rho(u)     emp/rho
  CONTROL        2^30.0    2.26    1.77e-1      2.03e-1      0.87   (validates measurement)
  QS (g=Q/a)     2^43.2    3.25    1.71e-2      3.23e-2      0.53   (on the rho curve)
  QS (Q full)    2^58.8    4.42    1.71e-2      4.68e-3      3.66   (ABOVE rho: forced-smooth factor a; QS
                                                                     already exploits this by using g=Q/a)
  NEARSQ (r12)   2^35.8    2.69    9.26e-2      9.47e-2      0.98   (on the rho curve)
- P16c-1 CONTROL **PASS** (emp/rho=0.87). P16c-2 QS **PASS** (on curve).
- P16c-3 NEARSQ -- PREDICTION WRONG, HONESTLY RECORDED: I predicted |s_k|>=sqrt(N) (worse than QS). FALSE --
  the round-12 near-squares are genuinely SMALLER than QS's interval values (2^35.8 vs 2^43.2) and SMOOTHER
  (9.3% vs 1.7% density), both sitting exactly on rho(u). So on value-size alone NEARSQ beats QS.
- THE REAL WALL (P16c-4, confirmed by a sharper mechanism): every family sits ON rho(u) at its own size
  (emp/rho in [0.5,2]); none beats rho. The exponent is governed by TWO coupled quantities: value SIZE *and*
  SIEVEABILITY. QS values x->x+1 make "p | g(x)" periodic in x (an AP), so smoothness is tested by a SIEVE at
  ~O(loglog B) per candidate. NEARSQ s_k has NO arithmetic structure in k (m_k=round(sqrt(4kN)) jumps
  irregularly) -> it CANNOT be sieved -> each candidate costs a full trial division ~pi(B). Accounting at
  B=1e4: NEARSQ needs 5.4x fewer candidates (denser) but pays ~554x more per candidate (no sieve) = ~100x
  NET WORSE. Same L[1/2] exponent, worse constant. This is EXACTLY why CFRAC (small residues, no sieve) was
  superseded by QS (bigger residues, sieve), and why our round-12 resonance is a dead end for factoring.
- CONSEQUENCE: beating the exponent needs a family that is simultaneously (a) small-valued AND (b) sieveable,
  better than the NFS number-field norm (which achieves both -> L[1/3]). Nothing in rounds 1-16 does. Below
  L[1/3] remains open with no known approach. The honest true-goal frontier, stated precisely: find a
  factor-relevant family that beats the number-field norm on SIZE x SIEVEABILITY jointly -- or prove none exists.

### RC16b -- FAST SIQS via resieving (banks the 1LP yield into real wall-time)
Code: writeup/code/study/factor/rc16b_fast.py. The RC15/RC16a bottleneck was re-trial-dividing every sieve
survivor over the whole FB: O(#surv * |FB|). RESIEVING replaces it: a second pass walks each prime's two
root-APs and, at survivor positions, records that the prime divides g(x). Recovering a survivor's factorization
then costs ~(its #prime-factors), and the pass costs ~2M loglog B like the sieve itself. 1LP partials (which
flood the survivor list) become cheap, so the RC16a yield win finally shows up in wall-time.
Correctness: invariant Aval^2==prod(fact) mod N holds 0 violations; factors 5/5 (56-88 bit).
Speed vs RC15 trial-division SIQS (same N each row):
  bits   slow(trialdiv)   fast(resieve+1LP)   speedup
   56        4.40s            1.39s            3.16x
   64        8.68s            1.51s            5.73x
   72       87.66s            8.15s           10.75x   (hard N for both -> trial-div dominates -> biggest win)
   80        3.60s            1.60s            2.25x   (easy N: single-sample SIQS timing is noisy)
   88      186.48s           27.87s            6.69x
Geomean ~5x; the win grows with |FB| (trial-div cost ~|FB|, resieve cost ~loglog B). 88-bit now 28s not 186s.
VERDICT: the platform is now genuinely fast and carries 1LP for free. RC16a's 1.5-2.5x yield is realized.
This is an engineering/constant win -- the Dickman EXPONENT is still L[1/2] (RC16c unchanged).

### RC16b crossover update (fast SIQS vs Brent rho)  -- code: crossover.py
  bits    rho        SIQS-fast    winner
   92     4.48s       52.93s      rho
   96     3.41s       38.11s      rho     (rho iters noisy: 5.0M < 92-bit's 7.8M -- rho's huge variance)
  100     6.21s       88.29s      rho
  104    52.56s       94.47s      rho     (gap collapsed to 1.8x)
The N^(1/4) cost of rho finally bites at 104-bit: rho iters 8.4M->80M over 100->104 bit (time 6.2->52.6s),
while SIQS moved only 88->94s (subexponential). Extrapolating the two curves, the crossover is just above
104 bit (~106-110 bit in pure Python; optimized C crosses ~90-100 bit). This is a direct confirmation of the
RC15 scaling law: SIQS is subexponential, rho is N^(1/4), and they meet where N^(1/4) work exceeds L[1/2] work.
Our pure-Python rho constant is tiny, which is why the crossover sits higher than a C implementation's.

## Round 17 — THE L[1/3] BARRIER, quantified by SIZE x SIEVEABILITY
Make the RC16c lens a cost model. For a relation source with per-candidate smoothness-target ln-size y and
sieveability (cheap test, cost~1, or expensive, cost~pi(B)), and r smooth tests needed per relation:
  ln(cost) = ln(#candidates) + ln(cost/candidate),  #candidates ~ (B needed) / prod_j rho(u_j),  u_j=y_j/ln B,
  using Dickman ln(1/rho(u)) ~ u ln u. Minimize over B (and for NFS over sieve region E and degree d).
Read the exponent s in ln(cost) ~ C (ln N)^s (ln ln N)^(1-s). QS should give s=1/2; NFS(d) optimized s=1/3.

PRE-REGISTERED PREDICTIONS:
 P17-1 LENS RECOVERS KNOWN EXPONENTS: QS cost model -> s=1/2; NFS(d) -> s=1/3 (constant ~ (64/9)^(1/3)=1.92).
       Validates the model quantitatively.
 P17-2 LOCALIZE THE BARRIER: a diagnostic "NFS-1side" (identical geometry/degree, but only ONE side must be
       smooth) gives s<1/3. If so, the 1/3 is pinned by TWO-SIDEDNESS (needing BOTH ring-images smooth), not by
       value-size alone -> the precise breakthrough target is a SIEVEABLE family giving a relation from a SINGLE
       smooth test at sub-sqrt(N) size.
 P17-3 THE WALL: no known INTEGER family is single-side AND sub-sqrt(N) AND sieveable simultaneously (NFS needs
       two ring-images; CFRAC/near-squares are single-side but unsieveable; QS single-side but sqrt(N)-sized).
       So below L[1/3] stays open. Honest expected verdict.
 GATE: any concretely-constructible (not fictitious) family landing at s<1/3 -> escalate hard (breakthrough lead).

### RC17 verdict -- the lens recovers L[1/3]; the barrier is CANDIDATE-COUNT vs VALUE-SIZE (P17-2 REFUTED)
Code: writeup/code/study/factor/rc17_frontier.py. Asymptotic cost model (ln N = e^6..e^12), exponent s in
ln(cost) ~ C (ln N)^s (ln ln N)^(1-s):
  method           s        expected
  QS             0.510       0.500     (L[1/2], sieveable, value ~sqrt(N))
  CFRAC(unsiev)  0.504       0.500     (L[1/2]: unsieveability is a CONSTANT, not exponent -- matches RC16c)
  NFS(d opt)     0.340       0.333     (L[1/3] RECOVERED from the lens; constant C=1.82 vs (64/9)^1/3=1.92;
                                        optimal degree d grows 5->30 with N as (ln N/ln ln N)^(1/3) predicts)
  NFS-1side      0.341       <0.333?   (SAME as two-sided -> P17-2 REFUTED: two-sidedness is NOT the pin)
  DREAM(no-grow) 0.000       ->0       (if the norm did NOT grow with the sieve region, d->inf => polynomial)

- P17-1 **CONFIRMED**: the SIZE x SIEVEABILITY cost model reproduces QS=1/2 and NFS=1/3 from first principles,
  with the right NFS constant and the right optimal-degree growth. The lens is quantitatively correct.
- P17-2 **REFUTED (pre-registered hypothesis wrong, recorded honestly)**: requiring only ONE smooth side instead
  of two leaves the exponent at 1/3 (0.341 vs 0.340). Two-sidedness costs only a constant. I was wrong that it
  pins the exponent.
- THE REAL PIN (what the model actually shows, via DREAM -> s=0): the L[1/3] barrier is the coupling between
  CANDIDATE COUNT and VALUE SIZE. Any FIXED algebraic structure of degree d has norms growing as E^d across a
  sieve region of E candidates -- "more candidates necessarily means bigger numbers to factor." That single
  growth law forces the degree<->region tradeoff whose optimum is 1/3. Kill the growth (DREAM) and the exponent
  collapses to 0; keep it and no choice of d/region beats 1/3.
- THE WALL (P17-3, now stated precisely): beating L[1/3] requires a SIEVEABLE family that yields many candidates
  whose smoothness-targets do NOT grow (polynomially) with the candidate count. The two known mechanisms for
  small values are mutually exclusive with this: ALGEBRAIC norms are sieveable but grow as E^d (NFS -> 1/3);
  SEARCH families (near-squares, CFRAC) keep values non-growing & small but are unsieveable (each candidate a
  fresh modulus, no shared periodicity). No integer family is known that is simultaneously sieveable AND
  value-non-growing. That -- not two-sidedness, not value-size alone -- is the exact open problem below L[1/3].

## Round 18 — THE HUNT (reason 10x harder): is L[1/3] the floor of ALL sieveable-polynomial families?
RC17 criterion to beat L[1/3]: a SIEVEABLE family whose smoothness-targets do NOT grow with candidate count.
Reasoning chain:
 (A) SIEVEABLE => periodic "p|V(i)" => V is a POLYNOMIAL in the index (explicit roots mod p). Any deg>=1 poly
     grows. The near-square/CFRAC family is non-growing ONLY because it is a RECURRENCE with no closed-form root
     (CF of sqrt N) -> genuinely unsieveable, not an implementation gap.
 (B) The only escape inside polynomials is DIMENSION: a degree-d form in k variables over range E gives E^k
     candidates but values ~ E^d * coeff. Candidate-count outruns value-growth when k>d. This is exactly NFS
     (k=2) and the same trick as small-characteristic DLOG (bounded-degree descent via Frobenius x->x^q).
 (C) Integer analog of Frobenius/descent is the missing piece; Shor escapes via superposition (all candidates at
     once), the ultimate non-growing-sieveable family, classically unavailable.

PRE-REGISTERED PREDICTIONS:
 P18-1 Over the FULL class (dimension k>=2, degree d>=1, coeff size N^gamma with the base-m floor gamma>=1/(d+1)),
       the minimum exponent is 1/3, achieved near k=2 (NFS is exponent-optimal within explicit-polynomial sieveable
       families). GATE: if any (k,d,gamma) in the physical region gives s<1/3 robustly -> escalate hard.
 P18-2 SENSITIVITY: relaxing the coeff floor gamma below 1/(d+1) DOES lower the exponent (gamma->0 => s->0). So the
       ONLY polynomial-world lever that could beat 1/3 is smaller coefficients than the base-m construction allows
       -- which is the polynomial-selection problem, known to give only constant gains. Quantify the gamma->s map.
 P18-3 DESCENT PRIZE: a family with BOUNDED value-degree plus a per-relation descent of cost L[a] gives s<1/3 when
       a<1/3 -- modelling what an integer-Frobenius would buy (and what small-char DLOG actually gets). Confirms the
       prize is real and localizes it to "a bounded-degree integer descent", which is not known to exist.
 Expected: P18-1 wall holds (1/3 optimal in-class); P18-2/3 show the only exits are smaller coeffs (poly selection,
       constant-only) or a bounded-degree descent (the missing integer-Frobenius). Honest: no sub-L[1/3] in reach.

### RC18 verdict -- L[1/3] is the floor of the realizable sieveable-polynomial class; two honest corrections
Code: writeup/code/study/factor/rc18_hunt.py.
- P18-1 **CONFIRMED**: the physical NFS class (k=2 -- forced by a single root mod N; gamma=1/(d+1); optimize d)
  gives exponent s=0.351 (finite-x bias off 1/3, like RC17's 0.340), optimal degree growing 3->20 with N.
  NFS is the exponent-OPTIMUM of this class. Opening dimension to unphysical k<=12 gives s=0.360 >= 1/3 -- more
  dimensions do NOT break below 1/3 (k>2 would need richer structure than one root mod N provides).
- P18-2 **PREDICTION WRONG, corrected (and the wall is STRONGER than predicted)**: I expected smaller polynomial
  coefficients to lower the exponent. FALSE -- coefficients below the base-m floor N^(1/(d+1)) CANNOT ENCODE N
  (no such polynomial with a root mod N exists). So there is NO coefficient-size lever below the floor; polynomial
  selection gives only constant gains (rho_c ~ O(1)). The floor gamma>=1/(d+1) is physical and pins 1/3.
- P18-3 **DESCENT PRIZE**: a bounded-value-degree sieveable family with a per-relation descent of cost L[a] beats
  1/3 iff a<1/3. This is exactly what small-characteristic DLOG achieves (quasi-polynomial, via Frobenius x->x^q
  giving a bounded-degree descent over a linear factor base). For INTEGERS the analog is absent: Z has no small
  automorphism / no cheap bounded-degree descent relating a prime to smaller ones.

UNIFICATION (the honest deep statement of the whole study):
  The classical factoring exponent is set by CANDIDATE-COUNT vs VALUE-SIZE under a SIEVEABILITY (periodicity)
  constraint. Sieveability forces the relation values to be a polynomial of the index => they grow with the
  candidate count; the base-m floor pins how slowly (=> L[1/3], NFS optimal). The two ways to escape:
    (i)  a bounded-degree DESCENT (integer-Frobenius) -- structurally absent in Z; present in F_{q^k} (=> quasi-poly
         DLOG). This is the exact missing ingredient for sub-L[1/3] classical factoring, and a famous open problem.
    (ii) QUANTUM superposition (Shor): evaluate ALL candidates at once (period finding), the ultimate
         non-growing-sieveable family; bounded cost quantumly, exponential classically.
  Rounds 1-18 touch neither. We did not beat L[1/3] -- nothing classical does -- but we now hold a precise,
  quantified map of WHY, and exactly what a breakthrough must supply: a cheap bounded-degree integer descent.

## Round 19 — SPLIT LARGE PRIMES INTO SMALLER: does a descent cascade to a factorization?
User's question: take a large prime q in a relation and split it into smaller primes; is there a relation, and
does it cascade? This is the RC18 "integer descent" door. Honest note: my cost analysis WAVERS -- each special-q
split looks cheap (~1/rho tries) and the cofactor's largest prime looks smaller than q -- so TEST, don't reason.

Mechanics: simple QS Q(x)=(x+m)^2-N == (x+m)^2 (mod N), m=ceil(sqrt N). A large prime q divides Q(x) for x in an
AP mod q (sieveable: x == -m +- sqrt(N) mod q). So we CAN target a specific q (special-q). Splitting q gives
q * cofactor == (x+m)^2 (mod N): q expressed via a square and the cofactor's primes.

PRE-REGISTERED PREDICTIONS:
 P19-1 YES, the split relation EXISTS and generically the large prime dominates: for random Q(x), the top prime
       p1 is much larger than the 2nd p2 (Golomb-Dickman: log p2/log p1 ~ 0.2-0.3). So splitting p1 leaves
       much smaller primes. The user's intuition is correct this far.
 P19-2 BUT NO CHEAP CASCADE (the wall): eliminating large primes needs them to CANCEL across relations, which
       needs COLLISIONS among distinct large primes. Descending introduces ~as many NEW distinct medium primes as
       relations, so #distinct-prime-unknowns tracks #relations -- the system does not close faster than plain
       smoothness economics. Measure: as we descend, #relations vs #distinct large primes; predict the gap does
       NOT close cheaply (stays ~ birthday/cycle regime = the known 2LP/3LP CONSTANT gain, not an exponent gain).
 P19-3 LOCALIZE: the obstruction is NOT split-cost or size-decrease (both fine) but the PROLIFERATION of distinct
       medium primes -- a bounded-degree descent would need each split to land in a FIXED small factor base
       (as Frobenius does), not scatter into fresh distinct primes. That scattering is the integer-Frobenius gap.
 GATE: if #distinct large primes closes to <= #relations within a cheap (polylog/bounded) descent depth -> that is
       a sub-L[1/3] cascade -> ESCALATE HARD. Expected: proliferation -> wall, but RUN it because the cost wavered.

### RC19 verdict -- YES there are relations splitting large primes; the cascade WORKS but loses to lazy collection
Code: writeup/code/study/factor/rc19_descent.py (demo), rc19b_verify.py (rigorous, verified factorizations).
- P19-1 **CONFIRMED**: splitting a large prime into smaller ones is generic. Over 20k QS values (47-bit N),
  log(p2)/log(p1)=0.40 mean -- the top prime dominates, so a relation q*(rest)==A^2 (mod N) expresses q via a
  square and MUCH smaller primes. The user's intuition is correct: the splitting relation exists.
- The cascade CLOSES and FACTORS (verified): active special-q descent of every distinct large prime converges
  geometrically (new primes per level 118->74->38->14->3, terminates in 5 levels), turning an unsolvable system
  (80 rel vs 142 unknowns) into a solvable one (342 rel vs 262), and gf2_solve returns a true factor. So the
  mechanism is sound -- "split large primes into smaller" really does build a factorization.
- P19-2/3 **CONFIRMED (the wall)**: it costs MORE than doing nothing clever. Work (#factorizations) to factor N:
    bits   PLAIN       LP-PASS(passive)   DESCENT(active)
     40    FAIL(1.5M)      1343              7416   (5.5x worse)
     48    697112          1600              1538   (tie)
     56    (slow)          6252             25097   (4x worse)
     64    --             14176             15116   (FAILED within budget)
  Using large primes AT ALL is a huge win over plain QS (40-bit: plain fails, LP factors in 1343; 48-bit: ~450x
  less work). But ACTIVELY descending each prime is consistently WORSE than PASSIVELY collecting relations and
  letting cycles/collisions form for free: active descent pays ~50 special-q tries per prime AND those splits
  proliferate new medium primes to chase, whereas passive collection gets the same cancellations as a byproduct.
- CONCLUSION: the user's "split large primes into smaller" = the large-prime variation (REAL, big practical win),
  and active descent is a correct but DOMINATED way to realize it. Per RC17/18 it is a constant/polynomial effect;
  the smoothness exponent (L[1/2] QS, L[1/3] NFS) is untouched. The cascade converges only because the primes
  shrink into a FIXED factor base -- it does NOT supply the bounded-degree, fixed-small-target descent that would
  beat L[1/3]. The missing integer-Frobenius is still missing. Honest: a real mechanism, not an exponent breach.

## Round 20 — PASSIVE large-prime CYCLES: does the percolation explosion bend the exponent?
RC19: passive collection beats active descent. Push passive to the limit. Partials with large primes form a GRAPH
(nodes=large primes + a '1' node; a partial with primes {q1,q2} is an edge q1-q2; {q1} is edge q1-'1'). A CYCLE
(independent cycle; cyclomatic number = edges - nodes + components) = a combination of partials whose large primes
all cancel = one usable full relation. As partials accumulate the cycle count stays ~0 then EXPLODES (giant
component / percolation) -- the textbook 2LP/3LP super-linear yield. Question in the SIZE x SIEVEABILITY lens:
is the per-candidate usable-relation gain from this a CONSTANT (RC18 prediction) or does it grow with N (exponent)?

PRE-REGISTERED PREDICTIONS:
 P20-1 EXPLOSION EXISTS: cyclomatic number stays ~0 then rises super-linearly past a percolation threshold in
       #partials (2LP > 1LP). Usable relations (full + cycles) per candidate jumps after threshold.
 P20-2 CONSTANT, NOT EXPONENT (RC18): the per-candidate yield multiplier from 1LP->2LP->3LP is bounded (a constant
       factor, ~2-10x), and does NOT grow with N. Measure the multiplier at two N sizes; predict ~flat in N.
 P20-3 EFFECTIVE-u: large primes let the sieve accept cofactors up to lp_bound, cutting the effective smoothness
       exponent u by a constant (delta_u ~ log(lp_bound)/log B), which shrinks relative to u as N grows -> the
       benefit is asymptotically a constant factor, vanishing in the exponent. Measure delta_u vs N.
 GATE: if the per-candidate multiplier GROWS with N (not flat) -> exponent effect -> escalate. Expected: flat=const.

### RC20 verdict -- the 2LP cycle explosion is real but a DIMINISHING constant; exponent untouched
Code: writeup/code/study/factor/rc20_cycles.py. Usable relations (full + large-prime cycles) at fixed candidate
budget:
  bits  B    1LP usable   2LP usable   2LP/1LP mult   [cyc slope 1LP / 2LP]
   48   150     147          5397          36.71        1.09 / 1.50
   60   400     101          2040          20.20        0.78 / 1.79
   72   900      25           147           5.88        0.72 / 1.50
- P20-1 **CONFIRMED**: the 2LP percolation explosion is real -- cycles grow SUPER-linearly in #candidates (slope
  ~1.5-1.8 vs 1LP's ~1.0), giving a 6-37x usable-relation boost once past the giant-component threshold.
- P20-2 **CONFIRMED, gate NOT tripped**: the 2LP/1LP multiplier does NOT grow with N -- it DECREASES (36.7 ->
  20.2 -> 5.88). The benefit is a bounded (here diminishing-at-fixed-budget) constant factor, not an exponent
  effect. (The explosion onset needs ~sqrt(#distinct large primes) partials to percolate, and the prime pool
  grows with N/lp_bound, so a fixed budget gets less far past threshold as N grows.)
- P20-3 consistent: the effective-u reduction from accepting large cofactors shrinks relative to u as N grows.
- CONCLUSION: passive large-prime cycles are the textbook 2LP/3LP speedup -- a real, large CONSTANT-factor win,
  the best practical lever we found, and strictly better than active descent (RC19). But like every lever in
  rounds 15-20 it leaves the smoothness EXPONENT (QS L[1/2], NFS L[1/3]) untouched, exactly as RC18 predicts.
  The large-prime / descent / cycle family is now fully mapped: powerful constants, no exponent breach.

## Round 21 — BEAT THE SIEVE: find smooth relations by LATTICE REDUCTION (Schnorr-style), tested to the limit
Not a wall-narration round. Direct attack on the one classical idea that aspires to beat sieving: use LLL/CVP to
FIND smooth relations instead of sieving for them. If the per-reduction yield scales, it breaks the SIZE x
SIEVEABILITY lens (which claims you must sieve) and is a genuine exponent-relevant lead.
Mechanism: LLL the prime-log lattice (rows [C*round(ln p_i)] + identity). CVP toward target C*ln(kN) returns small
signed exponents a_i with prod p_i^{a_i} ~ kN. Then u=prod_{a_i>0} p^{a_i} is FB-smooth and u == e (mod N) with
e=u-kN SMALL -> test e smooth. Relation: prod p^{(u_exp - e_exp)} == 1 (mod N); a subset with all-even exponents
gives x^2==1 (mod N) -> gcd. No sieve anywhere.

PRE-REGISTERED PREDICTIONS:
 P21-1 It PRODUCES relations: some CVP targets yield e that is B-smooth; collect enough -> actually factor small N
       (VERIFY gcd). Gate: must factor >=1 N or the construction is broken.
 P21-2 YIELD vs sieve (the real test): relations per unit work (LLL+CVP+smoothness test) does NOT beat sieving as
       N grows -- the known Schnorr negative (Ducas et al. 2021). Measure relations/CVP-call and the size of e;
       predict e ~ too large (u-kN not small enough with small a_i) so smooth-rate collapses with N.
 P21-3 WHY (lens check): the lattice gives small a_i but e=u-kN is still ~N-sized unless a_i are large (then u
       astronomically large and the construction is self-defeating). So "no sieve" costs a value-size blowup --
       the SIZE x SIEVEABILITY tradeoff reappears in a new guise. If FALSE (e stays small with small a_i at scale)
       -> ESCALATE HARD, this is a real lead.
 GATE: relations/work GROWS or holds vs sieve as N scales -> breakthrough; else honest negative with the data.

### RC21 verdict -- lattice relation-finding WORKS but its values are ~N-sized; it loses to the sieve (lens vindicated)
Code: writeup/code/study/factor/rc21_lattice.py (own LLL + Babai CVP + GF(2) solve). Schnorr-style: LLL the
prime-log lattice, CVP toward C*ln(kN), read small signed exponents a_i, form u=prod_{a_i>0}p^{a_i}, e=u mod N,
relation u==e (mod N) when e is smooth. No sieve.
  bits  yield(smooth-e/CVP)  median log2|e|  log2 N   factors?
   24       6.37%                20.3          23.0    YES (2293, verified)
   32       2.23%                27.9          30.9    no
   40       0.00%                35.2          38.7    no
   48       0.00%                42.0          46.2    no
   56       0.00%                51.0          55.2    no
- P21-1 **PASS**: the construction is correct and ACTUALLY FACTORS (24-bit, verified end-to-end). Lattice
  reduction really does produce usable smooth relations with no sieve.
- P21-2/P21-3 **CONFIRMED (honest negative, lens vindicated)**: the relation value |e| sits ~4 bits below N at
  EVERY size (e ~ N/16), never near the sieve's sqrt(N). So the smoothness exponent is ~2x worse than sieving,
  and the yield collapses to 0% by 40-bit. Avoiding the sieve costs a VALUE-SIZE BLOWUP (e~N vs sieve ~sqrt N):
  to shrink e you need large exponents a_i, but that makes u astronomically large / the small-coeff LLL won't
  give them -- self-defeating, exactly as the SIZE x SIEVEABILITY lens predicts. Matches the real-world Schnorr
  debunking (Ducas et al. 2021): lattice relation-finding does not beat sieving.
- CONCLUSION: we took the boldest classical "beat the sieve" swing, built it from scratch (own LLL), verified it
  factors, and pushed it to its limit. It breaks precisely where the lens says. Not a 100x -- but a clean,
  data-backed negative that STRENGTHENS the map: the sieve's periodicity is not a convenience, it is load-bearing;
  trading it away doubles the smoothness exponent. (Open lever if ever revisited: BKZ + much larger C to force e
  small -- theory says the needed smallness is unreachable with small coeffs at scale.)

## Round 22 — ATTACK THE SIEVEABILITY WALL: small (CFRAC) values + Bernstein BATCH smoothness (no sieve, no periodicity)
The #1 swing, reasoned to the floor. The lens has two axes: SIZE and SIEVEABILITY. Rounds 15-21 showed the SIZE
axis is governed by Dickman and the SIEVEABILITY axis killed every small-value family (CFRAC, near-squares,
lattice) because "p | V(i)" is not an arithmetic progression -> no sieve -> trial division per value -> death.
But sieving is not the only way to test smoothness cheaply. Bernstein's BATCH smoothness (2004, "How to find
smooth parts of integers") detects which of M values are B-smooth in NEAR-LINEAR total time using a product tree
+ remainder tree -- requiring NO periodicity. It post-dates CFRAC's analysis. So the real question is not
"CFRAC vs QS" but: does batch detection DISSOLVE the sieveability penalty? If it does, the lens's second axis is
soft, and small NON-GROWING-value families (exactly what a sub-L[1/3] method needs) reopen. This is the
load-bearing wall of the whole study; RC22 hits it directly.

Mechanism: generate CFRAC relations from the CF of sqrt(kN): recurrence (m,d,a), A_{i-1}^2 == (-1)^i d_i (mod N),
d_i < 2 sqrt(kN) (genuinely smaller than QS's M sqrt(N), sign via a -1 column). Test the d_i for B-smoothness two
ways: (a) trial division (classical CFRAC, the historical cost) and (b) Bernstein batch: z = prod of FB primes
(squarefree), remainder tree gives r_i = z mod d_i for all i in ~O(M log M) bigint work, then FB-smooth-part =
gcd(d_i, r_i^(2^e) mod d_i) with 2^e >= log2(d_i) (only ~6 squarings/value); d_i smooth iff that == d_i. Collect,
GF(2) nullspace, gcd -> factor. Compare cost/relation of (a), (b), and our SIQS across N.

PRE-REGISTERED PREDICTIONS:
 P22-1 CORRECTNESS: CFRAC + Bernstein batch factors N end-to-end (GF(2)+gcd), verified. Gate: >=1 N or broken.
 P22-2 SIZE axis (expect PASS): at matched (N,B), CFRAC values are smaller than QS values, so CFRAC's
       smooth-yield PER CANDIDATE > QS's -- by a factor that grows with the sieve half-width M. (Re-measures the
       RC16c size advantage, now as yield.) Predict CFRAC_yield/cand >= QS_yield/cand, ratio growing in N.
 P22-3 SIEVEABILITY axis (THE SWING):
       (A) batch >> trial division: per-candidate smoothness cost with batch is amortized polylog, so CFRAC+batch
           cost/relation is far below CFRAC+trial, by a factor GROWING with the batch size. Expect PASS.
       (B) HEADLINE: does CFRAC+batch beat our SIQS in work/relation as N grows? Predicted NEGATIVE in our range:
           the sieve's true-O(1) cell update + cheap polynomial still beats CF-generation + remainder-tree
           overhead, even though CFRAC values are smaller. The sieveability penalty SHRINKS (batch helps a lot)
           but does not vanish.
 GATE / ESCALATE HARD: if CFRAC+batch cost/relation grows SLOWER than SIQS's with N (trend crossing toward
       CFRAC), the sieveability axis is dissolving -> small non-growing-value families reopen -> this is the
       100x-relevant lead; escalate. Else: honest negative that the sieveability axis is load-bearing even
       against batch detection -- which itself sharpens the frontier statement (a breakthrough needs a sieveable
       OR batch-cheap family whose values do not grow; batch-cheap is now shown insufficient here).

### RC22 verdict -- batch smoothness DISSOLVES the sieveability penalty: CFRAC+batch beats same-class sieve-QS 15-50x (same exponent)
Code: writeup/code/study/factor/rc22_batch.py (CFRAC gen + Bernstein batch smoothness + GF(2)),
rc22b_race.py (factor-race vs our SIQS), rc22c_scale.py (scaling), rc22d_fair.py (the clean confound-killer).
Smoke-tested: batch smoothness matches trial division exactly (0/2000 mismatches); CFRAC identity A^2==dsigned
(mod N) holds (0 violations); |d|<2 sqrt(N) confirmed.

- P22-1 **PASS**: CFRAC + Bernstein batch factors N end-to-end, verified, 24-96 bit (gcd checks N%f==0).
- P22-2 **PASS, strong**: at matched (N,B), CFRAC values are ~12-13 bits smaller than QS (geo|V| 2^18.8 vs
  2^31.2 at 40b; 2^30.8 vs 2^43.2 at 64b) -> CFRAC per-candidate smooth-yield is ~13-17x QS's. Real,
  implementation-independent size advantage (the RC16c fact, now measured as yield).
- P22-3A **PASS**: batch smoothness beats trial division by a factor GROWING with N (1.5x@48b -> 4.5x@84b).
  It removes exactly the per-value test cost that historically sank CFRAC.
- P22-3B **REFUTED (in the good direction)**: I predicted CFRAC+batch would NOT beat our SIQS in range. It
  DID -- 9-31x faster wall-time through 100-bit (CF ~flat 0.97-1.22s while SIQS blew up 8.7->38.5->21.6s),
  10-500x fewer candidates. BUT two confounds: (i) raw "candidates" are unequal units (a numpy sieve cell is
  far cheaper than a pure-Python CF step), so the candidate ratio FLATTERS CFRAC; (ii) our SIQS is middling
  pure-Python, so wall-time is not a fair opponent.
- **The confound-killer (RC22d, the decisive run)**: QS+batch vs CFRAC+batch -- SAME Bernstein engine, SAME
  pure-Python, SAME candidate accounting; only difference is value size. Result (CFRAC vs QS):
    bits  cand QS/CF  time QS/CF
     40      1.0x        1.3x      <- tie at tiny N (size gap negligible) = sanity check, no bug
     50      7.0x       10.8x
     60     13.0x       16.5x
     70     14.0x       17.3x
     80     39.0x       49.4x
     90     29.0x       38.9x
  CFRAC+batch beats same-class QS+batch by ~15-50x, GROWING with N, purely from smaller values.

INTERPRETATION (honest): both QS and CFRAC have values ~N^(1/2+o(1)), so BOTH are L[1/2] -- SAME exponent. The
win is the M-factor (QS's M sqrt(N) vs CFRAC's sqrt(N)); M is subexponential, lives in the o(1), grows over any
finite range but never bends the 1/2. Historically CFRAC lost (textbook L[1/2,sqrt2] > QS L[1/2,1]) ONLY because
trial division forced it to a small factor base; the smaller-values advantage was swamped by the per-value test
cost. Bernstein BATCH smoothness (post-dates CFRAC's heyday) removes that cost -> CFRAC now gets free testing AND
smaller values -> it beats same-class sieve-QS by a growing constant.

CONSEQUENCE FOR THE LENS (this is the real payoff): the SIEVEABILITY axis is NOT a hard wall -- it is a CONSTANT,
and batch smoothness dissolves it. You CAN profitably use small, unsieveable values. What remains load-bearing is
purely SIZE. The L[1/3] exponent wall is UNTOUCHED: CFRAC's values are exactly sqrt(N) (same as QS), not below,
so same exponent; beating L[1/3] still needs the one thing no integer family supplies -- NON-GROWING SUB-sqrt(N)
values (algebraic norms are sub-sqrt(N) but grow as E^d; search families are small but not sub-sqrt(N)). So RC22
is a genuine, verified 15-50x (growing) CONSTANT lever over same-class QS -- NOT a sub-L[1/3] breakthrough, does
NOT beat NFS -- and it SHARPENS the frontier: sieveability was a red herring, size is the whole exponent story.
PRIOR ART: CFRAC+batch competitiveness is likely known-in-principle (Bernstein 2004 batch smoothness; CFRAC's
smaller values are classical) and under-exploited for engineering reasons (sieving is cache-friendly/parallel,
batch has bigint overhead). NO novelty claim without a literature/Zenodo/GitHub check. No README row; status open.
