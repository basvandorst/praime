# h197: other paths to 48 that avoid Theorem N on the top third (loops 1211-1218)

Files: PREDICTION.txt + REGISTERED.sha256 (10:05:xx UTC, before the run), tophull.py, tophull.json.
Plain-text math. Labels on every claim.

## 0. What 48 requires (recalled from the notes)

- The locator needs pi(Y+h) - pi(Y) mod 2 = (1/2) sum_s mu(s) [D((Y+h)/s^2) - D(Y/s^2)] mod 2 via sum 2^omega mod 4,
  with D(N) = 2 S(N) - floor(sqrt N)^2, S(N) = sum_{x <= sqrt N} floor(N/x). D(N) mod 2 = floor(sqrt N) mod 2 is free
  (d(n) odd iff n is a square); D(N) mod 4 is S(N) mod 2, which is what the hull walk computes exactly over the band
  z < x <= A (the part x <= z costs z directly). The cost is the vertex count V(N) of the lower hull of (x, floor(N/x)+1).
  [recalled, PLAN section 0 and WINDOW cost law; the mod-4 bookkeeping derived here, proved]
- Theorem D: cost p^(1/3+o(1)) at every prime (published hull bound). Theorem K: the exact constant c' at every Y for
  X <= Y^(1/3+1/27). 48 = the exact constant at every Y on the whole band (sections 216, 235); the top third
  X in [Y^(4/9), Y^(1/2)] carries log measure (1/18)/(1/6) = 1/3 of ln(A/z), hence 1/3 of mu. [recalled]

## PATH 1: change the band (refuted as a saving; one positive measurement)

(a) Symmetry. For B < A = isqrt(N): sum_{B < x <= A} floor(N/x) = (A - B) A + sum_{A < y <= N/B} (floor(N/y) - B).
Proof: count lattice points (x, y) with B < x <= A, y <= N/x, split at y <= A; the part y > A is counted by columns y
after the swap, and N/y < A there. [proved] The hull of the mirrored columns is the mirror image of the same hull: the
restricted walks on (B, A] and (A, N/B] gave 380/381, 417/418, 410/411, 370/371, 428/429 vertices at five N near 1e8
(P3 held: difference exactly 1, the far endpoint). [computed] So the top third of the band in x IS the hull on
y in (A, N/B]; no cheaper object appears. The Dirichlet split at any other U puts the same region into the y-sum.
D(N) mod 2 is free, D(N) mod 4 is not: no other exact identity for S(N) mod 2 is known to us (every elementary method
for D(N) costs N^(1/3)). [derived; the "no identity" part is a literature recall, not a proof]

(b) Continued fractions. At Y = 679688124 the top-third hull has 694 edges with 694 distinct primitive directions, all
slopes >= 1, denominators up to 92: not the convergents of one number (that would give O(log Y) = 30), but the Farey
density count of Balog-Barany. Consistency: 0.6925 Y^(1/3) ln(A/B) = 0.5497 (2Y)^(1/3) ln(A/B) = 0.5497 * Omega(arc),
Omega = integral of (f'')^(1/3) with f = Y/x, the planar constant of sections 70-73. [computed; identity checked]

(c) The law on the top third (registered P1, P2, both held): 30 random Y in [1e8, 1e9]: V_top / (0.6925 Y^(1/3) ln(A/B))
mean 1.0031, min 0.965, max 1.039 (predicted mean in [0.95, 1.05], range [0.5, 1.5]). Y = 1e12: V_top = 10597 against
10631 (ratio 0.9968, predicted +-10 %); accelerated walk 0.065 s, 291 weighted ops per vertex, 3.08e6 ops in all.
[computed] The spread of 2 % at 1e8-1e9 is the single-Y fluctuation of the top third itself; it is small, but a
measurement is not a theorem. Verdict for 48: PATH 1 gives no way around the top third.

## PATH 2: go conditional

(i) Exponent pair conjecture (eps, 1/2+eps): each frequency sum sum_x e(hY/x + rY/x^2) over the top third is in the
exponent-pair class (relative perturbation of the r-term <= 12.5 Y^(-1/6)/eps, h191) and would be << X^(1/2+eps); but
the tilted part pays ||w||_1 = 0.2-0.3 K0 frequencies (sections 225, 234), so the bound is K0 X^(1/2) = Y^(1/3) at
X = Y^(4/9) and larger above: the conjecture gives Theorem K up to Y^(4/9-eps) and nothing on the top third. [derived]

(ii) Voronoi / divisor conjecture in progressions. The narrow sum's phases 2m sqrt(Y N/k) = 2 sqrt(nu Y)/k with
nu = m^2 N k are the Voronoi dual frequencies of the divisor problem modulo k (Delta(Y; k, a) ~ (Y/k)^(1/4) sum_nu
d(nu) S(a, nu; k) nu^(-3/4) cos(4 pi sqrt(nu Y)/k - pi/4), S Kloosterman; recalled, confidence 0.8), restricted to
nu = 0 mod k and weighted by the narrow-passage indicators w(k, j, n), which depend on Y through the cells of {Y/x^2}.
A pointwise hypothesis on Delta(Y; k, a) (the conjecture (Y/k)^(1/4+eps), uniformly for k <= 1.14 Y^(1/6)) controls the
d(nu)-weighted full series, not a Y-dependent sub-series. No coefficient-free hypothesis can: with bounded coefficients
allowed to depend on Y, sum_N c_N e(2 sqrt(YN/k)) equals #N for c_N = e(-2 sqrt(YN/k)), so "square-root cancellation
for every bounded coefficient sequence" is false, and any implication must use the definition of the passages. [proved]
The known unconditional results (Delta(x; q, a) << (x/q)^(1/3)-type; Huxley 131/416 at q = 1) are statements about the
marginal part M, already settled at every Y. [recalled] Conditional theorem available today: none beyond "under the
exponent pair conjecture, the exact constant at every Y for X <= Y^(4/9-eps)" (two thirds of the band in log measure,
sections 197, 200). The hypothesis that gives the top third is Theorem N itself, in any clothing: sum_x Psi(Y/x, Y/x^2)
<< X^(1-delta) for the specific two-variable sawtooth Psi = Phi with zero mean in the second variable. Not in the
literature as a conjecture. [derived]

(iii) Probabilistic model: square-root cancellation at every tested Y (2027 structured Y, section 226) is evidence, not
a proof; the plan's labels exclude it for a point. [recalled]

## PATH 3: change what counts as 48

The plan's cost requirement for the locator (p^(1/3+o(1)) deterministic, every prime) is met by Theorem D. The point 48 is
the exact constant as a theorem at every Y (score rule of section 178: a positive fraction of the band with eta bounded
below by a proved pair gave 47; the whole band is 48). A per-Y certificate exists trivially: run the walk. At Y = 1e12
the top third costs 10597 vertices, 291 weighted operations each, 0.065 s in Python; the brute-force monotone chain
agrees exactly at five Y near 1e8 (P4 held). [computed] This proves the cost at that Y and nothing at any other Y; a
referee would say: a computation, not a law, and the law is what 48 names. If the rule were "an exact, checkable cost
at the prime where the locator runs", 48 would be free and meaningless; the rule as written does not allow it.
Verdict: PATH 3 cannot give 48.

## Honest answer

None of the three paths gives a defensible 48. The top third cannot be swapped away (PATH 1: it is the same hull by the
mirror identity), cannot be bought from a standard conjecture (PATH 2: the exponent pair conjecture stops at Y^(4/9)
because of the K0 weight mass; the divisor conjecture in progressions does not see Y-dependent passage weights), and
cannot be replaced by a certificate (PATH 3: the rule names a theorem). The one thing added: the vertex law with its
constant holds on the top third alone with a 2 % spread at 1e8-1e9 and to 0.3 % at 1e12 (registered), so the top
third is not where a counterexample hides; it is where the proof is missing.
