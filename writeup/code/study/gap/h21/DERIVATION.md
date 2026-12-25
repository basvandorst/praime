# gapH21: in which model is x^(1/3) a floor for the s = 1 window term? (loops 313-316)

Object. W = (p, p+h], A = floor(sqrt(p+h)). The s = 1 term of the window parity is the
pair count P(W) = #{a < b : ab in W} mod 2 = sum_{n in W} floor(d(n)/2) mod 2.
Script: part2_stats.py (output part2_output.txt, part2.json). Labels: proved / derived /
computed / heuristic / recalled (literature from memory, not re-read) / refuted.

## Part 1. Information content and the right model

(1a) Residue identity (proved; 300 random windows p in [1e4, 1e6], h in [1, 60], 0 failures).
Write r_a = p mod a and A0 = floor(sqrt p). Then

  P(W) = sum_{a <= A0} floor((r_a + h)/a)  +  sum_{A0 < a <= A} (floor((p+h)/a) - a + 1)  -  (A - A0).

Proof: #{(a, b): a <= b, ab in W} = sum_{a <= A} [floor((p+h)/a) - max(floor(p/a), a-1)]; for
a <= A0 the max is floor(p/a) and floor((p+h)/a) - floor(p/a) = floor((r_a + h)/a) (write
p = qa + r_a); for A0 < a <= A, floor(p/a) < a; subtract the A - A0 squares in W to pass from
a <= b to a < b. The middle sum has at most one term when h < 2 sqrt p + 1. So P(W) mod 2 is an
explicit function of (r_a)_{a <= A0}, A0 and A: a function on the product of the residue rings
Z/a, a <= sqrt p, plus the two square roots. It does not involve p mod a for a > A.

(1b) Which residues matter (proved). For a <= h the term floor((r_a + h)/a) takes the values
floor(h/a) or floor(h/a) + 1 (or more, for a < h; every residue class matters). For a > h it is
0 or 1, and equals 1 iff r_a >= a - h iff (-p) mod a in {1, ..., h} iff a | p + t for some
1 <= t <= h. Hence

  P(W) = sum_{a <= h} floor((r_a + h)/a) + N(p, h; h, A0) + (boundary) - (A - A0) mod 2,
  N(p, h; z, A0) = #{a in (z, A0] : (-p) mod a in [1, h]}   (section 34's near-divisor count).

The first sum costs h residue evaluations; the whole cost sits in N.

(1c) Query models collapse (proved; crt_check.txt). Suppose the algorithm may ask for p mod a
(or floor(p/a)) for any a <= A at unit cost. Take a_1 = A0, a_2 = A0 - 1 (coprime) and a_3 the
largest a < A0 - 1 coprime to both; a_3 >= A0 - 11 for all p < 3e5 checked, and a_1 a_2 a_3 > p
for every p >= 49 (checked to 3e5; for large p, a_3 >= A0 - O(log A0) and the product is about
p^(3/2)). So THREE residue queries determine p by the Chinese remainder theorem, after which
the answer is a function of the queries alone. Therefore no query-complexity lower bound above
3 exists in any model that returns exact residues or floors: the hardness is computational, not
informational. (The information content is one bit; the input has log_2 x bits.) The
"indicator model" (the algorithm gets only I_a = [(-p) mod a in [1, h]]) escapes the collapse
but cannot express the hull walk, which reads floor values: too weak, while the residue model
is too strong.

(1d) The honest hierarchy of models (derived):
 - Hull-walk model: algorithms that visit the lattice hull of the shell (vertices, edges) in
   any lattice coordinates. Cost Theta(affine perimeter) = Theta(x^(1/3)) for the band (section
   38, registered). This is the only model with a proved power-of-x floor, and it is a model
   of one algorithm family, not of all algorithms.
 - Straight-line programs over Z with +, -, *, comparisons and floor division, unit cost.
   Here the lattice algorithm costs x^(1/3) polylog, per-candidate factoring h x^(1/5), AKS
   h polylog (for the full PP parity; for the pair count one needs d(n) mod 4 per n, i.e.
   factoring-type work). Known lower bounds in this model (Mansour, Schieber, Tiwari, SIAM J.
   Comput. 1991, "Lower bounds for computations with the floor operation"; recalled) are of
   order sqrt(log log n) for problems like gcd: nothing of size x^c is provable today, and a
   floor of x^c for a one-bit function of p would be a circuit lower bound far beyond the state
   of the art. Statement: in this model "x^(1/3) is a floor" is unprovable by any known
   technique; the plausible truth is the opposite (polylog per candidate exists for primality).
 - A middle model worth defining (ours, proposal): "global arithmetic": straight-line programs
   as above in which every floor division has divisor <= x^(1/2) and the algorithm never
   forms p + t for 1 <= t <= h as a divisor or a gcd argument (no operation on an individual
   window number). The hull walk lives here; sieves, trial division, AKS and Pollard-Strassen
   on p + t do not. Provable statement in this model: NONE beyond the hull-walk result; the
   model is not closed under the CRT collapse of (1c) (three residue queries are legal and
   determine p, after which the program may compute anything by arithmetic on p alone), so
   lower bounds in it reduce to the general model. Conclusion (proved by (1c)): there is no
   natural restriction on the ACCESS to p that separates "candidate-free" from "candidate"
   algorithms; the distinction is about which numbers are divided, not which residues are read.

So the sharp characterisation is: x^(1/3) is a floor exactly for the class of algorithms whose
work is organised along the hull (affine invariance, section 38); outside that class the lower
bound question is the general arithmetic-circuit lower bound problem, open.

## Part 2. Structure of F(p) = N(p, h; h, A) mod 2 (computed; p in [1e6, 1e6 + 1e5), h = 20,
band (20, 1000] with A fixed at floor(sqrt 1e6); the <= 50 boundary rows above sqrt(1e6) are
left out on purpose, so F here is the band term of section 34, not the full pair count)

 - mean number of nonzero rows per p: 77.75 (predicted h ln(A/h) = 78.24): the sum is sparse,
   78 ones among 980 rows.
 - P(F = 1) = 0.4996 +- 0.0016: equidistributed.
 - Derivative identity F(p+1) - F(p) = d_band(p+1) + d_band(p+h+1) mod 2, d_band(n) = #{a in
   (h, A] : a | n}: 400 trials, 0 failures (proved in general: a leaves the count iff a | p+1,
   enters iff a | p+h+1). Hence F(p) = G(p+h) xor G(p) with G(y) = sum_{a in band} floor(y/a)
   mod 2: checked on all 1e5 values, 0 failures.
 - Autocorrelation of F: lag 1: +0.0747 (noise 0.0032, i.e. 23 sigma); lags 2..1000: within
   noise (|acf| <= 0.0085). Explanation (derived): F(p+1) = F(p) iff e(p+1) = e(p+h+1) with
   e(n) = d_band(n) mod 2; G has lag-1 acf 0.2516, i.e. P(e = 1) = 0.374 (numbers with an EVEN
   number of band divisors, mostly zero, are the majority); with independent e's the lag-1 acf of
   F is 1 - 4q(1-q) = 0.063 vs 0.075 measured: the small excess is the correlation of e(n) and
   e(n+h). This is a LOCAL structure: it is the divisor parity of single numbers, i.e. exactly
   the per-candidate information. It gives 0.4 % of a bit about F(p+1) from F(p): useless for
   computing F.
 - No periodicity: class-mean spreads modulo 2..24 all within the expected range of the maximum
   of q normals; largest Fourier peak 10.9 times the mean against 10.8 expected for white noise
   of this length; block means 0.495-0.505; longest run 18 (fair coin 17.6).
 - The sparse-sum view (derived): N is a sum of 980 indicator rows with 78 ones; group testing
   needs cheap sub-sums over row sets; the only cheap sub-sums are hull sub-sums (sublattices of
   index q at cost (x/q^2)^(1/3) each, q of them: total q^(1/3) x^(1/3), worse). The Fourier view
   (derived): D_band(y) = y H_band - sum_a {y/a} - (correction), so the parity needs
   sum_{a in band} {y/a} to absolute error 1/2; with {t} = 1/2 - sum_k sin(2 pi k t)/(pi k) the
   truncation at K leaves an error of order (A - h)/K in the worst case, so K ~ A terms, each an
   incomplete exponential sum sum_a e(k y/a) whose fast evaluation is the B-process = the
   Voronoi/hull transformation again (Li 2026's N^(9/28) is this route plus edge factoring). No
   saving without a new way to evaluate incomplete sums e(ky/a).

Verdict of Part 2: F is a fair coin with a 7.5 % lag-1 memory that is itself local
divisor information. No global structure (period, drift, spectrum) exists to exploit.

## Part 3. The frontier between local and global methods (derived; exponents from the
literature as marked)

Per-number costs (recalled, with the confidence stated):
 - AKS / deterministic primality: polylog per number (sure).
 - Deterministic factoring: Pollard-Strassen N^(1/4) polylog (sure); Hittmeir 2021, "A
   babystep-giantstep method for faster deterministic integer factorization", N^(2/9) (fairly
   sure); Harvey 2021, "An exponent one-fifth algorithm for deterministic integer
   factorisation", Math. Comp., N^(1/5) polylog (fairly sure); Harvey-Hittmeir 2022 a log-log
   speedup of the same exponent (fairly sure). Randomised: subexponential (sure).
 - d(N) and the exponent multiset: Shallit-Shamir 1985 (IPL) show polynomial-time equivalence
   of computing d(N) with computing the exponent multiset (recalled; equivalence of d(N) with
   factoring is NOT known; squarefree testing is open; sigma(N) is equivalent to factoring by
   Bach-Miller-Shallit 1986, recalled). So d(N) mod 4 for one N by the hull (x^(1/3)) is
   dominated by factoring N (N^(1/5)) already for a single number.

Window costs (h numbers at scale x):

 | method                                   | cost                    | what it gives            |
 |------------------------------------------|-------------------------|--------------------------|
 | lattice tower (sections 32, 34)          | x^(1/3) h^(1/6) polylog | PP(W) mod 2, exact       |
 | per-number AKS                           | h polylog               | every prime in W         |
 | per-number factoring (Harvey)            | h x^(1/5) polylog       | every d(n) in W          |
 | per-number Pollard-Strassen              | h x^(1/4) polylog       | every d(n) in W          |
 | batch trial division (Bernstein 2004)    | (B + h log x) polylog   | factors <= B of all n    |
 | batched Pollard-Strassen (gapH20, open)  | x^(1/4) polylog, h <= x^(1/4) | band divisors of all n |

Crossovers (derived): lattice beats Harvey-per-number iff x^(1/3) h^(1/6) < h x^(1/5) iff
h > x^(4/25) = x^0.16; beats Pollard-Strassen-per-number iff h > x^(1/10); is never cheaper
than batched Pollard-Strassen if that claim holds (x^(1/4) < x^(1/3) h^(1/6) for all h >= 1).
Batch trial division to B = x^(1/3) matches the hull's exponent but finds only small factors;
complete factorisation by trial division needs B = x^(1/2).

Consequence for rung E (derived): the next-gap window h ~ ln x lies deep in the regime where
per-candidate methods win (polylog vs x^(1/3)); the lattice route's niche is h > x^0.16, the
long-interval regime of Polymath 4 and Lelechenko. "Candidate-free" buys cost independent of h
(up to h^(1/6)), not a lower cost per gap. Rung E (polylog per gap) cannot be reached by any
method whose work is organised along the hull (Part 1), and no known lower bound forbids it
for arithmetic algorithms in general; the only known polylog methods are per-candidate.

## Classical vs ours
Classical: the hyperbola identities, CRT, Dirichlet/Voronoi, the deterministic factoring
exponents, Bernstein's batch methods, Mansour-Schieber-Tiwari, Shallit-Shamir. Ours: the
3-query CRT collapse of every residue-access model (1c), the statement that the floor is a
property of the hull-organised class only (1d), the measured structure of F (lag-1 memory
explained as local divisor parity, nothing global), and the crossover table h = x^(4/25).
