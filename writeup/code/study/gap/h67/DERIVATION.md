# gapH67: Corollary G, the exact cost of the next-gap locator (loops 544-549)

Registered 16:53:54 UTC (REGISTERED.sha256, before any run at 1e12, 1e14, 1e16). Clock at the end: see REPORT.md.

## 1. Cost of one window query

`winpar.c` (h24, variant b, z = 31) computes PP(a, a+h] mod 2 = sum over squarefree s of [D_half(floor((a+h)/s^2)) - D_half(floor(a/s^2))].
Rows s <= R = x^(1/4) with different floors are evaluated as two D_half calls each; rows above R by T-differences and bisection.
A D_half(N) call is one hull walk over the half-hyperbola points (x, floor(N/x)), x in [2*icbrt(2N)+1, sqrt N] (the code's band;
the columns below the band are summed directly, 2(2N)^(1/3) operations).

Two hull quantities of the band hull P(N):
- V(N): vertices. Law (section 90, Theorem P; real average proved): V = c' N^(1/3) ln(A/z), c' = 2^(1/3) 2I/pi^2 = 0.69253, A = sqrt N, z = 2(2N)^(1/3)+1.
- B(N): boundary lattice points = sum over hull edges of their lattice length = number of primitive steps a hull walk must take.
  Per direction v the walk takes (N_first - 1)^+ steps, N_first the number of lattice points on the first non-empty lattice line
  (h42's line model: W_m = 2 sqrt(2(m+phi)/lambda), d_m = ||theta_0 + m s||, points = floor(W/2 - d) + floor(W/2 + d) + 1 if d <= W/2).
  Hence (derived, same direction sum as section 70, Lemma 6)
      B = C_B Omega,  C_B = (2/pi^2) I_B,  I_B = int_0^infty lambda^(-1/3) E[(N_first - 1)^+] dlambda.
  Monte Carlo (ib_mc2.py, two seeds, 200k samples per node, grid 1e-4..500 in steps of 0.05 in log lambda, head law
  E[steps] = 1.875 lambda^(-1/2) for lambda -> 0 (measured constant 1.872-1.883 on the eight smallest nodes), tail 8/(3 lambda^2)):
      I_B = 11.3524, 11.3599  ->  I_B = 11.356 +- 0.004;  the same run gives I_edge = 2.7120, 2.7134 (section 68: 2.712520).
      C_B = 2.3011,  c'_B = 2^(1/3) C_B = 2.899 (hyperbola band: B = c'_B N^(1/3) ln(A/z)).
  Finite size: the integrand lambda^(-1/3) E[steps] ~ 1.875 lambda^(-5/6) near 0, so the directions below the smallest lambda present
  (one primitive vector per lambda-cell fails below lambda_min ~ |u|^3/rho, which in the band runs from ~N^(-1/2) at x = sqrt N to
  ~N^(-0.23) at x = N^0.41) remove a share ~ lambda_min^(1/6): a correction of order N^(-1/12) to N^(-0.04), i.e. 10-20 % at
  N = 1e9-1e16 and slowly decaying. For V the same cutoff costs lambda_min^(2/3): negligible. So the step count needs the
  direction-exact model, not the asymptotic law:
      B_model(N) = sum over primitive (q, p') with tangent in the band of E[steps](lambda_v),  lambda_v = 2 (qp')^(3/2)/sqrt N
  (model_B.py; tables model_*.log on the grid N = 10^(k/10), k = 40..162; V_model(N) = sum P_edge(lambda_v) likewise).

Exact check against Python hulls (hullcheck.py, hullcheck2.py; monotone chain, gcd lengths):

| N | V exact | V_model | V law | B exact | B_model | B law | B/edge | C walk ESEG | ESEG/B | C EVERT | EVERT/V |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e9+7 | 1703 | 1781 | 1752 | 6235 | 5851 | 7335 | 3.66 | 6689 | 1.073 | 1892 | 1.111 |
| 1e10+19 | 4408 | 4410 | 4347 | 15072 | 15264 | 18198 | 3.42 | 16523 | 1.096 | 4888 | 1.109 |
| 1e11+3 | 10561 | 10734 | 10598 | 38381 | 36861 | 44400 | 3.63 | 42140 | 1.098 | 11722 | 1.110 |
| 1e13+37 | 60861 | 61280 | 60630 | 217001 | 217070 | 253900 | 3.57 | 248808 | 1.147 | 68307 | 1.122 |
| 1e14+31 | 142467 | 144365 | 143000 | 522428 | 521906 | 598700 | 3.67 | 604862 | 1.158 | 159617 | 1.120 |

B_model is exact to 0.1 % at 1e13 and 1e14 (-6 %, +1 %, -4 % at the three small N: single-N scatter at small T); V_model
over-predicts by 0.7-4 % (uniform-phase model; the per-direction P^(s) of section 66 would be closer).
The C walk is NOT one step per boundary point: it takes 7-16 % more steps than B and reports 11-12 % more direction changes
than V, with the excess growing slowly with N (an implementation property of the Stern-Brocot stack walk: the search for the
next edge direction spends steps that are not hull steps). OPS (inside/steeper tests) = 4.9-5.0 x ESEG at every N.

## 2. Corollary G

Setting: p prime, z = 31, the locator's queries are the windows between consecutive 31-rough offsets of p up to p' = nextprime(p);
Q(p) queries (telescoping: Q = number of 31-rough integers in (p, p'], mean over a range u omega(u) = 1/s_31, s_31 = 0.1529 per unit gap,
section 46). Every D_half call of the procedure has N = floor((p + a)/s^2) with 0 <= a <= p' - p.

Row factor (derived). For a window of length h and a uniform start, row s survives with probability min(1, h/s^2) (a multiple of s^2
in the window). With B(N/s^2) = B(N) s^(-2/3) (1 + o(1)) (the ln factor changes by O(ln s / ln N)), the hull cost of one query is
      cost(query) = 2 F(h) B(p) (1 + o(1)),  F(h) = sum over squarefree s of min(1, h/s^2) s^(-2/3),
and for h -> infinity (sum_{s sqfree <= S} s^(-2/3) = (18/pi^2) S^(1/3) + zeta(2/3)/zeta(4/3) + o(1), tail (6/pi^2)(3/5) S^(1/3))
      F(h) = (6/pi^2)(18/5) h^(1/6) + zeta(2/3)/zeta(4/3) + o(1) = 2.189 h^(1/6) - 0.680 + o(1)
(exact F: 2.221 at h = 6.5, 2.862 at 20, 4.020 at 100, 6.246 at 1000; the asymptotic form is within 0.2 % from h = 100).
Comparison with section 32's "7 x^(1/3) h^(1/6)": that counted the code's operations with the asymptotic 2 sum (x/s^2)^(1/3):
in operations, 2 F(h) x 4.9 (ops per step) x 2.899 x 0.87 (finite-size B) = 2 x 2.189 x 4.9 x 2.52 = 54 h^(1/6) x^(1/3) ln(A/z);
with ln(A/z) ~ 8-9 at 1e12-1e16 this is 430-490 h^(1/6) x^(1/3); section 32 measured ops/(x^(1/3) h^(1/6)) = 59-124 at 1e9-1e14
with its own (Python) counter, "7 ... times the hull's logarithm" was a rough form. The present constants are the exact ones.

Theorem L (section 90, L_hyp): all endpoints p + a of one locator run lie within the gap g <= p^0.525, far inside one block
Delta = p^(1/3 - o(1)), so every endpoint hull at scale p has V = V(p)(1 + o(1)) and B = B(p)(1 + o(1)); the rows s >= 2 are hulls
at scale p/s^2 with the same property. Theorem P (section 90): for almost all primes p (density one in windows of length p^theta,
theta > 7/12), V(p) = c' p^(1/3) ln(A/z)(1 + o(1)).

COROLLARY G (proved modulo the routine assembly of Theorem P for the vertex count; the step count B is "derived + computed":
its average law B = C_B Omega follows from the same direction sum as Theorem 1 of section 70 once E[(N-1)^+] replaces P_edge,
which the proof of Lemma 6 there allows verbatim since E[(N-1)^+] <= W_0 + 1 is integrable against lambda^(-1/3) at 0;
the almost-all transfer is identical). For almost all primes p:
      hull vertices visited by the locator  = (1 + o(1)) 2 F_p c' p^(1/3) ln(A/z) Q(p),
      hull steps (boundary points) visited = (1 + o(1)) 2 F_p B_model(p) Q(p) -> 2 F_p c'_B p^(1/3) ln(A/z) Q(p) as p -> infinity,
where F_p = (1/Q) sum over the run's windows of F(h_i) (mean over the rough-gap windows; 1.87-1.94 measured at z = 31),
Q(p) has mean 1/s_31 per unit gap, and the asymptotic constants are c' = 0.69253 (vertices), c'_B = 2.899 (steps) with the
finite-size factor B_model/B_law = 0.86, 0.87, 0.89 at 1e12, 1e14, 1e16. In words: the sieve-free next-gap procedure costs
exactly (2 F(h) c'_B) x^(1/3) h^(1/6) ln(A/z) hull steps per query at almost every prime, with every constant explicit.
Every prime needs (V'_hyp) (sections 86, 94, 97).

## 3. Registered test (PREDICTION.txt, sha efdf167b..., 16:53:54 UTC; runs 16:54-16:57 UTC)

200 starts uniform in [X, X + X^0.6], nextprime by the locator, per-call counters (run.py, predict.py). Ratios over calls with N >= 1e8.

| X | calls | C1 EVERT/V_model | C2 ESEG/B_model | C3 s=1 spread mean / max | C4 off 5 % | C5 total ESEG / 1.09 B_model | C6 queries per unit gap | mean Q | gap | sec/prime | ops/prime |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e12 | 5262 | 1.104 (sd 0.009) | 1.117 (sd 0.016) | 0.03 % / 0.11 % | 0 (max 1.6 %) | 1.026 | 0.1615 | 3.86 | 23.9 | 0.020 | 7.7e6 |
| 1e14 | 5696 | 1.110 (sd 0.005) | 1.146 (sd 0.013) | 0.005 % / 0.02 % | 0 (max 0.8 %) | 1.056 | 0.1662 | 4.26 | 25.6 | 0.119 | 4.9e7 |
| 1e16 | 7972 | 1.114 (sd 0.003) | 1.177 (sd 0.014) | 0.001 % / 0.005 % | 0 (max 0.9 %) | 1.086 | 0.1592 | 5.77 | 36.2 | 0.905 | 3.8e8 |

C1 pass 3/3 (band [1.07, 1.15]); C2 pass at 1e12, FAIL at 1e14 and 1e16 (band [1.04, 1.14]); C3 pass; C4 pass; C5 pass at 1e12,
FAIL at 1e14, 1e16 (band [0.96, 1.04]); C6 pass at 1e12, 1e16, fail by 0.001 at 1e14; C7 wall exponent 0.414 (pass), ops exponent
0.423 (fail by 0.003). Total 15 of 21 clauses.

Diagnosis of the C2/C5 failures (section 1 table, computed after registration): B_model is exact to 0.1 % at 1e13-1e14 against
Python hulls, while the C walk's ESEG/B grows 1.07 -> 1.16 from 1e9 to 1e14 (extrapolated 1.18 at 1e16): the registered
constant overhead 1.09 was wrong, the hull law was not. The vertex-side overhead grows too, slowly (1.11 -> 1.12), inside C1's band.
C3 shows Theorem L constancy far beyond the registered bound: the endpoint hulls of one run differ by 1e-5 to 3e-4 relative.
Per-prime totals have sd 0.9-1.0 of the mean: the cost is dominated by the gap length through Q(p).

Row factor measured: steps per prime / (2 Q x s = 1 steps) = 1.924, 1.928, 1.956 against the model's actual-window value
1.866, 1.899, 1.944 (3 %, 1.5 %, 0.6 %); rows per query 3.31, 3.26, 3.33.

Wall time per prime 0.020, 0.119, 0.905 s: exponent 0.414 between 1e12 and 1e16, equal to 1/3 plus the logarithms
(ln(A/z)^2 grows as 1.78 over the range, worth 0.063 in the exponent) plus the x^(1/4) T-part.
