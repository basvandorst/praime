# Parity locator with a z-wheel: cost law (loops 235-237, fork gapH2)

Setting: p prime near x, next prime p'. The parity locator (GAP_25DEC.md section 3) asks "pi(y) mod 2" at candidates y > p until the parity flips. A candidate y = p + d with gcd(p + d, z#) > 1 is composite (it has a prime factor <= z < y), so it is never the next prime and never needs a query. Querying only the z-rough candidates is exact: the first z-rough y > p with flipped parity is p'. (proved: every integer in (p, p') is composite; the z-rough ones among them are queried, the others skipped; p' itself is z-rough since p' > z.)

## (a) Telescoping identity (proved)
Let p_1 < ... < p_N be the consecutive primes located (p_1 the first prime of the range, p_N the last target). The queries for the step p_i -> p_{i+1} are exactly the z-rough integers in (p_i, p_{i+1}]. The intervals are disjoint and cover (p_1, p_N], so
   total queries = #{m in (p_1, p_N] : m z-rough}.
Mean queries per located prime = (rough count in the span) / (N - 1). With the PNT density of primes and the density prod_{l<=z}(1 - 1/l) of z-rough integers (exact for ranges that are long compared with z#, otherwise the actual rough count of the range, computable from the small primes alone), for fixed z:
   E[queries] -> ln x * prod_{l<=z}(1 - 1/l) = ln x * e^{-gamma}/ln z * (1 + o(1))   (Mertens; derived).
The parity at p itself: one extra query the first time; in a chain of locates it is known from the previous step (the flipped value), so it costs nothing (proved, bookkeeping).

## (b) z growing with x: E[queries] = 1/s_z (derived; theorem-level given PNT and Buchstab)
With u = ln x / ln z, the density of z-rough integers near x is omega(u)/ln z (Buchstab), so the expected number of z-rough integers in a gap of mean length ln x is u*omega(u). Section 2 of GAP_25DEC.md defines s_z = 1/(u*omega(u)) = P(a z-rough integer near x is prime). Hence
   E[queries per prime] = u*omega(u) = 1/s_z.
The locator's query count and the information budget R(z) = h(s_z)/s_z are the same function of (x, z): the number of z-rough candidates per prime is the number of "coin flips" of probability s_z until the first success, and its mean is 1/s_z. At z = sqrt(x) every rough integer is prime: exactly 1 query. For 2 <= u <= 3: u*omega(u) = 1 + ln(u - 1).
Status: identity (a) proved; the passage to 1/s_z uses the Buchstab density (classical) and the PNT; registered below.

## (c) Cost law (derived; constants heuristic)
Filtering: per prime p compute p mod l for every prime l <= z (pi(z) ~ z/ln z reductions), then sieve the window (p, p + G] (G ~ a few ln x) by the residues: G * ln ln z marks. Filter cost F(z) ~ z/ln z + G ln ln z, dominated by z/ln z for z > ln x.
Parity query: x^{5/12} (measured x^{0.45..0.47} in the range reached; PROOF_512 bound x^{5/12} log x).
   C(x, z) = z/ln z + (1/s_z) * x^{5/12}.
For z fixed (31): C ~ (ln x * 0.1579) x^{5/12}: 3.3 queries at 3e9, 4.4 at 5e12 (measured below).
Optimum: the filter equals one parity query when z/ln z = x^{5/12}, i.e. u = ln x/ln z -> 12/5 = 2.4 up to lower-order terms; there 1/s_z = 1 + ln(1.4) = 1.336 queries. So the minimum is about 1.34 parity queries + 1 filter unit = 2.3 units of x^{5/12} per prime (2.3, not 3.3: the brief's "2.3 parity queries" double counted the initial parity, which is cached in a chain). Gain over z = 31: a factor ln x * 0.158 / 2.34, about 1.4 at 3e9 and 1.9 at 5e12, growing like ln x. The exponent 5/12 is untouched: the hybrid changes the constant only.
Comparison: a full sieve to z = sqrt(x) costs sqrt(x)/ln x and needs 0 queries; the hybrid at z ~ x^{5/12} is the point where the sieve part and one count query cost the same.

## (d) Honesty clause
The filter is trial division of the candidates by the primes up to z, i.e. a partial sieve of the window. At z = 31 it reads only p mod 31#, the residue information of rung A. At z ~ x^{5/12} it is a genuine partial sieve, and its cost is what sets the optimum. Proposed wording: "parity locator with a z-wheel: z = 31 is residue information, growing z is a partial sieve; cost C(x, z) = z/ln z + x^{5/12}/s_z, minimum about 2.3 x^{5/12} at z ~ x^{5/12}; the candidate-free part is the parity count, and it still costs a power of x."

## Registered test
PREDICTION.txt (sha cd62995e..., 10:25:20 UTC), measured 10:25:21 UTC (sim.py), check.py independent. Results in sim_output.txt: all 33 clauses pass (see report).
