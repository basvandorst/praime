# W2b sparse primes over F2: registered laws, round 1

Registered 2026-12-17 00:01 UTC, before any test-range data exists on disk (only training files:
tri_train.txt n=2..300 all k; pent_train.txt n=4..80 exhaustive; pent_samp_train.txt n=100..200, 4000 random
triples per n, seed 7; multi_train*.txt, multi2_train*.txt weights 3..13 n=20..200).

Notation. Trinomial f = t^n + t^k + 1. Pentanomial f = t^n + t^a + t^b + t^c + 1, n > a > b > c > 0.
r = number of irreducible factors (squarefree f only), from the DDF in fpat.c (validated: 0 mismatches against
naive trial-division factoring on all 699,049 squarefree monic polys of degree <= 20; irreducible counts
n = 1..20 equal A001037).

Code hashes at registration (sha256):
fpat.c f493c696f31cb95470ee9895c92ace71f9fbc5e432f7afc658ace760db199549
rule.py 9c2abf1ac91ac360c263c7b2e5544486d3e962972e84567b17a4d8797f78d009
rule2.py ebfabeaa2e20efcdd5bec87e2fa04033020a91afa6fa7ea17dc0c25bdf7de41c
model.py bccd5f858881bd4af318641d2e4d80c4f4e199fddd4d57aa573882cfdbc1e100
tri_lib.py 82fa23061fce036614e351919501057ca4c56ddcf4216d60d60c4e2c89128061
pent_model.py f7c775de9f94b637e1c91faec61a6909ef4ceb78b2030deb77b8d36d1f38f977
gen_multi.py 862e26a01308548ec29c6171733ea3490eda8d21c7dabdb070bdae164e686cce
gen_multi2.py f354f9d39097233cf996da687206aec2aae8751b322d7d2f849eb2bf1e771302
pent_const_classes.json 74ea5ef8c3f04404e14fa19372db294ff9e3a17a5ee14a0ef633d06bd14329cb
calib_train.json 20dfca77ad5a7376c77116efdbdabdfbb7fe83d1f73fb62c46dd131746c76f25
pent_calib.json 95d6f76b9215680521d6734ad8d545afec214cc3fe4bbddfc95a916c1fa54a95
pred_tri_test.json 4fdd18db47d3b6bbf0b7e4bd689c3c450644984b7911eeba7194f45494c2964f (model-only predictions n=301..700)

## Test sets (fixed now)
- TRI: `./fpat tri 301 700` (all k, 80,200 trinomials).
- PEX: `./fpat pent 81 88` (exhaustive, one full period mod 8).
- PSA: `./fpat pentsample 301 340 1 4000 99` (4000 uniform random triples a>b>c per n).
- MUL1: `python3 gen_multi.py 777 201 400 3 | ./fpat stdin` (odd weights 3..13, rule.py-covered).
- MUL2: `python3 gen_multi2.py 778 202 402 4 | ./fpat stdin` (rule2-covered, weights 3..13).

Second-stage confirmation (lesson 1) for every exact law: any reported violation is re-factored by an
independent pure-Python DDF (separate code) before it counts; a violation confirmed there falsifies the law.

## Exact laws

T1 (Swan 1962, sanity). For every trinomial in TRI with n, k not both even: f is squarefree, and
r is odd iff swan_odd(n, k) (tri_lib.py). Prediction: 0 violations. (Training: 0 / 33,675.)

T2 (Capelli / Lidl-Niederreiter 3.35 consequence, sanity). If t^n + t^k + 1 is irreducible and d = gcd(n,k) > 1,
then d is odd, F = u^(n/d) + u^(k/d) + 1 is irreducible, and ord_p(2) | n/d for every prime p | d.
Prediction: 0 violations in TRI. (Training: 0.)

P1 (new, data-mined; "two-residue Swan law"). For a squarefree pentanomial (and, MUL1, any odd-weight binary
polynomial with constant term 1), with mids = exponents strictly between 0 and n:
 (a) n odd and every mid e has e mod 4 in {0, n mod 4}: r is odd iff n = +-1 mod 8;
 (b) n = 0 mod 4, every even mid = 0 mod 4, all odd mids congruent mod 4, at least one odd mid:
     r is odd iff n = 4 mod 8.
 Corollary: no irreducible such polynomial when n = 0 or +-3 mod 8.
 Prediction: 0 violations among covered squarefree rows of PEX, PSA and MUL1 (exact implementation rule.py).
 (Training: 0 / 202,363 pentanomials; 0 / ~4,000 weights 3..13.)

P2 (new, data-mined; "split law" for n = 2 mod 4). Squarefree f with exactly one odd mid j, j = -n/2 mod 4,
every even mid e > j has n - e = 0 mod 8 and every even mid e < j has e = 0 mod 8: r is odd. (rule2.py.)
Order matters: the unordered version (evens in {0, n} mod 8 anywhere) is mixed in training (7772 odd / 5098 even).
Prediction: 0 violations among covered squarefree rows of PEX, PSA, MUL2. (Training: 0 / 4,263 pentanomials,
0 / 2,300 weights 3..13.)

P3 (data-mined classes). The 492 residue classes (n, a, b, c) mod 8 in pent_const_classes.json keep the
recorded constant parity of r on every squarefree row of PEX and PSA. (480 are implied by P1, 12 by P2, so this
is a consistency check of the class list.) Prediction: 0 violations.

P4 (Capelli consequence for pentanomials, sanity). Irreducible pentanomial with g = gcd(n,a,b,c) > 1 has g odd
and ord_p(2) | n/g for all primes p | g. Prediction: 0 violations in PEX, PSA. (Training: 0 / 1,223.)

## Numeric laws (trinomials, TRI, n = 301..700)

Model C (model.py EC): for coprime (n,k) the probability is 8/n * wloc(n,k) (local factors from all
irreducibles of degree 2..10, exact divisibility from (n,k) mod ord(g), each non-dividing g weighted
1/(1-2^-d)), times the Swan indicator; for d = gcd > 1 it is 1[F irreducible, looked up in training]
* prod_{p|d}(1-1/p) * 1[ord_p(2) | n/d]. Calibration on training n = 20..300: coprime c1 = 1.0434 (se 0.055),
gcd>1 c2 = 1.0646 (se 0.057); coprime dispersion vs binomial 1.42.

T3. Coprime total S1 = sum_{n=301..700} #{k coprime to n: irreducible}. Prediction 991.3, sd 72.8
(sd^2 = 1.42 * binomial var + (0.055 * E)^2). Pass iff S1 in [773, 1210].

T4. gcd>1 total S2. Prediction 247.0, sd 17.0. Pass iff S2 in [196, 298].

T5. Coprime totals per n mod 8 (same variance model): pass iff each lies in
 1: [229, 437]; 2: [37, 129]; 3: [0, 8]; 4: [98, 234]; 5: [0, 7]; 6: [36, 128]; 7: [222, 426]; 0: exactly 0.

T6. Zero degrees: Z = #{n in 301..700, n != 0 mod 8, no irreducible trinomial}. Prediction
sum_n prod_pairs (1 - p) = 139.7, sd 5.3. Pass iff Z in [124, 156]. (Training: 86 vs 91.0 +- 4.2.)

T7 (risky, expected to fail under the model). The n = 2 mod 8 coprime excess persists: S1 restricted to
n = 2 mod 8 is >= 1.15 * 82.6 = 95.

T8 (overdispersion persists). D = sum_n (T1(n) - c1 E1(n))^2 / sum_n binomial var(n) over n = 301..700
(binomial var = sum over coprime pairs 4 c1 p (1 - c1 p)). Training 1.37-1.48. Pass iff D in [1.10, 1.80].
(Null of pure binomial would give ~1.0.)

T9 (no correlation beyond the model). Pooled over shifts (dn,dk) in {(0,1),(0,2),(0,4),(2,0),(6,0),(8,0)}, pairs
(n,k),(n+dn,k+dk) inside TRI with 2k <= n, both model probabilities > 0: B = #both irreducible,
I = sum p1 p2 (calibrated p, coprime * 1.0434). Pass iff |B - I| <= 3 sqrt(I). (Training: 123 vs 108.3.)

## Numeric laws (pentanomials)

P5 (conditional permutation law). Among squarefree pentanomials with gcd(n,a,b,c) = 1 and r odd,
#irreducible = 1.003 * sum 8/n * wloc8 (pent_model.py, irreducibles of degree 2..8).
 PEX: pooled ratio within 1.003 +- 3 sqrt(se_binom^2 + 0.0022^2); every class n mod 8 (each n = 81..88 is its
 own class) has |obs - 1.003 E| <= 3 sqrt(V + (0.0022 E)^2 + (0.008 E)^2).
 PSA: pooled ratio within 1.003 +- 3 sqrt(se_binom^2 + 0.0022^2 + 0.008^2).
 (Training: 102,028 vs 101,721.2, ratio 1.0030, per class 0.993..1.009.)

P6 (odd-parity fraction). In PSA, pooled fraction of squarefree rows with r odd, per class n mod 8:
pred = mean over the five test n of L + c/n (pent_calib.json P6_fit), sigma^2 = chi2dof * binomial var of the
pooled fraction + var(L + c/320) from the fit covariance. Pass iff |obs - pred| <= 3 sigma in every class.

P7 (complement symmetry). In PSA pooled fractions f_r (r = n mod 8): f0 + f4 = 1, f1 + f3 = 1, f5 + f7 = 1,
f2 = 1/2, f6 = 1/2, each within 3 sigma (sigma from binomial var * chi2dof of the classes involved).
Weak test: the training trend gives f0 + f4 = 0.993 +- 0.003 at n = 104..196.

P8 (3 | n weakens the parity bias). In PSA, odd n only: bias(n) = s * (f(n) - 1/2), s = +1 for n = +-1 mod 8,
-1 for n = +-3 mod 8. mean bias over odd primes (307, 311, 313, 317, 331, 337) minus mean bias over odd
multiples of 3 (303, 309, 315, 321, 327, 333, 339) lies in [0.005, 0.055]. (Training 0.028 at n = 41..80,
0.029 at n = 100..200.)

## Candidate count at registration
Tried about 27 candidate laws/directions; registered 19 (T1-T9, P1-P8, with T1, T2, P4 as known-theory sanity
checks). Not registered: rational limits 1/4, 5/8, 1/2, 3/8, 3/4 for the pentanomial odd fraction (1/n fits give
0.22, 0.65, 0.50, 0.35, 0.75: not clean), per-k factor (mean z^2 = 0.80 over 285 k: none), single-shift pair
correlations (all within noise), k-position histogram (consistent with model), n-feature scan of residuals
(prime, omega, n mod 3/5/7/12/16, 2-adic: nothing beyond 2.4 sigma among ~50 cells), dmax trend.
