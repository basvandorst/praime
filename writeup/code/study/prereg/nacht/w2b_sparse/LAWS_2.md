# W2b sparse primes over F2: registered laws, round 2

Registered 2026-12-17 00:08 UTC. No round-2 test data exists yet (fixed-g data on disk only for n <= 300;
weight-w samples only for n = 60..140). Round-1 tests are running (TRI not finished, nothing evaluated yet).
Note on LAWS_1: the TRI line count was misstated there as 80,200; the set is defined by the command
`./fpat tri 301 700` (199,800 trinomials). Nothing else changes.

Hashes (sha256): fixedg_periods.json 4fd25fd6470d994ae4b70faca1772c65643895327f6c2364890ef9ff5e2c3802,
gen_fixedg_test.py 593e2b53d226ec714bff49b0954a1219dc5722efc6bc9b3faccf050d791dfda9,
gen_w.py feaae4d586a60e496bdc6f07da3aa4a6e3847210440ea518256bbb429f223bd3,
w_an.py 494575b4f02b21a4f9454a8a460761b5d3857431350ab11858a61ea6ae944f72 (fixed: wloc on exponents without the
constant term; an earlier version passed the constant term too and gave a false 1.14 ratio),
pent_model.py f7c775de9f94b637e1c91faec61a6909ef4ceb78b2030deb77b8d36d1f38f977,
fixedg.txt 69d798409125f65c6b7e5e725668d74c2e37e5bc6940b7d133d4fc93bccc8480,
fixedg2.txt c56599ad3ab8b0916ac757c62eff1d05af3c0ad9ddc857ab85fb3b8507eac801,
fixedg3.txt 725d7138bac82cb58ddd7a309f53e72e522515ce3720bc8f87cecdf1ff259e03.

## Test sets
- FG: `python3 gen_fixedg_test.py | ./fpat stdin` : f = t^n + g(t) for the 120 fixed g (deg 3..12, g(0) = 1,
  even weight) in fixedg_periods.json, n = 301..600.
- W: for w in 5, 7, 9, 15: `python3 gen_w.py 9<w> 200 300 1000 <w> | ./fpat stdin` (uniform random weight-w
  polynomials, 1000 per n).

## Laws

G1 (exact; parity of t^n + g is eventually periodic in n). Training: for 69 of the 120 g, the parity of r over
squarefree n in [60, 300] has a period P <= 100 (P in {4, 8, 16, 24, 40, 48, 56}; 56 = 8 * 7 is common, 21 of 69,
and 7 is not an order of any factor of g or g' for several of them). Prediction: for each such g and each
n in 301..600 where t^n + g is squarefree, r mod 2 equals the parity at the largest training n' = n - jP >= 60
with a squarefree row (fixedg_periods.json "pred", 19,202 predicted pairs). Pass iff 0 violations
(second-stage: violations re-factored with pyddf.py).

G2 (periods of the rest). For the 51 g with no period <= 100 in training: (a) at least 26 have a period
P <= 180 on squarefree n in [60, 600] (same detection rule: no mismatch, >= 2P checked pairs);
(b) every period found for any of the 120 g on [60, 600] is a multiple of 4.

W1 (universal conditional density). For each weight w in {5, 7, 9, 15} separately: among squarefree rows
with r odd and gcd of all exponents = 1, #irreducible / sum 8/n * wloc8 lies within 1.00 +- 3 sqrt(se^2 + 0.01^2)
(se binomial). Training n = 60..140: 1.0005, 0.974, 0.994, 1.010 (se 0.022 each).

W2 (parity bias decays with weight; risky). Odd-parity fraction among squarefree rows, pooled per n mod 8:
weight 7: f0 <= 0.48 and f4 >= 0.52 (training 0.450, 0.543); weights 9 and 15: every class within
0.5 +- 0.03 (training 0.48..0.51); complement symmetry f0 + f4, f1 + f3, f5 + f7 = 1 +- 0.03 for w = 7.

Candidates tried since LAWS_1: r-distribution under plain coset model (misfit 4-16 sigma, dropped), exception
predicates for near-constant pentanomial classes (no single predicate: dropped), squarefree-correction constant
1/prod(1-4^-d)^I(d) = 1.13 for dense weights (artefact of a wloc bug, dropped), periodicity in n for fixed g
(registered G1, G2), weight dependence (W1, W2). Running total: about 32 tried, 23 registered.
