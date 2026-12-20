# W3a digits of primes in F2[t]: registered laws, round 1

Registered 2026-12-17 ~01:00 UTC. No data for degree n >= 25 exists on disk or has been computed.
Training data: hist_train.txt (n = 4..24, exhaustive), data/irr*.bin (n <= 24), data/mu*.bin (n <= 22).

Code hashes at registration (sha256):
- stats.c 16e54f55d648848cd0cf798cc2ede9d07d5f9f69ad66f1ddb701f209d1c6aee7
- laws.py a8063539601efad336b78a88cbcba5d220512982b113e0eac52d071e329867b3
- hist.py 393f498f574c05cf9c253775789f8b478d593f027b526e9fb61b453aa7e09beb
- validate_counts.py 61ba1253551c0abc7a802cbfba2c29cdbbb2530b4ee766ea61d2e727de0d5ad6
- eval_laws1.py 42e3e0f6ea2dc0c2e7092a9160423b784234b656d6f019ea1cadaee021fef59b

Test commands (fixed now):
- `gcc -O2 -mpopcnt -o stats stats.c; ulimit -v 700000; nice -n 10 ./stats 25 30 28 > hist_test.txt`
  (mu, semiprimes for n = 25..28 by byte sieve; n = 29, 30 irreducibles by bit sieve)
- `ulimit -v 700000; nice -n 10 ./stats 32 32 0 > hist_32.txt`
- `python3 eval_laws1.py hist_test.txt hist_32.txt`

Sanity gates inside the evaluator: irreducible counts equal the Moebius formula, |S_n| = 2^(n-2),
sum of mu over degree n = 0, sum of position counts = sum of weights.

## Notation

f = binary polynomial of degree n, coefficient string f_0..f_n, w(f) = Hamming weight, b11(f) = number of i
with f_i = f_(i+1) = 1 (Rudin-Shapiro analogue: (-1)^b11). N = number of irreducibles of degree n.
Baseline B_n = {f of degree n: f_0 = 1, w odd} minus perfect squares g(t)^2 (even n). |B_n| = T.
Random-subset ("independent") model: irreducibles are N draws from B_n; finite population factor
fpc = 1 - N/T. Pair model: same, but in reversal pairs f, f* (weight, b11 and mu are reversal invariant),
which doubles every variance below. Semiprimes P2 = squarefree with exactly 2 prime factors, in S_n.

## Laws

G1 (Gelfond analogue, sub-Poisson). For m = 3..12, z^2(n,m) = |sum_irr e(w/m) - N E_B e(w/m)|^2 /
(N fpc (1 - |E_B e(w/m)|^2)). Over n = 25..30, m = 3..12 (60 values): mean z^2 <= 1.3 and max z^2 <= 12.
Models: independent 1, pair 2. Training n = 16..24: mean 0.712, max 3.74.

R1 (weight-histogram rigidity). chi2 of per-weight counts of irreducibles against N * share in B_n,
weights 9 <= w <= n - 6, cells with expectation >= 20, divided by fpc; pooled chi2/dof over n = 25..30
<= 0.85. Models: independent 1 (sd ~0.22 at ~40 dof), pair 2. Training n = 16..24: 0.536 (dof 29).
R1c (comparator, same statistic for semiprimes P2, n = 25..28): pooled >= 1.3. Training 2.41.

L3 (single-digit variance law, from Katz/Keating-Rudnick random matrix heuristics). For position
1 <= i <= n/2 let c_i = #{irreducible f: f_i = 1}, e_i = N/2 (e_i = N 2^(n-3)/T for odd i at even n:
squares removed), z_i = (c_i - e_i)/sqrt(N/4). Prediction E z_i^2 = i/n (the digit lives in a window of
length i, whose Dirichlet characters mod t^(i+1) have ~i zeros on |u| = 2^(-1/2); independent model
would give 1). Over n = 25..30: R = sum z_i^2 / sum i/n in [0.5, 1.6], and mean z^2 over i > n/4
divided by mean z^2 over i <= n/4 >= 2.0. Training n = 12..24: R = 1.003, ratio 3.84.

B1 (b11 is not rigid). Same chi2 as R1 for the full b11 histogram (cells with expectation >= 20):
pooled chi2/dof over n = 25..30 in [1.2, 3.5]. Training n = 16..24: 1.714 (pair model 2).

RS1. z(n) = (sum_irr (-1)^b11 - N E_B)/sqrt(N fpc (1 - E_B^2)): max |z| <= 4.5 over n = 25..30.
Training max 2.86.

MU1 (Sarnak analogue, Rudin-Shapiro). |sum_(deg f = n) mu(f) (-1)^b11(f)| <= 5 * 2^(n/2) for n = 25..28.
Training max 3.82 (n = 20).

MU2 (Sarnak analogue, weight mod m). max over m = 3..12, n = 25..28 of |sum mu(f) e(w(f)/m)| / 2^(n/2) <= 4.
Training max 2.44.

E8 (the n = 0 mod 8 odd-position excess). r(n) = sum over odd positions i of (c_i - N 2^(n-3)/T), divided by
2^(n/2)/n. Training: r(8) = 2.00, r(16) = 6.50, r(24) = 16.31; all other even n in 10..22: |r| <= 4.54.
E8a: r(32) > 16.31 (growth along n = 0 mod 8). E8b: |r(n)| <= 8 for n = 26, 28, 30.

## Candidates tried before registration (approximate count: 70)

weight mod m for m = 3..12 (Fourier and chi2, irreducibles and mu), b11 mod 2..12 and runs mod 2..12
(irreducibles and mu), linear recurrence (Berlekamp-Massey) of 7 digit sums, R_k-sieved baselines k = 2..8,
correlation of w(f) and w(f(t+1)), self-reciprocal irreducibles (weight mod 4, 8, b11 parity: always even,
trivial by mirror symmetry), per-weight z tables, low-weight tails, per-position counts, exact window balance
at odd n, semiprime and 3-prime comparators. Registered: 9 laws (13 clauses).
