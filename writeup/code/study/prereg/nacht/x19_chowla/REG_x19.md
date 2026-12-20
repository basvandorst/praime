# X19 registration: correlation energy of the Moebius and Liouville functions

Registered 2026-12-18, about 00:48 UTC, before any computation at the blind x below.

## Definitions (all n <= x, and the odd-n variants)

f in {mu, lam} on 1 <= n <= x ("mu", "lam"), and f restricted to odd n ("mu_odd", "lam_odd").
R(h) = sum_{n, n+h <= x} f(n) f(n+h), 1 <= h < x. T = sum_h R(h)^2.
Q = sum f(n)^2 (squarefree count for mu, x for lam, the odd counts for the odd variants).
D = (Q^2 - Q)/2 = sum_h sum_n f(n)^2 f(n+h)^2 exactly (f^4 = f^2): the n = m pairing in
sum_h R(h)^2 = sum_h sum_{n,m} f(n) f(n+h) f(m) f(m+h).
kappa = T / D. Under Chowla the HL term vanishes, so E(h) = R(h) and kappa is the X5 energy with W1 = 0.
z(x) = (kappa - 1) sqrt(x).

Engine: blind.c (sha256 b8ec4cdc5dbffd09c20ad33f5f2bb1bf7a84d13a6e5e292101cd1026d64a3cc9).
It computes I4 = int |F|^4 exactly by sampling |F(k/L)|^4 at L >= 2x points (|F|^4 is a trig polynomial
of degree <= 2x - 2), real-input FFT packed into length L/2, T = (I4 - Q^2)/2.
Gates (done): (1) fftmu.c (same Fourier method plus inverse FFT to the integer R(h)) gives T equal to the
direct O(x^2) sum of brute.c at x = 64, 1024, 4096 to the last digit, and the integer R(h) satisfy
sum_h R(h) = (M(x)^2 - Q)/2 and R(0) = Q exactly at every x tested; (2) blind.c reproduces fftmu's T at
x = 2^20 to the last digit (T_mu = 201679915320) and var.c's kappa for all four sequences;
(3) unmodified energy5 (sha256 c2a1ccd2...364ad4, identical to x5_cdecay/energy5.c) at x = 4194304 gives
kappa 0.262459914.

## Theory (what is derived, what is rigorous)

Exact (rigorous):
* T - D = 2 sum over (h, unordered {n, m}, n != m) of f(n) f(n+h) f(m) f(m+h). For squarefree entries
  mu(a)mu(b)mu(c)mu(d) = mu(ker(abcd)), and lam(a)lam(b)lam(c)lam(d) = lam(abcd); so every tuple whose
  product is a perfect square contributes +1 deterministically. These "square tuples" (S_sq of them,
  counting (h, {n,m}) including the 3-point overlaps m = n + h) are the only exact diagonal pieces beyond
  n = m: T = D + 2 S_sq + (sum over non-square tuples).
* sum_h R(h) = (M(x)^2 - Q)/2 (window identity at the full window). Its contribution to T through the
  mean of R is (M^2 - Q)^2/(4x), i.e. O(1/x) in kappa.
* Parseval: int|F|^2 = Q fixed; suppressing |F|^2 on any set of major arcs of total measure W raises
  int|F|^4 (Jensen), by about 2Q^2 W, i.e. kappa changes by +O(W). For the arcs at rationals with
  bounded denominators W = O(1/x).
* Fourth moment of a random-sign model on the same support: E T = D exactly (kappa = 1), and
  Var T = 16 N4 + 4 N3 (N4 = 4-sets a+d=b+c in the support, N3 = 3-APs), i.e. sd(kappa) = C x^(-1/2).

Heuristic (Chowla in random-multiplicative form, RMF: f(n) = prod_{p|n} eps_p with random signs):
* E_RMF[T] = D + 2 S_sq. Measured: 2 S_sq sqrt(x)/D = 0.17, 0.12, 0.087, 0.060 for mu at x = 2^10, 12,
  14, 16 (decays, negligible); for lam 7.2, 8.3, 8.8, 8.5 (about +8.6 in z units, not decaying).
* RMF Monte Carlo (same support, random eps_p): mu: z mean +0.07 sd 3.54 (x = 2^12, 200 samples),
  mean -0.01 sd 2.90 (2^16, 100), mean +0.06 sd 3.06 (2^22, 12). lam (completely multiplicative RMF):
  heavy tailed, mean +4.8 sd 25 (2^12), +4.85 sd 13.9 (2^16), +1.6 sd 4.35 (2^22).
* Mertens fluctuation: an OU-in-log-time model (Rademacher signs with drift -gamma M/Q, gamma = 5.75,
  giving M^2/Q about 0.08 like 1/zeta) has z = 0 +- 2.3: the 1/zeta smallness of partial sums contributes
  nothing at order x^(-1/2) (consistent with the O(W) Parseval bound). This is the analogue of X15's dev
  term and it is negligible here.
* No analogue of c: the X5/X16 excess c W1/D multiplies W1 = 2 sum S^2 w, and W1 = 0 for mu (no main
  term). A per-tuple constant c/N of the F_2[t] Lambda type would give an order-one offset in kappa.

Prediction from theory alone (M0): kappa = 1 + 2 S_sq/D + noise of size 3 x^(-1/2); no order-one term.

## Known data (not blind; x <= 7.9e6)

kappa_mu: 1.61 (2^10), 1.21 (2^12), 1.05 (2^14), 0.979 (2^16), 0.977 (2^18), 0.9926 (2^20), 0.99567 (2^22).
kappa_lam: 0.82, 0.88, 0.96, 0.979, 0.983, 0.9961, 0.99882.
z on a grid of 8 points per octave, 2^16 <= x < 2^23 (56 x): mu mean -9.23 range [-13.4, -5.4];
mu_odd mean -9.25 [-17.8, -1.8]; lam mean -5.83 [-10.4, -0.9]; lam_odd mean -7.24 [-10.3, -2.3].
Every one of the 4 x 56 values is negative. The values for mu sit about 3 RMF sigma below the RMF mean at
every x, and consecutive octaves are only weakly correlated under RMF (about 0.35), so the known data
already reject M0 for the mu family at many sigma (this is a known-data finding, not a blind one).
Diagnostics (known x): random signs on blocks of length <= x/64 restore z = 0 +- 2 (the effect needs
coherence at scale x); smooth weights (sin, bump) do not remove it (not a cut-off effect); it is diffuse
on the circle (no concentration at small-denominator rationals); twists (mu chi_3, mu chi_4) show it too;
flipping the sign of mu on multiples of one small prime moves z by up to 45 units (the classes of tuples
with an odd number of multiples of p carry large deterministic sums that nearly cancel in mu itself).
No derivation of the size of z was found. The laws below for its size are therefore empirical.

## Registered models for z(x), each f separately (numbers in PRED_x19.json, made by mkpred.py)

Training window for fitted constants: the 24 grid x in [2^20, 2^23).
* M0 (theory, zero fitted constants): z = z_sq + noise. mu, mu_odd: z = 0.06, sigma 3.06.
  lam, lam_odd: z = 1.6 (RMF-lam mean at 2^22), sigma 4.35.
* M1 (empirical, one constant): z = A_f, constant in x.
  A: mu -9.00, mu_odd -7.98, lam -3.63, lam_odd -6.04.
* M2 (slower decay): kappa - 1 = -c/ln x. c: mu 0.0796, mu_odd 0.0681, lam 0.0341, lam_odd 0.0537.
* M3 (faster decay): kappa - 1 = -a/x. a: mu 16372, mu_odd 15145, lam 6123, lam_odd 10881.
Per-point sigma for M1-M3: max(training rms about the model, 2.5) (2.5 is about the RMF sd at these x).

Predicted z at the blind x (2^23, 1.2e7, 2^24, 2.5e7, 2^25):
mu:      M1 -9.00 (all) | M2 -14.45 -16.91 -19.59 -23.35 -26.60 | M3 -5.65 -4.73 -4.00 -3.27 -2.83
mu_odd:  M1 -7.98       | M2 -12.37 -14.48 -16.77 -19.99 -22.77 | M3 -5.23 -4.37 -3.70 -3.03 -2.61
lam:     M1 -3.63       | M2  -6.20  -7.25  -8.40 -10.02 -11.41 | M3 -2.11 -1.77 -1.49 -1.22 -1.06
lam_odd: M1 -6.04       | M2  -9.76 -11.42 -13.23 -15.77 -17.96 | M3 -3.76 -3.14 -2.66 -2.18 -1.88

Expected separations (chi2 of the other model if the data sit exactly on one model, 5 points):
mu: data at M1 -> M2 112.7, M3 8.4, M0 45.6; data at M3 -> M1 20.1. lam: data at M1 -> M2 23.0, M3 3.6,
M0 (z = 0) 7.3: for lam the M1/M3/M0 separation is weak and stated as such in advance.

## Blind x and computation

x in {8388608, 12000000, 16777216, 25000000, 33554432}; none computed before this file. One run of
`./blind x data/blind_x.txt` per x (nice 10, ulimit -v 700000), all four sequences per run. Verdicts by a
script that reads these files and PRED_x19.json only.

## Rules

L1 (order-one law, theory): PASS if |kappa - 1| <= 25 / sqrt(x) for all 4 f and all 5 blind x
(i.e. no order-one or slowly decaying excess; at 2^25 this means |kappa - 1| <= 0.0043).
L2 (sign law, empirical): PASS for the Moebius family if all 10 blind z (mu, mu_odd) are < 0; for the
Liouville family if all 10 blind z (lam, lam_odd) are < 0. Reported separately.
M0 test: FAIL for a family if the mean of its 10 blind z is below M0's mean minus 2 sigma (sigma = 3.06 for
mu, 4.35 for lam, not divided by sqrt(n): conservative against full correlation), i.e. below -6.06 (mu
family) or -7.10 (lam family). Expected in advance: M0 FAILS for the mu family.
Model race (per f): chi2_k = sum over the 5 blind x of ((z - pred_k)/sigma_k)^2. A model PASSES for f if
every blind z is within 3 sigma_k of its prediction. Winner = lowest chi2; "decisive" if the runner-up
exceeds it by more than 9. Correlation between the 5 x (shared n) is ignored in chi2; stated as a caveat.
Headline: the M1 law for the Moebius family is CONFIRMED if M1 passes for both mu and mu_odd and wins
decisively against M2 for both. Anything else is reported as it falls.
