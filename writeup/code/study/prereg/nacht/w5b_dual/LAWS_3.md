# W5b dual primes: LAWS_3 (registered 2026-12-17 02:41 UTC)

Ordering note: the test runs for L = 30, 32, 33, 34 (registered under LAWS_1) were launched at 02:30, before this
file; at registration time none of their output files existed (checked: test/t_30, t_32, t_33, t_34 absent;
dual3 writes its output only at the end). Seen data used to build these laws: L <= 29 and L = 31.

Statistic: raw dependence of (N mod q, f mod g) among dual primes, excess = chi2_raw - dof (raw_indep in ana2.py,
cells with expected >= 20), noise = sqrt(2 dof).
Prediction (fourier_pred.py, sha256 below): pred = kappa * D * Phi(q, g, L), Phi = sum over a != 0 mod q and nonzero
F2-functionals lambda on F2[t]/g of prod_{i=1}^{L-2} |cos(pi a 2^i/q)| (c_i = 0) or |sin(pi a 2^i/q)| (c_i = 1),
c_i = lambda(t^i mod g); kappa = (q/(q-1))^2 (2^d/(2^d-1))^2. This is the squared joint digit-Fourier mass of the two
residue maps over the free bits; no fitted parameter.

C1 (strong pairs, pred >= 10 noise): pred/4 <= excess <= 4 pred, at L = 30, 32, 33, 34.
C1s (stability of the per-pair constant, seen ratios 0.36-0.40, 1.16-1.33, 1.14-1.18): excess/pred lies in
   [0.304, 0.475] for (7, t^2+t+1), [1.01, 1.58] for (31, t^4+t^3+t^2+t+1), [0.92, 1.44] for (73, t^6+t^3+1), at each test L.
C2 (null pairs, pred < 0.5 noise, excluding (5, t^2+t+1)): |excess| <= 5 noise.
C3 ((5, t^2+t+1) dependence not captured by the pairwise Fourier mass persists): excess > 3 noise at each test L.
Pairs between the two thresholds: no claim. Verdicts by fourier_eval.py (sha256 below).
Training check (L = 26..29, 31): 91 PASS, 0 FAIL, 14 no-claim (L = 24, 25 fail by insufficient counts only).
