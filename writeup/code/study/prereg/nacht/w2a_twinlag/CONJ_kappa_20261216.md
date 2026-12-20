# W2a conjecture K-AC (registered 2026-12-16, time = mtime of CONJ_kappa_20261216.sha256), before reading any
# kappa series value. Files to be tested: ronde5/k_zeros/pred_14_120.txt (kappa_pred, n = 28..120, not opened
# yet) and the measured kappa_sr(14..28) of ronde5/k_zeros/REPORT.md (15 values; seen in the REPORT table only
# for even n and 27, 28; never used here).

## Claim
The fluctuation F(n) = kappa_sr(n) - mean is anticorrelated at consecutive degrees, with the lag profile
    rho(m) = sum_chi Omega_f^2 (|s_m(chi)|^2 / 2^m - d_f) / sum_chi Omega_f^2 d_f (d_f - 1),
sum over primitive characters chi mod f (f squarefree, prime factors of degree >= 2), d_f = deg f - 2 nontrivial
zeros, s_m = sum of the m-th powers of the nontrivial zeros = -psi_m(chi) - 1 (trivial zero removed),
Omega_f = (w_f/Phi(f)) prod_{q not | f} (1 + w_q/Phi(q)) = total weight of chi in kappa summed over all moduli d
that chi induces to (imprimitive characters have the same pi_n). Reason: F(n) is, up to a slowly varying factor,
sum_chi Omega_f sum_{i != j} (alpha_i conj alpha_j)^n / 2^n; its time average at lag m pairs (i,j) with (j,i).
Computed from zs.c (exact power sums, all f of degree <= 12; degree 4 carries 29 percent of var F, degree 5
44 percent, degree 6 16 percent):
    rho(1..6) = -0.257, -0.270, -0.102, -0.019, +0.211, -0.001.
No parameter.

## Tests
KA1 (kappa_pred, n = 28..120, 93 values): sample autocorrelation r(m), m = 1..6 (mean removed).
    Sampling sd (Bartlett with the predicted rho): sqrt((1 + 2 sum_j rho_j^2)/93) = 0.122. Pass per lag:
    |r(m) - rho(m)| <= 0.37. PASS = at least 5 of 6 lags AND r(1) + r(2) < 0 (prediction -0.53, sd ~0.2).
KA2 (profile): Pearson correlation between (r(1..6)) and (rho(1..6)) > 0.5.
KA3 (measured kappa_sr, n = 14..28, 15 values; sd ~0.3, weak): r(1) + r(2) < 0. Reported, low weight.
