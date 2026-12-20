# W1a conjecture 2 (2026-12-16 ~23:33 UTC): the prime-count (twin) version needs the zero-free higher li-terms

DATA-PROMPTED, then derived. Observed on the k <= 500 window (seen data): the registered first-order P_pi underestimates M_pi by
0.03-0.045 for the large prime moduli (31..59) while the psi version agrees there; the moduli involved have characters with
near-central zeros (e.g. a character mod 59 with W = sum 1/|rho|^4 = 13.9, i.e. a zero near gamma = 0.15), for which the
li-expansion g(z) = 1 + 1/z + 2/z^2 + 6/z^3 + 24/z^4 (z = rho ln x) is not exhausted by its first term.

C2. The diagonal of |pi(x,chi)|^2 (ln x)^2/x is T_chi(L) = sum_{m,n} m! n! L^{-(m+n)} sum_rho A^{m+1} B^{n+1}, A = 1/rho,
B = 1/(1-rho) (conj A = B on GRH). Since AB = A + B, every mixed sum reduces to the power sums sum_rho B^k
= (-1)^{k-1}/(k-1)! (xi'/xi)^{(k-1)}(1, chi) and sum_rho A^k = conj of that, and sum (A + B) = S: zero-free, from L^{(j)}(1, chi),
j <= 5, and polygamma values (refine.py; validated against zeros computed from the Hurwitz zeta: the 1/L coefficient equals W,
the 1/L^2 coefficient equals 2U - 3W, U = sum 1/|rho|^6, to 1e-5 for chi_4, chi mod 19, two characters mod 59).
P2_pi(d) = (1/phi)[sum_chi <T_chi(L)> (orders 0..4) + n_R <c(x)^2>]  (pred_c2.txt).

Variance-reduced statistic: Delta(d) = M_pi(d) - M_theta(d) (the window noise of the zeros is common to both and cancels to first
order); predictions Delta1 = P1_pi - D_theta (registered first-order formula) and Delta2 = P2_pi - D_theta.
In-sample (k = 0..500, seen): sum_d (Delta - Delta1)^2 = 0.0103, sum_d (Delta - Delta2)^2 = 0.00073 (rms 0.0035).

Held-out test: window k = 500..600 (x = 1e11..1e12), never inspected.
* C2a: sum_d (Delta - Delta2)^2 < (1/4) sum_d (Delta - Delta1)^2.
* C2b: rms_d (Delta - Delta2) <= 0.02 (in-sample 0.0035; the window is 5 times shorter, residual noise scales about 1/Lambda).
