# W1a conjecture 3 (2026-12-16 ~23:42 UTC): the twin-pair class excess itself follows the zero-free Gamma law

DATA-BORN EXTENSION of C1 (which held on its held-out data): C1 was found and tested on the psi version only. The distribution of
the prime-count version E_pi(d,x) = V_pi (ln x)^2/x (the twin-pair class excess) has never been computed in this directory.

C3. At each checkpoint, y = E_pi(d,x)/m_pi(d,x) is distributed (over ln x) as Gamma with mean 1 and shape a = m^2/v, where
m_pi = (1/phi)[sum_chi S_pi(chi,L) + n_R c(x)^2], S_pi(chi,L) = sum_{n<=4} T_n(chi) L^{-n} (the zero-free li-series of
CONJECTURES_2), and v = (1/phi^2)[sum_real (2 S_pi^2 - 3W + 4 c(x)^2 S_pi) + sum_complex 2(S_pi^2 - W)] (PREDICTIONS_2 with S -> S_pi
and the constant -1 -> -c(x)). Code: c3_model.py.

Test: all 58 moduli, checkpoints k = 0..600 (x = 1e6..1e12), pooled PIT u = F_Gamma(y; a).
* C3a: at p = 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95: |fraction(u < p) - p| <= 2 sqrt(p(1-p)/480) + 0.01
  (480 = 16 independent prime-modulus character sets x about 30 independent stretches in 13.8 units of ln x).
* C3b: Gamma beats the Gaussian with the same m and v (sum over the 7 levels of |fraction - p|).
