# Experiment K: F(n) from the zeros of Dirichlet L-functions (registered 2026-12-16, before any zero was computed)

## Question

Ronde5/h_kr found kappa_sr(n) = 2 + F(n) with F almost periodic (rms 0.14), not convergent. Claim to test:
F(n) is fixed, number for number, by the zeros of L(u, chi) for characters chi mod d with deg d <= 12,
a finite set of polynomials computed from monic polynomials of degree <= 11 only (no degree-n data).

## Exact decomposition (from h_kr, checked on its tables before registering)

With S(h) = S0 sum_{t(t+1)d | h} w_d, M(h) = S(h) I^2/2^n, B_HL(d) = sum_{t(t+1)d | h, h != 0, deg h < n} M(h)
and V_HL(d) = B_HL(d) + I - I^2/Phi(d):

    kappa_sr(n) = c(n) sum_{deg d <= n-3} w_d [V(d) - V_HL(d)],   c(n) = 2^(2n) S0 / (I^2 sum_h S^2).

(With V = V_HL for every d, kappa_sr = 0 identically. The per-degree column 1 of h_kr's HLDEG sums to the
measured kappa_sr: 1.6864 against 1.68649 at n = 27.) V_HL is prime-free; B_HL(d) follows from the Euler
product W(z) = prod_P (1 + z^deg P/(|P|-2)) with the factors of P | d removed.

## The zero model Z_12

For every squarefree d made of irreducibles of degree >= 2 with deg d <= 12 and every character chi mod d:
L(u, chi) = sum_{f monic, deg f < deg d} chi(f) u^deg f (a polynomial; nonprincipal chi), its log derivative
gives psi(m; chi) = -sum_rho rho^m over its roots (nontrivial zeros |rho| = sqrt 2, the trivial zero 1, and the
unit-circle zeros of imprimitive chi), the principal one psi(m; chi0) = 2^m - sum_{P|d, deg P | m} deg P, and

    n pi(n; chi) = sum_{j | n} mu(j) psi(n/j; chi^j),    V_zero(d, n) = (1/Phi(d)) sum_{chi != chi0} |pi(n; chi)|^2.

    kappa_pred(n) = c(n) sum_{deg d <= 12} w_d [V_zero(d, n) - V_HL(d, n)]

(moduli of degree > 12 are set to their HL value). No parameter is fitted. K = 12 was chosen because h_kr's
tables show |sum_{deg d > 12} (V - V_HL)| <= 0.004 in kappa units at n = 24, 26, 27, and because degree 13
would need an FFT over a group of prime order 8191; this choice was made knowing those tables.

## Rules

* **K1 (gate, identity):** V_zero(d, n) equals h_kr's measured V(d) (vsmall_n.txt, every modulus of degree
  <= 9, n = 14..27) to relative 1e-8, and every root of L(u, chi)/(1 - u) for every chi with deg d <= 12 has
  |rho| = sqrt 2 or |rho| = 1 to 1e-8 (Weil). If K1 fails, K2-K4 are void until the code is fixed.
* **K2 (retrodiction):** |kappa_pred(n) - kappa_sr(n)| <= 0.02 for every n = 14..27 (h_kr values). This is
  a retrodiction of known numbers; its only real content is that the tail above degree 12 stays small.
* **K3 (out of sample, binding):** kappa_pred(28) (and kappa_pred(29) if memory allows the measurement) is
  written to PREDICTED_28.md with its sha256 before kappa_sr(28) is measured with h_kr's engine;
  |kappa_pred - kappa_sr| <= 0.02.
* **K4 (long run, model-internal):** over n = 28..120, kappa_pred(n) does not converge (rms of its
  fluctuation >= 0.05 in the last 40 values), and its mean over n = 28..120 lies in [1.97, 2.03], not at
  the diagonal value 1.953. Reason, derived before computing: the time average of each |pi(n;chi)|^2 is its
  diagonal (zero count), so the mean of kappa_pred is kappa_diag minus the HL-minus-diagonal part of the
  degrees above 12, which h_kr's HLDEG column 2 puts at about +0.05 (top degrees).

Also reported, no verdict: which moduli carry most of var F, and the zero angles of the leading ones.
