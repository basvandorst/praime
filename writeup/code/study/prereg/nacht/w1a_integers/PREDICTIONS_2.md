# W1a, registration 2: the fluctuation of the class excess, zero-free (derived, not data-born)

Registered before any class count was read (only the pi(x) progress lines of the counter were seen). Files frozen with it:
predict2.py, pred2.txt, groups.py, groups.txt, sim.c, sim500.txt.

## Derivation

For one primitive chi, f(u) = |sum_gamma c_gamma e^{i gamma u}|^2, c = 1/rho, u = ln x. Under GRH + LI (the only coincidences
among differences gamma - gamma' are the ones forced by symmetry), the variance of f over u is
* complex chi: sum_{gamma != gamma'} |c|^2 |c'|^2 = S^2 - W (S = sum 1/|rho|^2, W = sum 1/|rho|^4, both zero-free, see PREDICTIONS.md);
  chi and conj(chi) give identical f, so the pair contributes 4(S^2 - W)/phi^2 to Var E(d);
* real chi: zeros symmetric, the pairs (g, g') and (-g', -g) have the same difference and the same coefficient, so they add
  coherently; the fixed pairs (g, -g) do not double: Var = 2(S^2 - W) - W = 2 S^2 - 3W. The theta version has f = (Z - 1)^2,
  Z real, adding 4 Var Z = 4S (third moments vanish under LI).
* Different characters are independent under LI. Hence
  Var_psi(d) = (1/phi^2)[sum_real (2S^2 - 3W) + sum_complex 2(S^2 - W)],  Var_theta(d) = Var_psi(d) + (1/phi^2) sum_real 4S.
Numbers: pred2.txt.

## Estimator and tolerance

Measured: the population variance over the checkpoints k = 0..500 (x = 1e6..1e11) of E_psi(d,x_k) and E_theta(d,x_k) about their
own window mean. Tolerance from a random-phase simulation with zeros at the smoothed positions (|gamma| <= 50, 100 draws, same
checkpoints, same estimator; sim500.txt): the ratio (window variance)/(model variance) has mean 0.95..1.07 and relative sd s_d
= 0.04..0.36 per d (columns 'sd').

## Rules

* V1 (psi): measured/predicted variance ratio within 1 +- 3 s_d (s_d = psi column of sim500.txt) for >= 55 of 58 moduli.
* V2 (theta): same with the theta column, >= 55 of 58.
* V3 (aggregate over the 16 odd prime moduli 3..59, which have disjoint character sets and so are independent under LI):
  mean ratio (psi) within 1 +- 3 rms(s_p)/4.
* Contrast: a model without the coherent doubling for real characters (Var = S^2 - W for them) predicts about half the variance
  at d = 3, 4, 6 (only real characters); V1 at those d decides between them.
