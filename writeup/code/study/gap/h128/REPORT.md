# gapH128: referee of Theorem H (h120/PROOF.md, GAP section 159) (loops 841-844, fork)

Files here: `my_voronoi.py` (+ `my_voronoi.json`, `my_voronoi.log`): independent implementation of Lemma V with sympy divisor counts and scipy quadrature; `hm_fresh.py` (h120's `hullmodel.py` with seed 12821) + `hm_fresh_100000000.json`, `hm_fresh_1e8.log`: 40 fresh Y at 1e8; `my_hull_regress.py` (+ `my_regress.json`): right-to-left integer hull as an independent V, regression of Mix on P; `pooled.py`: pooled slope over all five samples.

## Verdicts

| item | verdict |
|---|---|
| 1 Lemma V (identity, constant, dual window) | holds after fix (hypothesis) |
| 1 numerical check | holds (independent code: 1.2e-3 at 1e6, 4.1e-4 at 1e7) |
| 2 reduction to short-interval divisor sums, sector, exponent pair | holds; the e-sum sentence in (b) is garbled and is replaced below; two steps are "derived" |
| 3 assembly over k, no Mellin uniformity | holds (given |g_k| << k^-2, derived) |
| 4 c_v(k,0) depends on (lambda, s) | holds |
| 5 registration and H2 refutation | hash holds; refutation of H2 holds; "uncorrelated" holds pooled; "slope -1" consistent, not established as exact; H5 as registered was misstated |
| 6 label | Theorem H for P_smooth: proved modulo (R1), (R2), after the fix in item 1, with the two derived steps named; it bounds a quantity that section 159 shows does not enter V - mu |

## 1. Lemma V

Derivation rechecked. Voronoi: sum_m d(m) f(m) = int f (ln u + 2 gamma) du + f(0)/4 + sum_n d(n) int f(u) [4 K_0(4 pi sqrt(nu)) - 2 pi Y_0(4 pi sqrt(nu))] du. With Y_0(z) = sqrt(2/(pi z)) (sin(z - pi/4) + O(1/z)) the n-th term is -sqrt2 (nu)^(-1/4) sin(4 pi sqrt(nu) - pi/4): constant -sqrt2 correct. Linearising 4 pi sqrt(nu) at u = x gives hat phi(-L sqrt(n/x)) e^{i(4 pi sqrt(nx) - pi/4)}: the displayed form is right; with x/L^2 = N the weight is hat phi(sqrt(n/N)), so the dual window is |u - x| <~ L = k sqrt(Y/N) = k Y^(1/3) for N = Y^(1/3): the brief's k^2 Y^(2/3) was wrong and h120's correction is right.

Fix needed. The lemma is stated for L <= x^(1/3), but step (d) applies it with L = k Y^(1/3) at x = k^2 Y, and x^(1/3) = k^(2/3) Y^(1/3) < L for every k >= 2 (and for every Mobius parameter e >= 2 in step (b), where L = k e^2 Y^(1/3) against x^(1/3) = (ke)^(2/3) Y^(1/3)). The hypothesis is not needed: the quadratic phase term is (pi/2) sqrt(n) x^(-3/2) (u - x)^2 << L^2 sqrt(n) x^(-3/2), and over the effective range n <~ (x/L^2) x^eps this is << L x^(-1 + eps). So the lemma holds for L <= x^(1 - delta), with error term << x^(-1/2) L^(-1/2) x^eps (from the quadratic term: x^(-7/4) L^2 sum_{n <= x/L^2} d(n) n^(1/4); the Bessel O(1/z) correction is smaller). At L = x^(1/3) this is x^(-2/3), inside the stated O(x^(-1/4 - 1/6 + eps)). Replace the hypothesis by L <= x^(1 - delta) and the lemma covers every (k, e) used.

Independent numerics (`my_voronoi.py`: d(m) from sympy, main term by adaptive quadrature, 8 random Y per scale, seed 2026, Gaussian phi, L = Y^(1/3), n <= 14 N): max |LHS - RHS| = 1.2e-3 at 1e6 (rms of Delta_phi 0.25), 4.1e-4 at 1e7 (rms 0.13); the differences are of the size of the quadratic phase term ((pi/2) sqrt(n) Y^(-3/2) L^2 ~ 1.6e-4 rad at n = N, times the series) and below the stated error (3.2e-3, 1.2e-3). The identity holds.

Registration note. PREDICTION.txt H5 states the right-hand side with a factor L and with cos(4 pi sqrt(nY) - pi/4); the lemma and `voronoi_check.py` use no factor L (phi_L has integral 1) and sin. The tested formula is the derived one; the registered formula is misstated and would not give ratio 1. The identity is forced by the derivation, so the result is not in doubt, but H5 is not a clean registered test.

## 2. The reduction

(a) Grouping by n: P_smooth depends on v only through n = q p' (lambda_n and phi_n = {-2 sqrt(n(Y+1))}): correct, so P_smooth = sum_n d_sec(n) h(n). Ranges: n <= Y^theta trivial (Y^theta ln Y), n >= Y^(1/3 + 2 eps) by g_k << lambda^(-2) (from P_edge <= 4/lambda and the tail 8/(3 lambda^2) of the vertex manuscript: recalled from there, fine): correct.

(b) Mobius: sum_{qp' = n, (q,p') = 1} h(p'/q) = sum_{e^2 | n} mu(e) sum_{q'p'' = n/e^2} h(p''/q') is correct (q = e q', p' = e p''), the sector condition is invariant, the phase becomes e(-2 k e sqrt(n'(Y+1))). The sentence "the e-sum costs a factor sum_e e^(2 theta - 1/2) ... converges after the trivial bound for e > Y^eps" is garbled. Replacement: for the e-th term apply step (d) with k -> ke, N -> N/e^2, L = k e^2 sqrt(Y/N), x = (ke)^2 Y: the bound reads x^(1/4) (N/e^2)^(1/4) L^(-1) x^(theta) = k^(2 theta - 1/2) e^(2 theta - 2) Y^(theta) (N/Y^(1/3))^(3/4), and sum_e e^(2 theta - 2) converges (exponent -1.37). No trivial bound for large e is needed. Sector identity #{q | n : sqrt(n/sigma) < q <= sqrt n} = (d(n) + [n square])/2 - #{q | n : q <= sqrt(n/sigma)}: correct (q <= p' iff q <= sqrt n; p'/q < sigma iff q > sqrt(n/sigma)).

(c) Exponent pair: for sum_{p' ~ P} e(F(p')), F = 2 k sqrt(q (Y+1) p'), F' ~ k sqrt(qY/P) = T/P with T = k sqrt(qYP) ~ k N^2 at P ~ N/q, N ~ Y^(1/3): the convention sum << (T/P)^kappa P^lambda for |F'| ~ T/P with the monomial class F ~ T (p'/P)^(1/2) is the standard one; the bound k^kappa N^(kappa + lambda) q^(kappa - lambda), kappa - lambda = -1/2 for both pairs, sum_{q <= Q} q^(-1/2) << Q^(1/2), Q = sqrt(2N/sigma) ~ Y^(beta - 1/3): all correct. Threshold: 5/18 + (beta - 1/3)/2 < 131/416 iff beta < 0.4076: correct. Locator band beta = 1/3: Q ~ 1, only q = 1, C_k << Y^(5/18) with (1/6, 2/3): correct. Partial summation for the sharp cut p' >= sigma q and the smooth weight: a log, correct.

Derived, not proved, in the file: the uniform smoothness of the weights w_N(n) = g_k(lambda_n) W(n/N) on the logarithmic scale (needed for the Schwartz norms of phi_1, phi_2 and for the partial summation in (c)); g_k(lambda) is continuous in lambda and its derivatives are bounded on dyadic ranges because the break curves of fbar move smoothly with lambda, but this is asserted, not shown.

## 3. Assembly

|g_k| << k^(-2): fbar_lambda is continuous (checked at the j_1 boundary: f -> 0 from both sides at phi = lambda/8) and piecewise C^1 with a derivative of bounded variation, so one integration by parts gives k^(-2): derived. With it the k-sum converges without truncation; the Vaaler fallback for |g_k| << 1/k is correctly described. The k-dependence k^(2 theta - 1/2) = k^0.13 of step (d) is right. No Mellin or sigma_{2it} uniformity is used anywhere: correct, the sector is a single sum.

## 4. The s-dependence

VERTEX_THEOREMS_25DEC.md line 19-20: the model indicator E(lambda, s; phi, theta_0) and P^(s)(lambda) = int int E dphi dtheta_0 depend on s, P_edge is its s-average. `hullmodel.py` f_exact(lam, s, phi): s-free when j = 0 (W_0 >= 1), s-dependent through arcs centred at -i s when j >= 1. The correction to the brief holds.

## 5. Registration and the refutation of H2

sha256 of PREDICTION.txt = 776c3ee8... matches REGISTERED.sha256. Fresh run (`hm_fresh.py 1e8 40`, seed 12821, 40 Y in [1e8, 1e8 + 2e6]): my right-to-left integer hull agrees with hullmodel's V on 40/40; |V - V_model - tail| <= 3.9 (H1 holds here). corr(P_pure, V - sum P_v) = -0.32 (n = 40, se ~ 0.15); corr(P_pure, Mix) = -0.79; slope of Mix on P_pure = -1.31 +- 0.17; variance bookkeeping Var(V_model) = 122.4 = 106.0 (P) + 295.1 (Mix) - 278.7 (2 Cov). Pooled over the five samples (h120: 1e7 n = 200 slope -0.82 +- 0.09, 1e8 n = 80 -1.09 +- 0.13, 1e8 n = 20 -1.03 +- 0.28, 1e9 n = 20 -1.04 +- 0.25; here 1e8 n = 40 -1.31 +- 0.17): slope -0.975 +- 0.062; shares of P in Var(V) between 0.0 and 0.10. So: H2 (share 30-70 %) is refuted, confirmed. "Uncorrelated" holds pooled (correlations between -0.32 and +0.16, shares <= 10 %). "Slope -1 within errors" holds pooled; the between-sample scatter is about 2 sigma on both sides, so an exact slope -1 is consistent but not established (open, as h120 says).

## 6. Label

Theorem H for P_smooth: proved modulo (R1) the divisor exponent and (R2) one exponent pair, after restating Lemma V's hypothesis as L <= x^(1 - delta) (needed for every k >= 2 and e >= 2), with two steps at the level "derived": the uniform log-scale smoothness of the weights and |g_k| << k^(-2). The e-sum sentence of step (b) should be replaced by the convergent form above. Section 159's conclusion stands: the bounded quantity has share <= 10 % of Var(V - mu) in every sample, so the theorem does not bear on the every-Y law.
