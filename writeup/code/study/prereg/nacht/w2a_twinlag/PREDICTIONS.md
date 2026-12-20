# W2a predictions: twin lag correlations at degree 27 from the zeros (registered 2026-12-16 23:57 UTC)

Status at registration: no degree-27 data of any kind (no A(27,h), no degree-27 irreducible table) has been
computed in this directory or read from anywhere. Known to me before writing: W1b's measured lag correlations
for pairs ending at n <= 26 (test_X1_T1.txt, read at the start), including (25,26) -0.0672, (24,26) -0.0417,
(23,26) -0.0370. These were NOT used for any calibration (calibration used pairs with b <= 25 only); the model
values for b = 26 are listed below as a retrodiction without verdict.

## Statistic (identical to W1b lags.c / lagtest.c)

g ranges over 1 <= g < 2^(n-2), h = t(t+1)g, A(n,g) = #{(P,Q) monic irreducible of degree n: P + Q = h}.
S(g) = prod over irreducible q | g, deg q >= 2, of (2^deg q - 1)/(2^deg q - 2). c(n,j) = sum_{deg g = j} A /
sum_{deg g = j} S. R_n(g) = (A(n,g) - c S(g)) / sqrt(c S(g)). corr(a,b) = Pearson correlation of R_a(g), R_b(g)
over all 1 <= g < 2^(a-2) (a < b, same g).

## Derivation (summary; full text in the final report)

1. Fourier on the u-space (P = t^n + 1 + t + t(t+1)u): A_n(g) = 2^-(n-2) sum_v |W_n(v)|^2 (-1)^(v.g). At the
   rational frequencies a/f (f squarefree, all prime factors q of degree >= 2) W = M + dW with M = I mu(f)/Phi(f).
   sum |M|^2 e(h a/f) is the Hardy-Littlewood term (the singular series, = c S). The cross term 2 M dW is LINEAR in
   the prime-class errors. Summing over a with Ramanujan sums and collecting primitive characters gives exactly
       E_lin,n(h) = 2 (A_HL(h)/I_n) sum_f mu(f) w_f sum_{chi primitive mod f} conj chi(h) pi_n(chi),
   w_f = prod_{q | f} 1/(|q| - 2)   (the weight |f| / (Phi(f)^2 prod(1 - 1/Phi_q^2)) collapses to w_f).
   Meaning: an excess of degree-n primes in the class h mod q kills twins at shift h (P = h mod q gives q | P + h),
   at the HL density, once for each ordering of the pair.
2. Orthogonality of primitive characters over g, and E_g[S(g) 1_{(g,f)=1}] = E[S] prod_{q|f} (|q|-2)/(|q|-1):
       Cov_lin(a,b) = 4 M1(a,b)/(I_a I_b) * sum_f (w_f/Phi(f)) * C_f(a,b),
       C_f(a,b) = sum_{chi primitive mod f} Re pi_a(chi) conj pi_b(chi),
   M1 = sqrt(c_a c_b) mean_{g < 2^(a-2)} S(g), c_n = I_n (I_n - 1) / sum_{g < 2^(n-2)} S(g) (prime-free; equals the
   measured c(n,j) to 1e-4 at every stratum for n <= 25).
3. Zeros. n pi_n(chi) = -1 - sum_j alpha_j^n (+ Mobius terms), |alpha_j| = sqrt 2, the -1 being the trivial zero
   u = 1 that every character over F2 has. Diagonal: C_f ~ (2^a/(ab)) sum_chi conj s_m(chi), s_m = sum_j alpha_j^m,
   and for prime f of degree > m exactly sum_{chi != chi0} s_m = 2^m + 1 - Phi(f) (trivial zero + vanishing of
   sum_chi psi_m). So each modulus gives about -2^a/(ab) per primitive character with weight w_f/Phi(f), i.e. about
   1/4 per degree of f: the anticorrelation is -2^(-m/2) times the number of degrees of moduli that carry the linear
   term, over ab V. In the numbers below the diagonal is NOT used: C_f(a,b) is computed exactly from the
   L-functions (coefficients from monic polynomials of degree < deg f, Newton identities, Mobius formula) for every
   f of degree <= 13 (zl.c, zl13.c: 1+0+1+2+3+8+13+30+55+116+225+458+907+1824 moduli). Gate: C_f equals the
   class-count value for all 243 cases deg f <= 6, n = 17..20 (gate.py).
4. Cutoff (the one calibrated choice). The linear term is carried by moduli up to about half the degree (sieve
   limit: P + h of degree n is prime iff it has no factor of degree <= n/2; Dirichlet major arcs of the u-space
   have deg f <= (n-2)/2). Per-g check on training (rlin.c, rlin2.c, rlreg.c): regressing R_n on the per-degree
   components of R_lin gives coefficients 1.00 +- 0.01 for deg f <= n/2 - 2 at n = 22 and 0.93, 0.86 at n/2 - 1,
   n/2 (at n = 18 the fall starts at n/2 - 3); the covariance of R_lin(18) and R_lin(19) with deg f <= 9 is -0.0607
   against the measured covariance -0.0593. The hard cutoff on deg f was chosen on training pairs (b <= 25) among
   {(a-2)/2, (a-1)/2, a/2, (a+1)/2, (a+b)/4, (b-1)/2}: T = (b-1)/2 (all degrees <= floor T, weight T - floor T on
   degree floor T + 1). Training residual rms (21 pairs, 17 <= a < b <= 25): lag 1 0.0059, lag 2 0.0030,
   lag 3 0.0031 (rule a/2: 0.0059, 0.0033, 0.0075). For all three targets T = 13.
5. Denominator V_n = Var_g R_n is not derived from zeros: linear extrapolation of the measured n = 20..25 values
   (0.5750 ... 0.6460): V_26 = 0.6568, V_27 = 0.6697 (V_b over the a-range equals V_b to 0.002 in training).

## Predictions (b = 27)

| pair | lag | pred | tol | window | rule a/2 (no verdict) | baseline B1 -2^(-m/2)/(a/2-2) | baseline B2 training (n+1/2) corr |
|---|---|---|---|---|---|---|---|
| (26,27) | 1 | -0.0608 | 0.0177 | [-0.0786, -0.0431] | -0.0608 (T=13.0) | -0.0643 | -0.0652 |
| (25,27) | 2 | -0.0443 | 0.0091 | [-0.0533, -0.0352] | -0.0420 (T=12.5) | -0.0476 | -0.0465 |
| (24,27) | 3 | -0.0255 | 0.0094 | [-0.0350, -0.0161] | -0.0222 (T=12.0) | -0.0354 | -0.0317 |

tol = 3 sqrt(sigma_model^2 + sigma_samp^2 + sigma_V^2): sigma_model = training residual rms of the same lag;
sigma_samp = (1 - r^2)/sqrt(N_g), N_g = 2^(a-2) - 1 independent g (lesson 3; per-stratum correlations scatter as
1/sqrt(2^j): 107 of 108 training strata within 3 sigma); sigma_V from a 0.007 error in V_27.

Retrodiction b = 26 (data seen before, no verdict): (25,26) -0.0690; (24,26) -0.0425; (23,26) -0.0379 (measured by W1b: -0.0672, -0.0417, -0.0370)

## Verdict rules

* P1 (main): each of the three corr values lies in its window. PASS = 3/3.
* P2 (discrimination): |measured - pred| < |measured - B| for at least 2 of the 3 pairs, separately for B1 and B2.
* P3 (strata): for each target pair the correlations within the strata deg g = j, j = a-3 down to a-8, lie within
  3 (1 - r^2)/sqrt(2^j) of that pair's overall corr. PASS = at most 1 of the 18 outside (expected 0.05).
* Gate (lesson 5): the degree-27 irreducible count equals (1/27) sum_{d|27} mu(d) 2^(27/d) and sum_g A = I(I-1);
  the engine reproduces W1b's A_24 and D_24 byte for byte (checked before registration).
