# W1a: twin-pair class excess over Z from the zero diagonal (registration)

Registered 2026-12-16 ~23:27 UTC, before any prime was counted in this directory. Numbers: pred.txt
(output of predict.py, lfun.py; all three files frozen with this one, sha256 in PREDICTIONS.sha256).

## Definitions (binding)

* N_r(d,x) = #{p <= x prime, p = r mod d}; pi_d = sum over gcd(r,d)=1 of N_r; phi = phi(d); d = 3..60 (58 moduli).
* Class excess V_pi(d,x) = sum_{gcd(r,d)=1} N_r^2 - pi_d^2/phi = (1/phi) sum_{chi != chi0 mod d} |pi(x,chi)|^2 (Parseval).
  Link to twin pairs (exact identity): P_d(x) := #{p < p' <= x : d | p'-p} = (pi_d^2/phi + V_pi + omega_d(x) - pi(x))/2,
  omega_d(x) = #primes p | d, p <= x. The leading HL value pi_d^2/(2 phi) and the "diagonal" -pi/2 are of size x^2/log^2 x and
  x/log x; V_pi is the next layer, of size x/log^2 x, and that layer is exactly the zero quadratic form. (HL with the
  Montgomery-Soundararajan secondary term fixes only the first two layers; it says nothing at x/log^2 x, so the "excess over HL"
  at the scale tested here is V_pi itself.)
* Normalised: E_pi(d,x) = V_pi (ln x)^2 / x. Same with log p weights: Theta_r, V_theta, E_theta = V_theta/x. With prime powers
  (Lambda weights): Psi_r, V_psi, E_psi = V_psi/x.
* Checkpoints x_k = round(10^(6 + k/100)), k = 0..K, K = 500 (x = 1e11) if the run gets there; the verdict uses the largest K
  reached, provided x_K >= 1e10 (K >= 400), else the verdict is INCOMPLETE. Log-average: M(d) = (1/(K+1)) sum_k E(d,x_k)
  (uniform in ln x). Predictions for any K come from predict.py K (same code); pred.txt lists K = 400 and K = 500.

## Prediction (derived, zero-free)

On GRH with simple zeros, for primitive chi mod q (parity a): psi(x,chi)/sqrt x = -sum_rho x^{i gamma}/rho + o(1), and the
log-average of |.|^2 is the diagonal S(chi) = sum_rho 1/|rho|^2. With rho(1-rho) = |rho|^2 on the line and the Hadamard
product of xi(s,chi) = (q/pi)^{(s+a)/2} Gamma((s+a)/2) L(s,chi) (Re B = -sum Re 1/rho):

  S(chi) = 2 Re xi'/xi(1,chi) = log(q/pi) + digamma((1+a)/2) + 2 Re L'/L(1,chi)                    (no zeros needed)

  W(chi) = sum_rho 1/|rho|^4 = 2 S - 2 Re (xi'/xi)'(1,chi),  (xi'/xi)'(1) = trigamma((1+a)/2)/4 + L''/L - (L'/L)^2 at s = 1.

Imprimitive chi mod d: same S, W as the inducing primitive character (differences are O(log^2 x)). Real nonprincipal chi
(chi^2 = chi0) carry the prime-square term: theta(x,chi)/sqrt x = -sum x^{i gamma}/rho - 1, and for pi(x,chi) log x/sqrt x the
constant is c(x) = ln x li(sqrt x)/(2 sqrt x) (-> 1), while each zero term gets the factor g(rho L) = 1 + 1/(rho L) + 2/(rho L)^2.
Hence, with n_R = number of real nonprincipal characters mod d:

  D_psi(d)   = (1/phi) sum_{chi != chi0} S(chi*)
  D_theta(d) = D_psi + n_R/phi
  P_pi(d)    = (1/phi) [ sum (S + W <1/L>) + n_R <c(x)^2> ]   (<> = average over the checkpoints, L = ln x)

L(1), L'(1), L''(1) by Euler-Maclaurin per residue class (M = 400 blocks, Bernoulli terms to B14). Validation (done before
registration): L(1,chi_4) = pi/4 to 3e-15; L'(1,chi_4) against pi/4 (gamma + 2 ln 2 + 3 ln pi - 4 ln Gamma(1/4)) to 7e-15;
L(1,chi) against the digamma formula for every primitive chi of conductor <= 60, and L', L'' at M = 200 vs 800: worst 1.5e-13.
S(chi_4) = 0.155568 vs the first 10 zeros of L(s,chi_4) (0.11491) plus density tail (0.0414): 0.1563. W(chi_4) = 0.001836 vs
first 10 zeros 0.001824.

## Tolerances (derived, lesson 3)

* sigma_d: off-diagonal residual of a finite log-window of length Lambda = ln(x_K/1e6). Model: zeros at their smoothed positions
  N(t) = (t/2pi) log(qt/(2 pi e)) = n - 1/2 (both signs, |gamma| <= 100), random phases, window factor |A(w)|^2 = min(1, 2/(w Lambda)^2)
  for each pair of zeros of one character (w = gamma - gamma'), plus the cross term with the constant -1 for real characters;
  chi and conj(chi) counted as one fully correlated term. sigma_d = sqrt(sum var)/phi.
* sys_d = 5 <1/L^2> (sum W)/phi bounds the second-order terms of |g(rho L)|^2 (only for P_pi).
* Known weakness, declared: an unusually low zero (gamma << smoothed position) is not in the model and would make sigma_d too small
  for the moduli it divides.

## Rules (binding)

* G0 gate (lesson 5): pi(x) at x = 1e6, 1e7, 1e8, 1e9, 1e10 (and 1e11 if reached) equals 78498, 664579, 5761455, 50847534,
  455052511, 4118054813; and all N_r(d) at x = 1e7 and 1e8 equal an independent Python bytearray sieve. Else halt and fix.
* R1 (psi): |M_psi(d) - D_psi(d)| <= 3 sigma_d for >= 55 of 58 moduli.
* R2 (theta): |M_theta(d) - D_theta(d)| <= 3 sigma_d for >= 55 of 58.
* R3 (pi, the twin-pair class excess): |M_pi(d) - P_pi(d)| <= 3 sigma_d + sys_d for >= 55 of 58.
* R4 (aggregate, pi): A = mean_d M_pi/P_pi lies in 1 +- tau, tau = 3 rms_d((sigma_d + sys_d)/P_pi(d)) (no 1/sqrt 58 credit:
  moduli share characters).
* R5 (Cramer random model rejected): at x = 1e10, V_pi/(pi_d (1 - 1/phi)) < 0.25 for every d (random classes give ~1;
  zeros give ~ D/ln x ~ 0.05).
* R6 (the arithmetic term matters): sum_d (M_psi - D_psi)^2 < (1/4) sum_d (M_psi - D_naive)^2, D_naive = D_psi without the
  2 Re L'/L(1,chi) term (column 11 of pred.txt).

## Held-out split for data-born conjectures

Training: checkpoints with x <= 1e9 (k <= 300). Test: k > 300. Every conjecture is registered (CONJECTURES_n.md + sha256)
before its test-part statistic is computed.
