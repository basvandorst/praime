# THEORY_x34: second order of the pinning expansion over Z (agent X34, 2026-12-18)

## 1. Exact bookkeeping
f = Lambda on odd n <= x. For an even squarefree W let f#_W(n) = (W/phi(W)) 1[(n,W)=1] (the sieve model of f at
level W, mean 2 on odd n), phi_W = f - f#_W. Then, exactly,
  R(h) = M_W(h) + L_W(h) + B_W(h),  M_W = sum f# f#,  L_W(h) = sum_n phi_W(n) [f#_W(n+h) + f#_W(n-h)],
  B_W = sum_n phi_W(n) phi_W(n+h),  E = L_W + Q_W,  Q_W = B_W - [S(h)(x-h) - M_W(h)],
  sum_h E^2 = sum L_W^2 + 2 sum L_W Q_W + sum Q_W^2.
L_W is the part of E that is linear in the fluctuation: the principal characters of the moduli q | W give
S_W(h) [P(x-h) + P(x) - P(h)], the other characters mod q | W give the rest. W = 2 is the plain mean subtraction.

"HL value" of a piece: expectation in the ensemble that has the true residues mod the primes of W and the exact
Hardy-Littlewood singular series for all other primes (k-point function prod_i f#_W(n_i) x S_k^{>W}), repeated
points by Lambda^2 -> log n Lambda. hl3.c evaluates HL[sum L_W^2] (all two-point terms) and HL[sum L_W E] (all
three-point terms, triple singular series from tables and one gcd) by brute force, O(x^3), x <= 8192.
r(W) is then defined by c_raw W1 = (true - HL)[sum L_W^2] + 2 (true - HL)[sum L_W Q_W] + r(W) W1, so that
r(W) W1 = (true - HL)[sum Q_W^2] with HL[sum Q_W^2] := D(1 + T3 + T4) - HL[sum L_W^2] - 2 HL[sum L_W Q_W].

## 2. The cross term is not there (the hypothesis I was given)
Why it had to vanish: HL[L_W(h) Q_W(h)] = sum_{n,m} F_h(n) F_h(m) [kappa_3(m; n, n+h) + kappa_3(m+h; n, n+h)] with
kappa_3 the connected triple function of the primes not dividing W. Summing the third point over a window gives
-(S^{>W}(h) - 1) x (the two-point deficits) + diagonal, because the deficit of the conditional series
S_3(0,h,m)/S(h) at its two excluded points is prod_p p/(p-1) at both, whatever h is (the coefficients T_q(0) =
T_q(h) = 1/phi(q)): the triple level is exactly pair additive. So HL[L_W Q_W](h) is proportional to
S_W(h)^2 (S^{>W}(h) - 1), which averages to zero over h; what is left is the free third cumulant, known to be
o(x^2) (Montgomery-Soundararajan).
Numbers (exact): 2 HL[sum L_W Q_W]/W1 = 0.073, 0.041, 0.023, 0.013 at x = 1024, 2048, 4096, 8192 (W = 2); the
same decay for W = 6, 30. On the true primes: |2 sum L_W Q_W|/W1 <= 0.008 at 13 x between 1e6 and 8.4e6 for
W = 2 .. 30030 (rms 0.002). Both sides are zero at order x^2, and the sign of the HL value is positive anyway.

## 3. The linear part: closed form confirmed, and it saturates
HL[sum L_W^2]/(2 x^2) = integral over theta of
  prod_W v(-(gamma + log 2 pi), +1) + sum over q | W, q > 1 of w_q rest_q [n_even v(beta_q, +1) + n_odd v(beta_q, -1)],
  v(beta, s) = beta g_b(theta, s) + g_J(theta, s),  beta_q = log q - gamma - log 2 pi,
  g_b = 2(1-theta) + 2 s (1 - 2 theta)_+ ,
  g_J = -F(theta) - F(1-theta) + s [2 F(1-theta) - F(1-2 theta)]   (theta < 1/2)
      = -F(theta) - F(1-theta) + s [2 F(theta) - F(2 theta - 1)]   (theta > 1/2),  F(t) = t log t,
  w_q = prod_{p|q} p/((p-1)^3 + 1), rest_q = prod_{p | W, p not | q} (1 + 1/(p-1)^3), n_even +- n_odd as in hlprof.py.
(This is x32's S_HL with its theta profile written out.) Brute force at x = 4096: totals -3.2707 (W = 2; limit
-3.2761), -3.6796 (W = 6; closed form -3.687), -3.6976 (W = 30; -3.715); band profiles agree to 0.01 .. 0.04.
K_first(W) = (true - HL)[sum L_W^2]/W1, true part measured exactly by FFT (tr.c):
  W            2      6      30     210    2310   30030
  13 x pooled  2.913  3.348  3.515  3.585  3.597  3.590
The sum over characters converges by W = 210; there is no logarithmic drift in the linear part (x32's -0.386 per
unit character weight would lower K_first by 0.14 between W = 210 and 30030; measured +0.005 +- 0.01).
The true part fluctuates from x to x (zeros): K_first(2310) ranges 3.48 .. 3.72 over the 13 x.

## 4. Where the missing negative term is
c_raw = K_first(W) + r(W), and r(W) = (true - HL)[sum Q_W^2]/W1 is the same for W = 210, 2310, 30030.
Measured form (development data): r(theta, x) = -a(x) (1 - theta) within errors in four and in eight bands,
a = 0.90 at x = 1e6 .. 8e6 and 1.37 at 1.3e8 .. 4.6e8. In E(h)^2 this is -2 a S(h)^2 (x-h)^2 / x: a relative
correction -2a/x to the four-point function of two parallel pairs at any separation, uniform in the positions.
For comparison the uniform pair-superposition term is +4 (gamma + log 2 pi)/x = +9.66/x. So the bilinear part
takes back 19 percent (x = 3e6) to 28 percent (x = 2e8) of what pair superposition gives.

## 5. What I can and cannot derive for r
Ruled out as the source, with the order each one actually has:
* HL value or true value of the cross term: o(x^2) (section 2).
* More linear modes (characters of larger conductor): saturate (section 3).
* Products of two pair excesses, or a pair excess times a local singular-series tail: O(x log^2 x).
* The constants in the zero-counting functions (7/8, -+1/8) on the shoulders of the major arcs, and the 1/N
  non-Gaussian term of a finite sum over zeros: O(x^(3/2) log x) after summing the arcs.
* A constraint on sum_h Q(h) (the window identity): reduces each Var Q(h) by a relative 1/x only.
Not derived: the value of a(x) and its growth. The Hardy-Littlewood four-point function of two parallel pairs has
a tail (rho(d) - 1) ~ -(log d + A)/(S(h) d) (two simultaneous coincidences; this is why T4 = -0.9 and kappa tends
to a constant below 1), so a mismatch at d ~ x would carry one more logarithm than the pair excess does. That
would give a(x) = lambda log x + mu. It is a guess about the form, not a derivation, and cycle 2 tests the form.

## Addendum 14:18 UTC (after cycles 3 - 6; the sections above were written at 13:32 and are left as they were)
* The guess above that the residual is a uniform relative four-point correction with weight S(h)^2 is wrong:
  cycles 3 and 4 (registered) show the weight of S(h), one power.
* Post hoc: in units of the diagonal term D the residual is nearly constant in x, eps = -r W1/D = 1.3 to 1.5 percent
  from 3e4 to 4.6e8, with profile about 2.1 (1 - theta) percent. So sum_h E^2 = D(1 + T3 + T4 - eps) + K_first W1
  describes all the data with one new constant. No derivation; see RESULTS_x34.md for what is and is not established.
