# z_deltaro: Delta_ro of KNOTS 10f derived: it is the thinned column mean of the SQUARES in the sieved-integer window (24 Dec 2026, 22:15-22:40 UTC)

Setting as in z_rough: primes p = 1 mod 4 in a cell, moduli k = 1 mod 4 odd squarefree with k/xc in [0.9, 1.1] (K of them), integer
reference j = 1 mod 4 in the window coprime to the primes <= z (J_z of them), delta_z = P/J_z. Column mean E_k[S] = sum over the set's
elements N of c(N), c(N) = (1/K) sum_k (N/k) (per-element column mean; (N/k) = (k/N) for N = 1 mod 4).
Files: permean.py (c(N) for every N = 1 mod 4 in the window, square-shift part c_sq, classes), semi.py, verify.py, predict.py (derived
prediction, no prime symbols), split.py (7-smooth/rough split, 10f definition), logs *_A.log, *_C.log; PREDICTION.txt + .sha
(22:35:33 UTC, before any Legendre symbol of a prime of cell C).

## 1. Where the thinning law fails (computed, cell A = [3e5, 4e5))
c(N) = c_sq(N) + c_rest(N) with c_sq = (1/K) #{k in band: |k - N| = m^2} (deterministic +1). c_sq is the SAME for every class
(0.00868-0.00869 for all N, sieved z = 7..499, primes, semiprimes). All class dependence sits in c_rest: all N -0.0019, sieved z=7
-0.0006, z=499 +0.0013, primes -0.0021, "semiprimes with both factors > 499" +0.070 (median -0.003, 37 % positive: outliers).
The outliers are the SQUARES N = q^2 (q prime in (499, 632]): the 10f class "semiprime both > 499" contained them; (q^2/k) = +1 for
every k coprime to q, so c(q^2) = 0.998. 14 such squares x 0.998 x delta_499 = 13.3 = the whole 11-13 drop of the 10f ladder.

## 2. Derivation (proved for the symbol, derived for the count)
For a square N = s^2, (s^2/k) = 1 if gcd(k, s) = 1 and 0 otherwise, so c(s^2) = (1/K) #{k in band: gcd(k, s) = 1} = prod_{l | s} l/(l+1)
(the density of l | k among odd squarefree k is 1/(l+1)). Checked for all 42 (A) and 38 (C) squares: max |exact - derived| = 0.0004.
The primes contain no squares; the sieved integers coprime to the primes <= z contain the odd squares s^2 with spf(s) > z. Hence
  Delta_z := E[S^prime] - delta_z E[S^(z)] = - delta_z sum_{s odd, s^2 in window, spf(s) > z} prod_{l | s} l/(l+1) + residual,
and the 10f quantity Delta_ro (rough part, 7-smooth core of |j - k|) is the rough-shift part of the same sum (computed from the squares
and the band alone: which k have |s^2 - k| with a 7-smooth core).

## 3. Cell A (computed)
 z    delta   #squares  -delta*sum c(s^2)  Delta_z measured  residual   thinned mean without squares (primes: 25.88)
  7   0.343     20          -6.67            -5.79           +0.89       25.00
 13   0.409     17          -6.84            -6.32           +0.52       25.36
 29   0.497     14          -6.94            -6.63           +0.31       25.57
 71   0.611     14          -8.53            -8.31           +0.22       25.66
199   0.761     14         -10.63           -10.31           +0.32       25.56
499   0.953     14         -13.32           -13.10           +0.23       25.66
Split at z = 7: squares' thinned parts smooth 0.34 / rough 6.34; measured Delta_sm = +0.57, Delta_ro = -6.36 (10f). So Delta_ro = -6.36
is the squares to 0.3 %; the residual sits in the smooth part (+0.9, about 2 s.e.).
The 10f ladder "rises 32.1 -> 39.8 then drops to 26.7" is flat once the squares are removed (25.0-25.7 vs 25.9).

## 4. Registered test, fresh cell C = [900000, 1050000) (P = 5425, K = 39386): 7 of 7
 R1 Delta_7:   pred -5.25, measured -4.30 (18 %, |diff| 0.95 < 1.0): pass
 R2 Delta_499: pred -9.25, measured -9.13 (1.3 %): pass
 R3 Delta_13, 29, 71, 199: pred -5.56, -5.48, -6.22, -7.62; measured -4.98, -5.07, -6.01, -7.43 (10, 8, 3, 3 %): 4/4 pass
 R4 Delta_ro (z = 7): pred -5.06, measured -5.66 (12 %): pass        [Delta_sm measured +1.35, squares' smooth part 0.19]
 R5 thinned means without squares: 25.96, 26.32, 26.50, 26.69, 26.71, 26.78 vs primes 26.91: all within 1.2: pass
 R6 c(s^2) derived vs exact: max deviation 0.0004 < 0.002 over 38 squares: pass
 R7 all Delta_z negative, |Delta_z| increasing from z = 29 to 499: pass
Refutation clause not triggered.

## 5. Reading
Delta_ro is not a property of the primes at the last sieve step and not a semiprime effect: it is an artefact of the integer reference,
which keeps the squares s^2 (column identically +1 on k coprime to s) while the primes have none. With the squares removed from the
reference, the thinning law E[S^prime | parts] = delta_z E[S^(z) | parts] holds at every sieve level z = 7..499 to within about one
sign per column (residual +0.2 to +0.9 on A, +0.1 to +0.9 on C, all in the smooth part; not derived, ~2 s.e.). The near-field pair term
of 10f becomes V_1 = Goldbach + square shifts (10a) + local cross terms (10c) + delta * (integer smooth-rough cross term with the squares
removed, exact by 10d) + 2 Delta_ro E[S_sm]/P with Delta_ro = -delta * (rough part of sum_{s^2} prod_{l|s} l/(l+1)), i.e. every piece is
now derived or exactly computable. The "constant" -6.4/-6.7 of A and B is a coincidence of window geometry: Delta_z scales as
delta_z x (number of odd squares in the window with spf > z) x 0.85, roughly (sqrt(x2) - sqrt(x1)) / (2 log x) x prod_{q<=z}(1 - 1/q)/(1 - 1/q...).

Labels: 1 computed; 2 proved (symbol) / derived (count, to 4e-4); 3 computed; 4 registered 7/7; 5 reading. Not done: the smooth-part
residual of about +1 sign per column.
