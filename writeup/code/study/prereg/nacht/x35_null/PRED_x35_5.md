# PRED_x35_5 (agent X35): is the origin deficit of the pinned sieve in the bilinear part at X34's level W?
Worry about cycle 4 (thought of after registering it): at W = 2 the "bilinear" energy sum (E - L_2)^2 still contains
the linear modes of the characters mod q > 2 (single-divisor terms modulated by the small primes of the other
point). X34's residual r is defined at W >= 210, where those are in L_W. A single-divisor count in a window anchored
at the origin of the pinned sieve is a rounding (variance 1/12) instead of a random flooring (1/6): that halves the
linear energy (seen: sum L_2^2 pinned/mean 0.51 - 0.56 for u >= 4.7) and would also lower sum (E - L_2)^2 without
touching the truly bilinear part. So the deficit of cycle 4 may be K_first physics, not eps physics.
New code: null35c.c = null35b.c plus L_W(h) = sum_n phi_W(n)[f#_W(n+h) + f#_W(n-h)] by FFT with the realisation's
own residues mod the primes of W (f#_W = (W/phi(W)) 1[n not removed by the primes of W]), output sum L_W^2 and
sum (E - L_W)^2. Gate (before this file): x = 2048, z = 13, one residue choice: W = 2, 210, 2310 against direct
O(N^2) sums in python, equal to 11 digits; W = 2 reproduces the L_2 of null35b.
Data (q5.sh): unthinned sieve, pinned once against random translates (seeds 1..n, the same translates as cycles 2, 4):
x = 2^18: z0 = 19, 31, 47, 61, 101 (200 translates); 2^20: z0 = 31, 41, 47, 61, 101 (100); 2^22: z0 = 47, 71 (60).
Seen before this file: the W = 2 values of 2^18/19, 31, 47, 61, 101 and 2^20/31, 47, 61 (cycle 2 interim), and a
tiny dry run (x = 4096, z0 = 13, 40 translates: W = 2310 ratio 0.76, rank 13 of 40). No W-level number at x >= 2^18.
Prediction (verdict5.py), on the seven cases with 3.55 <= u <= 4.3 (2^18: 19, 31; 2^20: 31, 41, 47; 2^22: 47, 71),
statistic rank of the pinned sieve's sum (E - L_W)^2 among its translates:
* P5 (W = 2310, and W = 210 reported the same way): TYPICAL, i.e. at least six of the seven cases lie in the middle
  90 percent of their translates: the W = 2 deficit is linear-mode physics and disappears at X34's W.
* The alternative, ORIGIN DEFICIT, needs at least five of the seven in the lowest 5 percent; then the pinned small
  and middle primes produce a deficit of truly bilinear energy with the sign of eps, and that is the first candidate
  mechanism. Anything else is MIXED.
My confidence in TYPICAL is moderate (about 60 percent). For u <= 3.4 I expect the W = 2 excess (ratio 1.4 - 1.7) to
shrink strongly at W = 2310 (reported, no rule).
