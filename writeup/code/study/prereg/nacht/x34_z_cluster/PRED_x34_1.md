# PRED_x34_1 (registered before any of the data below exist), agent X34, 2026-12-18

Definitions: f = Lambda on odd n <= x, f#_W = (W/phi(W)) 1[(n,W)=1], phi_W = f - f#_W,
L_W(h) = sum_n phi_W(n) [f#_W(n+h) + f#_W(n-h)], Q_W = E - L_W, E(h) = R(h) - S(h)(x-h), W1 = 2 sum_h S(h)^2 (x-h).
K_first(W) = (true sum_h L_W^2)/W1 - HL[sum_h L_W^2]/W1, the HL value from the closed form in hlprof.py
(principal part -3.2761 prod_{p|W}(1+1/(p-1)^3) plus primitive characters with beta = log q - gamma - log 2 pi;
checked against exact brute force at W = 2, 6, 30, x <= 4096).

Development data seen: hl3 at x = 1024, 2048, 4096 (W = 2, 6, 30); tr at the seven x29 calibration x <= 2^23.

Claim under test: in E^2 = L_W^2 + 2 L_W Q_W + Q_W^2 the cross term carries nothing at order x^2, neither in the
Hardy-Littlewood value nor on the true primes, and the linear part (truth minus HL) converges as W grows.
So the missing negative term is not the cross term and not the linear part; it sits in truth minus HL of sum Q_W^2.

P1a (HL cross term keeps decaying). hl3 at x = 8192 (not run yet): 2 HL[sum L_W Q_W]/W1 lies in
  W=2: [0.0105, 0.0159], W=6: [0.0134, 0.0202], W=30: [0.0145, 0.0220]  (0.45 to 0.68 times the x = 4096 values).
  PASS if all three are inside.
P1b (true cross term is zero). tr at the fresh x = 1250000, 1750000, 2500000, 3500000, 5000000, 7000000 (not run yet),
  W = 2, 6, 30, 210, 2310, 30030: |2 sum L_W Q_W / W1| <= 0.012 in all 36 cases. PASS if all 36 hold.
P1c (the linear part saturates). Mean over the six fresh x of K_first(W): each of W = 210, 2310, 30030 in
  [3.48, 3.63], and mean K_first(30030) - mean K_first(210) in [-0.05, +0.05]. (A log drift of -0.386 per unit
  character weight, as in THEORY_x32, would give -0.14.) Mean K_first(2) in [2.87, 2.92]. PASS if all five hold.
Overall PASS only if P1a, P1b and P1c pass. No reruns, no change of x after the first run.
