# W2b round 3 (registered 2026-12-17 00:10 UTC, before the test set below exists)

Hashes: bfit.json 6f03deb11b5e9e74e932f54540c00464667802020ef8aea763eaead37debb57c, bfit.py 84329abd788ad49974003f7829f273e923033881ba9a100679e90851fd87c945.

Test set PSB: `./fpat pentsample 341 380 1 4000 101` (odd n only are used: 20 values of n).

B1 (graded parity bias outside the P1 classes; data-mined). Odd n, squarefree pentanomials.
s = +1 if n = +-1 mod 8, s = -1 if n = +-3 mod 8; b = number of mids e in {a, b, c} with e mod 4 not in {0, n mod 4}.
(b = 0 is law P1: parity forced.) Sign-adjusted bias s * (fraction with r odd - 1/2), pooled over PSB per (s, b),
equals the 1/n-fit prediction at n = 360 (bfit.json, fit on n = 41..80 exhaustive and 100..200 sampled):
 (s,b) = (+1,1) 0.1212, (+1,2) 0.0841, (+1,3) 0.0499, (-1,1) 0.1119, (-1,2) 0.0814, (-1,3) 0.0175,
within 3 sqrt(sd_pred^2 + chi2dof * 0.25 / N) (N = rows in the cell; sd_pred, chi2dof from bfit.json).
B1b (ordering): for both s, bias(b=1) > bias(b=2) > bias(b=3) and bias(b=2) > 0.04.
Training shows the bias does not decay with n (bins 100-150 vs 150-200 move away from 1/2), so the parity of
the number of factors of a pentanomial stays predictable beyond Swan-type exact classes.

Candidates since LAWS_2: rational guesses for the b-graded values (1/2 + 2^-(b+2): 0.625, 0.5625, 0.531; b = 1
misses by 9 sigma, dropped); B1 registered. Running total: about 34 tried, 25 registered.
