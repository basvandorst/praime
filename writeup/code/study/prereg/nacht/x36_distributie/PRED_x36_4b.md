# PRED_x36_4b (agent X36). Extension of cycle 4 to other n in F_3[t], my own addition. Written after the verdict of
cycle 4 (known: n = 9: phi = 0.0285, 0.0163, 0.0119 +- 0.0063, -0.0082 +- 0.0024 at N = n, n+1, n+2, n+4) and before any
phi at N > n for n != 9 exists. Known from the gates: origin values at n = 7 (0.0225) and n = 11 (0.0254), X33's r_K.

## Why: cycle 4 is one n, and its N = n + 1 point is a single deterministic number at an EVEN degree (X33: at even
degree the real character mod t^3 - t has full-size sums over irreducibles and r_K scatters by about +-1, i.e.
+-0.017 in phi). With odd n the point N = n + 1 is always even. So I add even n as well.

## Data (q4b.sh, same fqw, all intervals, no reruns): q = 3, n = 5, 7, 8: N = n, n+1, n+2, n+4; n = 10, 11: N = n, n+1, n+2.
Pooled over the five fresh n: R_k = mean of phi(n + k)/0.0268, error = scatter over n / sqrt(count).

## Rule (verdict4b.py, frozen): the brief's rule on the pooled values:
ORIGIN if R_1 <= 0.25 and R_1 + 2.58 se <= 1; PINNED TOTAL if R_1 >= 0.65 and R_4 <= R_1 - 2.58 se; else UNDECIDED.
My forecast (from n = 9: 0.61, 0.44, -0.30): FADE = R_1 in [0.35, 0.80], R_2 in [0.15, 0.65], R_1 > R_2, R_4 <= 0.25.
