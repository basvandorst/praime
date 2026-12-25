# quick check of the odd-even term at a0.1 and L, class 1, primes and level 7, training cell
import numpy as np, math, sys
sys.argv = ["x", "350000", "A", "/home/bas/praime/writeup/code/study/knots/z_zero/P_A.json"]
src = open("pairsum.py").read(); src = src[:src.index("out = {}")]
exec(src)
for name, a in (("a0.1", 0.1), ("L", None)):
    k = 350001; P = Pj[f"{name}|1"]["P"]
    x1, x2 = (0, 4 * k) if a is None else (math.ceil(k * (1 - a / 2)), math.ceil(k * (1 + a / 2)))
    rp = rho_prime(x1, x2); ri = rho_int(x1, x2, 7)
    tot, NE, Lw = pair_sum(k, 1, x1, x2, True, None, rp); tot7, NE, Lw = pair_sum(k, 1, x1, x2, False, 7, ri)
    print(f"{name}: rho_prime {rp[1]:.4f}/{rp[5]:.4f} rho_int7 {ri[1]:.4f}/{ri[5]:.4f} | prime own_sm {tot/P:.4f} (meas a0.1 1.0408, L 1.0597) | level-7 {16*P/Lw**2*tot7:.4f} (meas 1.0047, 0.9659)")
