# Pilot: does Theorem 7Z hold for N = 3 mod 4 with the odd weight v_odd(x) = 2x e^{-pi x^2}(2 pi x^2 - 3/2)?
# Small N only (not in the test range).
import math, numpy as np, sympy
from lib7z import *
for N in [15, 19, 23, 231, 3*2213, 7*1223, 11*3*5, 43*47, 3*7*11*13]:
    T, V0, chi, k, v, y = T_and_parts(N)
    rhs = sum(float(np.sum(chi*v(k/(y/(h*h))))) for h in hs_of(N, 10**6) if h > 1)
    print('N=%-7d %-16s mod4=%d V(sqrtN)=%+.1e  T=%+.6f  rhs=%+.6f  diff=%.1e' % (N, str(list(sympy.factorint(N))), N%4, V0, T, rhs, abs(T-rhs)))
