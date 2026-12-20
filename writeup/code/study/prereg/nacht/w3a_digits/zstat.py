import sys, cmath
from math import pi, sqrt, gcd
from fractions import Fraction
from collections import Counter
from dirichlet import *
from roots import roots

def analyse(K, maxden=720):
    E, ms, G, D, chars = setup(K)
    stats = Counter(); dens = Counter(); total = Counter()
    for c in chars:
        if not any(c): continue
        A = L_coeffs(c, K, E, ms, G, D)
        rs = roots(A)
        order = max(2 ** E[m] // gcd(c[i], 2 ** E[m]) for i, m in enumerate(ms))
        cond = 1 + max(m * 2 ** (E[m] - 1 - (gcd(c[i], 2 ** E[m]).bit_length() - 1)) for i, m in enumerate(ms) if c[i])
        nrat = 0; nont = 0
        for r in rs:
            rho = 1 / r
            if abs(abs(rho) - 1) < 1e-6: continue
            nont += 1
            x = cmath.phase(rho) / (2 * pi)
            f = Fraction(x).limit_denominator(maxden)
            if abs(float(f) - x) < 1e-10:
                nrat += 1; dens[f.denominator] += 1
        stats[(cond, order, nont, nrat)] += 1
    return stats, dens
if __name__ == "__main__":
    for K in range(3, int(sys.argv[1]) + 1):
        st, dn = analyse(K)
        print("K =", K, "denominators", dict(sorted(dn.items())))
        for (cond, order, nont, nrat), v in sorted(st.items()):
            if cond == K: print("   conductor t^%d order %d: %d nontrivial zeros, %d at rational angle: %d chars" % (cond, order, nont, nrat, v))
