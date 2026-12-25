"""Closed-form search for I (and I1 = I - I0, 4I/pi, pi^2 I/2) with mpmath.identify / pslq at the available precision.
usage: pslq.py I_value err"""
import sys, itertools
from mpmath import mp, mpf, identify, pslq, pi, log, zeta, cbrt, sqrt, gamma, euler, catalan

I = mpf(sys.argv[1]); err = mpf(sys.argv[2])
mp.dps = 20
I0 = mpf(3) / 2 * cbrt(4) - mpf(3) / 20 * cbrt(32)
targets = {"I": I, "I1=I-I0": I - I0, "4I/pi": 4 * I / pi, "pi^2 I/2 = C_v pi^4/4... (C_v=2I/pi^2)": 2 * I / pi ** 2,
           "I^2": I ** 2, "I^3": I ** 3}
consts = {"pi": pi, "pi^2": pi ** 2, "log2": log(2), "log3": log(3), "zeta3": zeta(3), "2^(1/3)": cbrt(2),
          "2^(2/3)": cbrt(4), "3^(1/3)": cbrt(3), "sqrt2": sqrt(2), "sqrt3": sqrt(3), "G13": gamma(mpf(1) / 3),
          "G23": gamma(mpf(2) / 3), "pi/sqrt3": pi / sqrt(3), "euler": euler, "catalan": catalan, "sqrt(pi)": sqrt(pi)}
tol = err * 3
print("tolerance", tol)
found = 0
names = list(consts)
for name, val in targets.items():
    # relations a*val + b + c1*k1 (+ c2*k2) = 0 with small integers; coefficient bound chosen so that a chance match is unlikely
    for c1 in names:
        rel = pslq([val, mpf(1), consts[c1]], tol=tol, maxcoeff=60, maxsteps=10 ** 4)
        if rel and rel[0] != 0:
            print(name, "pslq1", c1, rel); found += 1
    for combo in itertools.combinations(names, 2):
        rel = pslq([val, mpf(1)] + [consts[c] for c in combo], tol=tol, maxcoeff=20, maxsteps=10 ** 4)
        if rel and rel[0] != 0:
            print(name, "pslq2", combo, rel); found += 1
    # products: val = r * c1^a with a in {1,-1,1/2,-1/2,1/3,-1/3,2/3,-2/3}, r rational with small denominator
    for c1 in names:
        for a in (1, -1, mpf(1)/2, -mpf(1)/2, mpf(1)/3, -mpf(1)/3, mpf(2)/3, -mpf(2)/3, 2, -2):
            q = val / consts[c1] ** a
            for den in range(1, 61):
                num = q * den
                if abs(num - round(num)) < tol * den:
                    print(name, "= (%d/%d) * %s^%s" % (round(num), den, c1, a)); found += 1; break
print("relations printed:", found)
print("chance level: pairs bound 20 ->", 120 * 2 * 20**3 * float(tol), "; singles bound 60 ->", 16 * 2 * 60**2 * float(tol), "; products ->", 16*10*60*float(tol)*60)
