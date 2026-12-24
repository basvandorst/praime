# What is the exact odd-character dual expansion with a small prime p0 in the conductor?  Mixed-type triples D' = p0 p p' (D' = 3 mod 4), class split
# (c1 - c3)/2 of sqrt(D') E_k[(D'/k)] = -K_odd^{exact}(J').  Hypotheses for the p0 correction of the odd kernel, each evaluated from the dual side:
#   H0: no correction            K_odd(J)
#   H1: K_odd(J) - K_odd(J/p0)   (current rule; fails at J <= 1)
#   H2: K_odd(J) - (1/p0) K_odd(J/p0)       [weight 1/p0 of the removed dual squares j = p0 j']
#   H3: K_odd(J) - (1/sqrt p0) K_odd(J/p0)
#   measured (triple_smallJ.log): p0 = 3: 0.202, 0.244, 0.362, 0.312 at J = 0.5, 0.7, 1.0, 1.3; p0 = 5: 0.099, 0.219, 0.455, 0.441.  Pair K_odd: 0.134, 0.225, 0.504, 0.499.
# Also large J from triple_test2: p0 = 3: J = 2: (0.228-1.748)/2 -> exact odd = -(m1 - m3)/2 = -(0.200 - 1.772)/2 = 0.786; J = 3: -(2.433 - 0.353)/2 = -1.040; J = 5: -(1.457 + 1.750)/2 = -1.604; J = 8: -(-1.635 - 0.643)/2 = +1.139
import math, numpy as np; from kern_m import build; from kern_p0 import build_p0
K = build(4)
meas = {3: {0.5: 0.202, 0.7: 0.244, 1.0: 0.362, 1.3: 0.312, 2.0: 0.786, 3.0: -1.040, 5.0: -1.604, 8.0: 1.139}, 5: {0.5: 0.099, 0.7: 0.219, 1.0: 0.455, 1.3: 0.441}}
for p0 in (3, 5):
    Kp = build_p0(4, p0)   # Möbius restricted, rule H1 inside Ko
    Kn = build_p0(4, p0, restrict_a=False)
    print('p0 = %d' % p0)
    for J, m in meas[p0].items():
        ko = K['Ko'](J)[0]; kop = K['Ko'](J / p0)[0]
        print('   J = %.1f: exact %+.3f | H0 %+.3f | H1 (Möbius restricted) %+.3f | H1 (unrestricted a) %+.3f | H2 %+.3f | H3 %+.3f' % (J, m, ko, Kp['Ko'](J)[0], Kn['Ko'](J)[0], ko - kop / p0, ko - kop / math.sqrt(p0)), flush=True)
