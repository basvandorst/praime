# Candidate for the class split of SAME-TYPE objects (D = 1 mod 4): odd character chi_{-4} chi_D of conductor 4D, dual squares j odd:
#   K_odd4(J) = K_odd(2J) - K_odd(J)   (the "coprime to 2" subtraction at the conductor-4D scale).  E[(D/k) | c] = -(K_same + s_c K_odd4)/sqrt(D).
# Measured split (c1 - c3)/2 of sqrt(D) E  (same_split.log) = -K_odd4:  pairs 1x1: -0.443, -0.578, +1.494, +0.901, -0.462 at J = 0.7, 1, 1.5, 2, 3; pairs 3x3: -0.440, -0.551, +1.508, +0.989, -0.566.
# For triples with p0: K_odd4^(p0)(J) = Ko^(p0)(2J) - Ko^(p0)(J): triples 3x(1x3): -0.211, -0.424, +1.704, +1.137, +0.043; triples 5x(1x1): -0.374, -0.447, +1.578, +1.133, -0.309.
import math, numpy as np; from kern_m import build; from kern_p0 import build_p0
K = build(4); K3 = build_p0(4, 3); K5 = build_p0(4, 5)
meas = {'pairs': [-0.443, -0.578, 1.494, 0.901, -0.462], 'p0=3': [-0.211, -0.424, 1.704, 1.137, 0.043], 'p0=5': [-0.374, -0.447, 1.578, 1.133, -0.309]}
for name, KK in (('pairs', K), ('p0=3', K3), ('p0=5', K5)):
    row = []
    for J, m in zip((0.7, 1.0, 1.5, 2.0, 3.0), meas[name]):
        k4 = KK['Ko'](2 * J)[0] - KK['Ko'](J)[0]; row.append('J=%.1f: -K_odd4 %+.3f (meas %+.3f)' % (J, -k4, m))
    print('%-6s: ' % name + ' | '.join(row))
