import math
import sys
from lfun import characters, primitive_data
from predict import match_primitive

prims = primitive_data(60)
print("# d phi Var_psi Var_theta (zero-free, LI): real chi: 2S^2-3W (+4S theta); complex chi: 2(S^2-W) each of the pair")
for d in range(3, 61):
    phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
    vp = vt = 0.0
    for row in characters(d):
        if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
            continue
        p = match_primitive(row, d, prims)
        S, W = p['S'], p['W']
        if p['real']:
            vp += 2 * S * S - 3 * W
            vt += 2 * S * S - 3 * W + 4 * S
        else:
            vp += 2 * (S * S - W)
            vt += 2 * (S * S - W)
    print(d, phi, f"{vp / phi ** 2:.6f} {vt / phi ** 2:.6f}")
