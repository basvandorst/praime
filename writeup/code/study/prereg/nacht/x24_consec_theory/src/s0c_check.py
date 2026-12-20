import json, cmath, sys
from math import log, pi, gcd
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x20_consecutive/src')
import los
C = json.load(open('/home/bas/tien-experimenten/nacht/x21_consec2/data/los_constants.json'))
rho = json.load(open('out/rho.json'))
def chars_prime(p, g):
    lg = {}; x = 1
    for k in range(p - 1): lg[x] = k; x = x * g % p
    return [[0j] + [cmath.exp(2j * pi * j * lg[a] / (p - 1)) for a in range(1, p)] for j in range(p - 1)]
for q, g in ((5, 2), (7, 3)):
    ch = chars_prime(q, g)
    for v in range(1, q):
        acc = 0j
        for chi in ch[1:]:
            acc += chi[v].conjugate() * los.L0(chi, q) * los.L1(chi, q) * los.A(q, chi, q)
        mine = -(q - 1) / (2 * q) * log(q) / (q - 1) * 0 - los.B(q, v) + (acc / (q - 1)).real
        mine += -(q - 1) / (2 * q) * los.von_mangoldt(q) / (q - 1)
        stored = C[str(q)]['S0c'][str(v)]
        num = stored + rho[str(q)][str(v)][-1] / 4000
        print(q, v, f"mine {mine:+.5f} stored {stored:+.5f} numeric(H=4000) {num:+.5f}")
    print("generic characters() for q:", [[round(abs(z), 3) for z in c[:q]] for c in los.characters(q)][:2])
