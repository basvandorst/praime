import sys, json
from math import log, exp, gcd
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x20_consecutive/src')
from pairmodel import s0_array
C = json.load(open('/home/bas/tien-experimenten/nacht/x21_consec2/data/los_constants.json'))
out = {}
for q in (3, 4, 5, 7, 8):
    f = sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)
    Hs = [250, 500, 1000, 2000, 4000]
    s = s0_array(q, None, 36 * Hs[-1])
    out[q] = {}
    for w in range(q):
        K = C[str(q)]['S0c'][str(w)]
        vals = []
        for H in Hs:
            S = sum(s[t] * exp(-t / H) for t in range(w if w else q, 36 * int(H), q))
            asym = -(f / (2 * q)) * log(H) * (w == 0) + K
            vals.append(H * (S - asym))
        out[q][w] = vals
        print(q, w, ' '.join(f"{v:+.4f}" for v in vals))
json.dump(out, open('out/rho.json', 'w'))
