import json
import math
from itertools import combinations

cs = json.load(open('/home/bas/tien-experimenten/nacht/x28_Ktheory/charsums.json'))
MEASURED = {2: 0.160, 6: 0.41, 30: 0.76, 210: 1.26, 2310: 1.8247}
CHAIN = [3, 5, 7, 11]

for m in range(5):
    odd = CHAIN[:m]
    q0 = 2 * math.prod(odd)
    phi = math.prod(p - 1 for p in odd)
    pref = 0.5 * (q0 / phi ** 2) ** 2
    k_full = k_naive = 0.0
    parts = []
    for r in range(m + 1):
        for sub in combinations(odd, r):
            w = 1.0
            for p in odd:
                w *= (p - 1) / p if p in sub else ((p - 1) ** 2 + (p - 1) * (p - 2) ** 2) / p
            key = 'x'.join(map(str, sub)) or '1'
            k_full += pref * w * cs[key]['SI_sum']
            k_naive += pref * w * cs[key]['S2_sum']
            parts.append((key, pref * w * cs[key]['SI_sum']))
    print(f"Q0 {q0:5d}  K_th {k_full:.4f}  (I=2 approx {k_naive:.4f})  measured {MEASURED[q0]}  ratio meas/th {MEASURED[q0]/k_full:.3f}")
    if q0 == 2310:
        for key, v in parts:
            print('   ', key, round(v, 4))
