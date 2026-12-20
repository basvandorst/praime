import json
from c4_model import predictions, low_moduli

rows = json.load(open('out/k600.json'))
low = set(low_moduli())
tot = {True: [0.0, 0.0], False: [0.0, 0.0]}
wins = 0
for d in range(3, 61):
    co, rs, zp, _ = predictions(d)
    meas = [sum(r['dev'][str(d)][i] for r in rows) / len(rows) for i in range(len(co))]
    e_rs = sum((m - a) ** 2 for m, a in zip(meas, rs))
    e_z = sum((m - a) ** 2 for m, a in zip(meas, zp))
    tot[d in low][0] += e_rs
    tot[d in low][1] += e_z
    if d in low:
        wins += e_z < e_rs
        print(f'd={d}: err RS {e_rs:.4f}  err C4 {e_z:.4f}  |b| max meas {max(abs(m) for m in meas):.3f}')
print(f'C4a low moduli: RS {tot[True][0]:.4f}  C4 {tot[True][1]:.4f}', 'PASS' if tot[True][1] < tot[True][0] / 4 else 'FAIL')
print(f'C4b wins {wins}/14', 'PASS' if wins >= 12 else 'FAIL')
print(f'C4c other moduli: RS {tot[False][0]:.4f}  C4 {tot[False][1]:.4f}', 'PASS' if tot[False][1] <= 1.1 * tot[False][0] else 'FAIL')
