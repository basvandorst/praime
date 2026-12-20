import json
import math
import sys
from predict4 import H0

rows = json.load(open(sys.argv[1]))
K = len(rows) - 1
LAGS = [1, 2, 4, 8, 16, 30, 60, 100, 150]
pred = {}
for line in open('pred4.txt'):
    if line.startswith('#'):
        continue
    v = line.split()
    pred[int(v[0])] = [float(t) for t in v[1:]]
sd = {}
for line in open('sim2_600.txt'):
    v = line.split()
    sd[int(v[0])] = [float(v[2 + 2 * i]) for i in range(len(LAGS))]
nopr = {}
if len(sys.argv) > 2:
    for line in open(sys.argv[2]):
        if line.startswith('#'):
            continue
        v = line.split()
        nopr[int(v[0])] = [float(t) for t in v[1:]]
cells = ok = okb = 0
meas = {}
for d in range(3, 61):
    devs = [r['devpsi'][str(d)] for r in rows]
    meas[d] = {}
    for li, m in enumerate(LAGS):
        acc = 0.0
        for k in range(K + 1 - m):
            a, b = devs[k + m], devs[k]
            acc += sum((u - v) ** 2 for u, v in zip(a, b))
        sf = acc / (K + 1 - m)
        meas[d][m] = sf
        r = sf / pred[d][m]
        cells += 1
        ok += abs(r - 1) <= 3 * sd[d][li]
        okb += abs(r - 1) <= 0.05
    print(d, ' '.join(f"{meas[d][m] / pred[d][m]:.3f}" for m in LAGS))
print(f'S1 {ok}/{cells} = {ok / cells:.3f}', 'PASS' if ok >= 0.95 * cells else 'FAIL')
print(f'S1b {okb}/{cells} = {okb / cells:.3f}', 'PASS' if okb >= 0.95 * cells else 'FAIL')
xs = [r['x'] for r in rows]
meanL = sum(math.log(x) for x in xs) / len(xs)
worst = 0
for d in range(3, 61):
    phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
    worst = max(worst, meas[d][1] / (H0 * meanL * (1 - 1 / phi)))
print(f'S2 max SF(m=1)/Cramer = {worst:.4f}', 'PASS' if worst < 0.5 else 'FAIL')
if nopr:
    for m in (60, 100, 150):
        e1 = sum((meas[d][m] - pred[d][m]) ** 2 for d in range(3, 61))
        e2 = sum((meas[d][m] - nopr[d][m]) ** 2 for d in range(3, 61))
        print(f'S3 m={m}: full {e1:.6f} no-prime {e2:.6f}', 'PASS' if e1 < e2 / 4 else 'FAIL')
