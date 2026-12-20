import json
import math
import sys

rows = json.load(open(sys.argv[1]))[:501]
pv = {}
for line in open('pred2.txt'):
    if line.startswith('#'):
        continue
    v = line.split()
    pv[int(v[0])] = (float(v[2]), float(v[3]))
sd = {}
for line in open('sim500.txt'):
    v = line.split()
    sd[int(v[0])] = (float(v[8]), float(v[12]))
n1 = n2 = 0
rat_p = {}
print('d ratio_psi s_psi ratio_th s_th')
for d in range(3, 61):
    out = []
    for i, key in enumerate(('E_psi', 'E_th')):
        ser = [r[key][str(d)] for r in rows]
        m = sum(ser) / len(ser)
        var = sum((s - m) ** 2 for s in ser) / len(ser)
        out.append(var / pv[d][i])
    a = abs(out[0] - 1) <= 3 * sd[d][0]
    b = abs(out[1] - 1) <= 3 * sd[d][1]
    n1 += a; n2 += b
    rat_p[d] = out[0]
    print(d, f"{out[0]:.3f} {sd[d][0]:.3f} {out[1]:.3f} {sd[d][1]:.3f}", int(a), int(b))
print('V1 psi', n1, '/58', 'PASS' if n1 >= 55 else 'FAIL')
print('V2 theta', n2, '/58', 'PASS' if n2 >= 55 else 'FAIL')
ps = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59]
mr = sum(rat_p[p] for p in ps) / 16
tol = 3 * math.sqrt(sum(sd[p][0] ** 2 for p in ps) / 16) / 4
print(f'V3 mean ratio over odd primes {mr:.4f} tol {tol:.4f}', 'PASS' if abs(mr - 1) <= tol else 'FAIL')
