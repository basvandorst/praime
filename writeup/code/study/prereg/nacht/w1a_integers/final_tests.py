import json
import math
import sys
from gam import gamma_cdf_mean1, norm_cdf

rows = json.load(open(sys.argv[1]))
assert len(rows) == 601
D = {}
Dt = {}
for line in open('pred.txt'):
    if line.startswith('#'):
        continue
    v = line.split()
    D[int(v[0])] = float(v[3])
    Dt[int(v[0])] = float(v[4])
V = {}
for line in open('pred2.txt'):
    if line.startswith('#'):
        continue
    v = line.split()
    V[int(v[0])] = float(v[2])
phi = {d: sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1) for d in range(3, 61)}

print('== X (correlations between moduli, k = 0..600)')
ser = {d: [r['E_psi'][str(d)] for r in rows] for d in range(3, 61)}
mu = {d: sum(s) / len(s) for d, s in ser.items()}
sdv = {d: math.sqrt(sum((x - mu[d]) ** 2 for x in s) / len(s)) for d, s in ser.items()}
c0, c1 = [], []
for d1 in range(3, 61):
    for d2 in range(d1 + 1, 61):
        if d1 % 2 == 1 and d2 == 2 * d1:
            continue
        cov = sum((a - mu[d1]) * (b - mu[d2]) for a, b in zip(ser[d1], ser[d2])) / len(rows)
        rho = cov / (sdv[d1] * sdv[d2])
        g = math.gcd(d1, d2)
        if g <= 2:
            c0.append(rho)
        else:
            pc = phi[g] ** 2 * V[g] / (phi[d1] * phi[d2]) / math.sqrt(V[d1] * V[d2])
            c1.append((pc, rho))
m0 = sum(c0) / len(c0)
print(f'X1 pairs {len(c0)}, mean corr {m0:+.4f}, rms {math.sqrt(sum(c * c for c in c0) / len(c0)):.4f}', 'PASS' if abs(m0) <= 0.06 else 'FAIL')
mad = sum(abs(p - r) for p, r in c1) / len(c1)
sx = sum(p for p, _ in c1); sy = sum(r for _, r in c1); n = len(c1)
sxx = sum(p * p for p, _ in c1); sxy = sum(p * r for p, r in c1)
slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
print(f'X2 pairs {n}, mean |sample - pred| {mad:.4f}, slope {slope:.4f}, intercept {(sy - slope * sx) / n:+.4f}', 'PASS' if mad <= 0.12 and 0.8 <= slope <= 1.2 else 'FAIL')

print('== C1 (Gamma law, held out k = 301..600)')
test = rows[301:]
pool = {'g': [], 'n': []}
for d in range(3, 61):
    a = D[d] ** 2 / V[d]
    sd = math.sqrt(V[d]) / D[d]
    for r in test:
        y = r['E_psi'][str(d)] / D[d]
        pool['g'].append(gamma_cdf_mean1(a, y))
        pool['n'].append(norm_cdf((y - 1) / sd))
levels = (0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
dev = {}
okall = True
for k, u in pool.items():
    fr = [sum(1 for x in u if x < p) / len(u) for p in levels]
    dev[k] = sum(abs(f - p) for f, p in zip(fr, levels))
    print(k, ' '.join(f'{f:.3f}' for f in fr), f'sum|dev| {dev[k]:.3f}')
    if k == 'g':
        for f, p in zip(fr, levels):
            if abs(f - p) > 2 * math.sqrt(p * (1 - p) / 240) + 0.01:
                okall = False
print('C1a', 'PASS' if okall else 'FAIL', '; C1b', 'PASS' if dev['g'] < dev['n'] else 'FAIL')
for lo, hi, name in ((301, 500, '1e9..1e11'), (500, 600, '1e11..1e12')):
    u = []
    for d in range(3, 61):
        a = D[d] ** 2 / V[d]
        u += [gamma_cdf_mean1(a, r['E_psi'][str(d)] / D[d]) for r in rows[lo:hi + 1]]
    print('  C1 sub-window', name, ' '.join(f'{sum(1 for x in u if x < p) / len(u):.3f}' for p in levels))

print('== C2 (higher li terms, held out k = 500..600)')
P = {}
blk = None
for line in open('pred_c2.txt'):
    if line.startswith('#'):
        blk = line.split('k = ')[1].split(',')[0]
        continue
    v = line.split()
    P.setdefault(blk, {})[int(v[0])] = [float(t) for t in v[1:]]
w = rows[500:]
e1 = e2 = 0.0
for d in range(3, 61):
    mp = sum(r['E_pi'][str(d)] for r in w) / len(w)
    mt = sum(r['E_th'][str(d)] for r in w) / len(w)
    dm = mp - mt
    d1 = P['500..600'][d][0] - Dt[d]
    d2 = P['500..600'][d][1] - Dt[d]
    e1 += (dm - d1) ** 2
    e2 += (dm - d2) ** 2
    if d in (3, 4, 19, 31, 43, 47, 53, 59):
        print(f'  d={d}: Delta {dm:.4f}  Delta1 {d1:.4f}  Delta2 {d2:.4f}')
print(f'C2a ssq Delta2 {e2:.6f} vs ssq Delta1/4 {e1 / 4:.6f}', 'PASS' if e2 < e1 / 4 else 'FAIL')
print(f'C2b rms {math.sqrt(e2 / 58):.4f}', 'PASS' if math.sqrt(e2 / 58) <= 0.02 else 'FAIL')
