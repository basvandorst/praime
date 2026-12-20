import json
import math
import sys

K = int(sys.argv[2]) if len(sys.argv) > 2 else 500
rows = json.load(open(sys.argv[1]))[:K + 1]
pred = {}
block = None
for line in open('pred.txt'):
    if line.startswith('# window'):
        block = line.split('..')[1].split(':')[0]
        continue
    if line.startswith('#'):
        continue
    v = line.split()
    pred.setdefault(block, {})[int(v[0])] = dict(phi=int(v[1]), nR=int(v[2]), D_psi=float(v[3]), D_th=float(v[4]), P_pi=float(v[5]),
                                               sig=float(v[6]), sys=float(v[7]), D_naive=float(v[10]))
P = pred['1e11' if K == 500 else '1e10'] if K in (400, 500) else None
known = {10 ** 6: 78498, 10 ** 7: 664579, 10 ** 8: 5761455, 10 ** 9: 50847534, 10 ** 10: 455052511, 10 ** 11: 4118054813, 10 ** 12: 37607912018}
for r in rows:
    if r['x'] in known:
        print('G0', r['x'], r['pi'], known[r['x']], 'OK' if r['pi'] == known[r['x']] else 'FAIL')
M = {key: {d: sum(r[key][str(d)] for r in rows) / len(rows) for d in range(3, 61)} for key in ('E_pi', 'E_th', 'E_psi')}
n1 = n2 = n3 = 0
print('d phi M_psi D_psi z_psi M_th D_th z_th M_pi P_pi z_pi tol_pi pass123')
ratios, rel = [], []
ssq_a = ssq_n = 0.0
for d in range(3, 61):
    p = P[d]
    a = abs(M['E_psi'][d] - p['D_psi']) <= 3 * p['sig']
    b = abs(M['E_th'][d] - p['D_th']) <= 3 * p['sig']
    c = abs(M['E_pi'][d] - p['P_pi']) <= 3 * p['sig'] + p['sys']
    n1 += a; n2 += b; n3 += c
    ratios.append(M['E_pi'][d] / p['P_pi'])
    rel.append((p['sig'] + p['sys']) / p['P_pi'])
    ssq_a += (M['E_psi'][d] - p['D_psi']) ** 2
    ssq_n += (M['E_psi'][d] - p['D_naive']) ** 2
    print(d, p['phi'], f"{M['E_psi'][d]:.4f} {p['D_psi']:.4f} {(M['E_psi'][d]-p['D_psi'])/p['sig']:+.2f} {M['E_th'][d]:.4f} {p['D_th']:.4f} {(M['E_th'][d]-p['D_th'])/p['sig']:+.2f} {M['E_pi'][d]:.4f} {p['P_pi']:.4f} {(M['E_pi'][d]-p['P_pi'])/p['sig']:+.2f} {3*p['sig']+p['sys']:.4f}", int(a), int(b), int(c))
print('R1 psi pass', n1, '/58 ->', 'PASS' if n1 >= 55 else 'FAIL')
print('R2 theta pass', n2, '/58 ->', 'PASS' if n2 >= 55 else 'FAIL')
print('R3 pi pass', n3, '/58 ->', 'PASS' if n3 >= 55 else 'FAIL')
A = sum(ratios) / len(ratios)
tau = 3 * math.sqrt(sum(t * t for t in rel) / len(rel))
print(f'R4 A = {A:.5f}, tau = {tau:.5f} ->', 'PASS' if abs(A - 1) <= tau else 'FAIL')
r10 = [r for r in rows if r['x'] == 10 ** 10]
if r10:
    r = r10[0]
    worst = 0
    for d in range(3, 61):
        phi = P[d]['phi']
        pid = r['pi'] - sum(1 for q in range(2, d + 1) if d % q == 0 and all(q % s for s in range(2, q)))
        V = r['E_pi'][str(d)] * r['x'] / math.log(r['x']) ** 2
        worst = max(worst, V / (pid * (1 - 1 / phi)))
    print(f'R5 max V/(pi_d(1-1/phi)) at 1e10 = {worst:.5f} ->', 'PASS' if worst < 0.25 else 'FAIL')
print(f'R6 ssq zero-diag {ssq_a:.5f} vs naive/4 {ssq_n/4:.5f} ->', 'PASS' if ssq_a < ssq_n / 4 else 'FAIL')
