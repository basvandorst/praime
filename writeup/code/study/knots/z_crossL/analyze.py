import json, numpy as np
d = json.load(open('crossL_rows.json')); rows = d['rows']; TAUS = d['TAUS']; rng = np.random.default_rng(1); B = 400
res = {}
def stats(R, key, boot=True):
    Z1 = np.array([r['Z1_' + key] for r in R]); Z2 = np.array([r['Z2_' + key] for r in R]); C1 = np.array([r['C1_' + key] for r in R]); C2 = np.array([r['C2_' + key] for r in R])
    Pa = np.array([r['Pall_' + key] for r in R]); P13 = np.array([r['P13_' + key] for r in R])
    A1 = -Z1 - C1; A2 = -Z2 - C2
    def f(idx): return np.array([(A1[idx] * A2[idx] - P13[idx]).mean() / Pa[idx].mean(), (A1[idx] ** 2 - Pa[idx]).mean() / Pa[idx].mean(), (A2[idx] ** 2 - Pa[idx]).mean() / Pa[idx].mean(), (A1[idx] * A2[idx] - P13[idx] - (A1[idx].mean() * A2[idx].mean())).mean() / Pa[idx].mean()])
    n = len(R); v = np.array([f(np.arange(n))] + [f(rng.integers(0, n, n)) for _ in range(B)])
    return v
print('tau | class | X cross (s.e.) | O1 own k (s.e.) | O2 own 4k (s.e.) | X minus mean product | [exact prime check rms(A1x-A1z), rms(A2x-A2z)]')
for tau in TAUS:
    key = '%g' % tau; out = {}
    for c in (1, 3):
        R = [r for r in rows if r['cls'] == c]; v = stats(R, key); out[c] = v
        chk = ''
        if 'A1x_' + key in R[0]:
            A1x = np.array([r['A1x_' + key] for r in R]); A2x = np.array([r['A2x_' + key] for r in R])
            A1z = np.array([-r['Z1_' + key] - r['C1_' + key] for r in R]); A2z = np.array([-r['Z2_' + key] - r['C2_' + key] for r in R])
            chk = ' [%.3f, %.3f of rms %.1f]' % (np.sqrt(((A1x - A1z) ** 2).mean()), np.sqrt(((A2x - A2z) ** 2).mean()), np.sqrt((A1x ** 2).mean()))
        print('%4.2f | %d | %+.3f (%.3f) | %+.3f (%.3f) | %+.3f (%.3f) | %+.3f (%.3f)%s' % ((tau, c) + tuple(x for j in range(4) for x in (v[0, j], v[1:, j].std())) + (chk,)))
    Dv = out[1] - out[3]
    print('      diff 1-3: X %+.3f (%.3f)' % (Dv[0, 0], Dv[1:, 0].std()))
    res[key] = dict(X1=[out[1][0, 0], out[1][1:, 0].std()], X3=[out[3][0, 0], out[3][1:, 0].std()], DX=[Dv[0, 0], Dv[1:, 0].std()], O1_1=[out[1][0, 1], out[1][1:, 1].std()], O2_1=[out[1][0, 2], out[1][1:, 2].std()], O1_3=[out[3][0, 1], out[3][1:, 1].std()], O2_3=[out[3][0, 2], out[3][1:, 2].std()])
# prime-class pair terms at tau = 1 (exact prime side) and the identity check
for c in (1, 3):
    R = [r for r in rows if r['cls'] == c]; key = '1'
    S1 = np.array([r['S1x_' + key] for r in R]); S3 = np.array([r['S3x_' + key] for r in R]); P1 = np.array([r['P1_' + key] for r in R]); P3 = np.array([r['P3_' + key] for r in R])
    V1 = ((S1 ** 2 - P1) / P1); V3 = ((S3 ** 2 - P3) / P3); cross = ((S1 ** 2 - P1) - (S3 ** 2 - P3)) / (2 * P1)
    A1 = S1 + S3; A2 = S1 - S3; cross2 = 2 * (A1 * A2 - (P1 - P3)) / (4 * P1)
    print('tau=1 class %d: pair term of primes 1 mod 4: %+.3f (%.3f); of primes 3 mod 4: %+.3f (%.3f); 9zz cross-L = %+.3f, identity check max|diff| %.2e' % (c, V1.mean(), V1.std() / np.sqrt(len(R)), V3.mean(), V3.std() / np.sqrt(len(R)), cross.mean(), np.abs(cross - cross2).max()))
    res['V13_cls%d' % c] = [V1.mean(), V1.std() / np.sqrt(len(R)), V3.mean(), V3.std() / np.sqrt(len(R))]
# clauses
X1 = {t: res['%g' % t]['X1'] for t in TAUS}; X3 = {t: res['%g' % t]['X3'] for t in TAUS}; DX = {t: res['%g' % t]['DX'] for t in TAUS}
A = (X1[1.0][0] / X1[1.0][1] >= 1.5) and (X3[1.0][0] <= 1.5 * X3[1.0][1])
tmax = max(TAUS, key=lambda t: abs(DX[t][0])); Bc = 0.8 <= tmax <= 1.3
Cc = all(abs(res['1']['O1_%d' % c][0] - res['1']['O2_%d' % c][0]) < 2 * np.hypot(res['1']['O1_%d' % c][1], res['1']['O2_%d' % c][1]) for c in (1, 3))
Dc = abs(DX[0.5][0]) < abs(DX[1.0][0]) / 3
ref = DX[1.0][0] / DX[1.0][1] < 2
print('CLAUSES: A %s | B %s (max |diff| at tau %g) | C %s | D %s | refutation triggered: %s' % (A, Bc, tmax, Cc, Dc, ref))
res['clauses'] = dict(A=bool(A), B=bool(Bc), tmax=tmax, C=bool(Cc), D=bool(Dc), refuted=bool(ref))
json.dump(res, open('analyze.json', 'w'), indent=1)
