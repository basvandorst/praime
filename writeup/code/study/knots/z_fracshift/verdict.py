import json, numpy as np
R = json.load(open('B_prof6.json')); mf = '/home/bas/praime/writeup/code/study/knots/z_shiftprofile/B_full_prof6.txt'
M = np.loadtxt(mf); hdr = open(mf).readline().split()[1:]; iV1 = hdr.index('V_1'); iV3 = hdr.index('V_3')
assert len(M) == len(R) and abs(M[0, 0] - R[0]['lo']) < 1e-6
lo = M[:, 0]; hi = M[:, 1]; V1 = M[:, iV1]; s1 = M[:, iV1 + 1]; V3 = M[:, iV3]; s3 = M[:, iV3 + 1]
DV = V1 - V3; sD = np.hypot(s1, s3); Vs = np.array([r['Vsat'] for r in R])
def pool(V, s, m):
    w = 1 / s[m] ** 2; return (w * V[m]).sum() / w.sum(), 1 / np.sqrt(w.sum())
res = {}
m = (lo >= 1.25) & (hi <= 2.01)
p1, e1 = pool(V1, s1, m); p3, e3 = pool(V3, s3, m)
Vall = np.concatenate([V1[m], V3[m]]); sall = np.concatenate([s1[m], s3[m]]); w = 1 / sall ** 2; pa = (w * Vall).sum() / w.sum(); ea = 1 / np.sqrt(w.sum())
print('R1 dip [1.26,2.0]: V_1 %+.4f +- %.4f (%+.1f s.e.), V_3 %+.4f +- %.4f (%+.1f), pooled %+.4f +- %.4f vs 3*Vsat %+.4f: %.1f s.e. below' % (p1, e1, p1 / e1, p3, e3, p3 / e3, pa, ea, 3 * Vs[m].mean(), (3 * Vs[m].mean() - pa) / ea))
res['R1'] = (p1 < 0 and p3 < 0 and p1 <= -0.05 and -p1 / e1 >= 2 and (3 * Vs[m].mean() - pa) / ea >= 2)
print('R1', 'PASS' if res['R1'] else 'FAIL')
ok2 = True
for L, thr in ((1, 5), (6, 20)):
    for pc, V, s in ((1, V1, s1), (3, V3, s3)):
        d = np.array([r[f'det{L}_{pc}'] for r in R]); pred = 0.70 * d + Vs; r_ = V - pred; w = 1 / s ** 2; mr = (w * r_).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
        print('R2 recipe det%d class %d: mean residual %+.4f +- %.4f (%+.1f s.e.); within 2se+25%%: %d/%d' % (L, pc, mr, se, mr / se, (np.abs(r_) <= 2 * s + 0.25 * np.abs(pred)).sum(), len(R)))
        ok2 &= (mr < 0 and -mr / se >= thr)
res['R2'] = ok2; print('R2', 'PASS' if ok2 else 'FAIL')
fs = {}; sg = {}
for L in (1, 2, 3, 6):
    Dd = np.array([r[f'det{L}_1'] - r[f'det{L}_3'] for r in R]); mm = np.abs(Dd) > 0.05; w = 1 / sD[mm] ** 2
    fs[L] = (w * DV[mm] * Dd[mm]).sum() / (w * Dd[mm] ** 2).sum(); sg[L] = (np.sign(DV[mm]) == np.sign(Dd[mm])).mean()
    print('R3 level %d: bands %d factor %.3f +- %.3f sign agreement %.2f' % (L, mm.sum(), fs[L], 1 / np.sqrt((w * Dd[mm] ** 2).sum()), sg[L]))
res['R3'] = (0.15 <= fs[1] <= 0.55 and sg[1] >= 0.6 and fs[6] < fs[1] / 2 and sg[6] <= 0.70); print('R3', 'PASS' if res['R3'] else 'FAIL')
mc = (lo >= 1.40) & (hi <= 1.60); mn = ((lo >= 1.25) & (hi <= 1.42)) | ((lo >= 1.58) & (hi <= 1.79))
ok4 = True
for pc, V, s in ((1, V1, s1), (3, V3, s3)):
    c, ec = pool(V, s, mc); n, en = pool(V, s, mn); ex = c - n; ee = np.hypot(ec, en)
    print('R4 class %d: V[1.41,1.59] %+.4f +- %.4f, neighbours %+.4f +- %.4f, excess %+.4f +- %.4f (%+.1f s.e.)' % (pc, c, ec, n, en, ex, ee, ex / ee))
    ok4 &= (ex / ee <= 2)
res['R4'] = ok4; print('R4', 'PASS' if ok4 else 'FAIL')
mb = (lo >= 0.49) & (hi <= 0.64); d, e = pool(DV, sD, mb); print('[0.5,0.63] DV %+.3f +- %.3f (not registered)' % (d, e))
print('TOTAL', sum(res.values()), '/ 4')
print('\nper-band B: lo hi | V_1 se V_3 se | det1_1 det6_1 det1_3 det6_3 Vsat')
for i, r in enumerate(R):
    print('%.3f %.3f | %+.3f %.3f %+.3f %.3f | %+.3f %+.3f %+.3f %+.3f %+.4f' % (lo[i], hi[i], V1[i], s1[i], V3[i], s3[i], r['det1_1'], r['det6_1'], r['det1_3'], r['det6_3'], Vs[i]))
