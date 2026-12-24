# Calibrate on cell A with the dense-grid measured profile of z_shiftprofile (A_full_prof6.txt); my det levels from A_prof6.json.
import json, numpy as np, sys
tag, measfile = sys.argv[1], sys.argv[2]
R = json.load(open(f'{tag}_prof6.json'))
M = np.loadtxt(measfile); hdr = open(measfile).readline().split()[1:]
iV1 = hdr.index('V_1'); iV3 = hdr.index('V_3')
assert len(M) == len(R) and abs(M[0, 0] - R[0]['lo']) < 1e-6
lo = M[:, 0]; hi = M[:, 1]; V1 = M[:, iV1]; s1 = M[:, iV1 + 1]; V3 = M[:, iV3]; s3 = M[:, iV3 + 1]
DV = V1 - V3; sD = np.hypot(s1, s3); Vs = np.array([r['Vsat'] for r in R])
out = {}
for L in (1, 2, 3, 6):
    Dd = np.array([r[f'det{L}_1'] - r[f'det{L}_3'] for r in R]); m = np.abs(Dd) > 0.05
    w = 1 / sD[m] ** 2; f = (w * DV[m] * Dd[m]).sum() / (w * Dd[m] ** 2).sum(); sf = 1 / np.sqrt((w * Dd[m] ** 2).sum())
    sign = (np.sign(DV[m]) == np.sign(Dd[m])).mean()
    print('contrast level %d: bands %d  WLS factor %.3f +- %.3f  sign agreement %.2f (%d/%d)  chi2/n %.2f' % (L, m.sum(), f, sf, sign, (np.sign(DV[m]) == np.sign(Dd[m])).sum(), m.sum(), (w * (DV[m] - f * Dd[m]) ** 2).sum() / m.sum()))
    out[f'f{L}'] = f
for L, fac in ((1, 0.70), (2, 0.70), (3, 0.70), (6, 0.70)):
    for pc, V, s in ((1, V1, s1), (3, V3, s3)):
        d = np.array([r[f'det{L}_{pc}'] for r in R]); pred = fac * d + Vs; res = V - pred
        w = 1 / s ** 2; mres = (w * res).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
        print('level recipe %.2f*det%d+Vsat class %d: mean residual %+.4f +- %.4f (%+.1f s.e.); bands within 2se+25%%: %d/%d' % (fac, L, pc, mres, se, mres / se, (np.abs(res) <= 2 * s + 0.25 * np.abs(pred)).sum(), len(R)))
m = (lo >= 1.25) & (hi <= 2.01)
for pc, V, s in ((1, V1, s1), (3, V3, s3)):
    w = 1 / s[m] ** 2; mv = (w * V[m]).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    print('dip [1.26,2.0] class %d: V %+.4f +- %.4f (%+.1f s.e.); det1 %+.3f det2 %+.3f det6 %+.3f; Vsat %+.4f' % (pc, mv, se, mv / se, *[np.mean([R[i][f'det{L}_{pc}'] for i in np.nonzero(m)[0]]) for L in (1, 2, 6)], Vs[m].mean()))
for a, b in ((0.49, 0.64), (0.62, 0.72), (0.44, 0.51)):
    m = (lo >= a) & (hi <= b); w = 1 / sD[m] ** 2
    print('band [%.2f,%.2f] DV %+.3f +- %.3f; Ddet1 %+.3f Ddet2 %+.3f Ddet3 %+.3f Ddet6 %+.3f; V_1 %+.3f V_3 %+.3f' % (a, b, (w * DV[m]).sum() / w.sum(), 1 / np.sqrt(w.sum()), *[np.mean([R[i][f'det{L}_1'] - R[i][f'det{L}_3'] for i in np.nonzero(m)[0]]) for L in (1, 2, 3, 6)], V1[m].mean(), V3[m].mean()))
