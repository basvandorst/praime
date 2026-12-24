import numpy as np, math
boots = np.load('B2_prof_boots.npy'); edges = np.load('B2_prof_edges.npy')
rows = np.loadtxt('B2_prof_profile.txt'); rc = rows[:, 0]; base = rows[:, [1, 3]]
def band(lo, hi, col):
    m = (rc >= lo) & (rc <= hi)
    return base[m, col].mean(), boots[:, m, col].mean(1)
def report(name, lo1, hi1, lo2, hi2, col, thr, sign=+1):
    a, ab = band(lo1, hi1, col); b, bb = band(lo2, hi2, col)
    d = a - b; se = (ab - bb).std()
    ok = (sign * d >= thr) if sign else (abs(d) < thr + 2 * se)
    print('%s: V%d[%.2f,%.2f]=%+.3f  V%d[%.2f,%.2f]=%+.3f  diff=%+.3f +- %.3f  thr %s  -> %s' % (name, 1 if col == 0 else 3, lo1, hi1, a, 1 if col == 0 else 3, lo2, hi2, b, d, se, thr, 'PASS' if ok else 'FAIL'))
report('C1 b=5 V1 window vs gap', 4.6, 5.45, 4.0, 4.5, 0, 0.06)
report('C2a b=3 V3 window vs gap', 2.75, 3.25, 3.4, 3.6, 1, 0.05)
a, ab = band(2.75, 3.25, 1); b, bb = band(2.75, 3.25, 0); print('C2b V3-V1 on [2.75,3.25] = %+.3f +- %.3f thr 0.08 -> %s' % (a - b, (ab - bb).std(), 'PASS' if a - b >= 0.08 else 'FAIL'))
report('C3a b=7 V3 window vs gap', 6.45, 7.6, 5.6, 6.3, 1, 0.04)
report('C3b b=7 V1 no feature', 6.45, 7.6, 5.6, 6.3, 0, 0.04, sign=0)
report('C4 b=9 V1 window vs gap', 8.3, 9.8, 7.75, 8.1, 0, 0.03)
report('C5 H1 factor-4 window vs b=5 window (V1)', 3.65, 4.38, 4.6, 5.45, 0, 0.05, sign=-1)
# edge sharpness: bins just inside / outside the predicted edges
for lab, lo, hi, col in (('b=3 V3 inside upper edge', 3.25, 3.33, 1), ('b=3 V3 outside upper edge', 3.36, 3.5, 1), ('b=5 V1 inside upper edge', 5.35, 5.48, 0), ('b=5 V1 outside upper edge', 5.5, 5.8, 0), ('b=5 V1 first bins after lower edge 4.56', 4.6, 4.8, 0), ('b=5 V1 bins 4.8-5.0', 4.8, 5.0, 0)):
    a, ab = band(lo, hi, col); print('%s: %+.3f +- %.3f' % (lab, a, ab.std()))
