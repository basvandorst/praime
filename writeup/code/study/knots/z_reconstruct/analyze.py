import numpy as np, json, math
from lib7z import v_even, v_odd
rows = json.load(open('main_range.json'))
N = np.array([r[0] for r in rows]); m4 = np.array([r[1] for r in rows]); h1 = np.array([r[2] for r in rows]); T = np.array([r[3] for r in rows]); isp = np.array([r[4] for r in rows])
Q = N**0.25; ce, co = 0.70711, 0.16881
def auc(a, b):
    from itertools import product
    a = np.sort(a); b = np.sort(b); return (np.searchsorted(a, b, 'right').sum() + 0*len(a)) / (len(a)*len(b))  # P(b > a) approx (ties ignored)
print('total odd squarefree N:', len(N))
# (A)
big = h1 > 1.58*Q; mid = (h1 > 1.50*Q) & ~big
print('(A) h1 > 1.58Q: n=%d max|T|=%.2e ; 1.50Q<h1<=1.58Q: n=%d max|T|=%.2e' % (big.sum(), np.abs(T[big]).max(), mid.sum(), np.abs(T[mid]).max() if mid.any() else 0))
# (B1)
small = h1 <= Q/1.5
print('(B1) h1 <= Q/1.5: n=%d frac |T|>0.01 = %.4f' % (small.sum(), (np.abs(T[small]) > 0.01).mean()))
# (B2),(B3)
print('(B2/B3) h1 | n | mean | std | RMS | predicted sqrt(c sqrtN/h1^2) even/odd | ratio')
for h in [3, 5, 7, 11, 13, 17, 19, 23]:
    s = h1 == h
    for c, lab, mm in [(ce, 'N=1(4)', 1), (co, 'N=3(4)', 3)]:
        ss = s & (m4 == mm)
        if ss.sum() == 0: continue
        pred = math.sqrt(c*math.sqrt(310000)/h**2); rms = math.sqrt(np.mean(T[ss]**2))
        print('  %2d %s n=%4d mean=%+.3f std=%.3f RMS=%.3f pred=%.3f ratio=%.2f' % (h, lab, ss.sum(), T[ss].mean(), T[ss].std(), rms, pred, rms/pred))
# Bayes classifier of h1 from T among {3,5,7,11,13}: histogram-based
cls = [3, 5, 7, 11, 13]; sel = np.isin(h1, cls)
edges = np.quantile(T[sel], np.linspace(0, 1, 41)); edges[0] -= 1; edges[-1] += 1
H = np.array([np.histogram(T[h1 == c], edges)[0] for c in cls]); correct = H.max(axis=0).sum(); tot = H.sum()
print('(B2) Bayes accuracy of h1 from T (40 quantile bins): %.3f (chance %.3f)' % (correct/tot, H.sum(axis=1).max()/tot))
# (B4)
y = np.sqrt(N)/h1**2; tr = (y >= 0.8) & (y <= 1.25)
vv = np.where(m4 == 1, v_even(1/y), v_odd(1/y))
print('(B4) transition n=%d (h1 values %s) frac |T - v(1/y)| < 0.03 = %.3f; median |diff| = %.4f' % (tr.sum(), sorted(set(h1[tr])), (np.abs(T[tr]-vv[tr]) < 0.03).mean(), np.median(np.abs(T[tr]-vv[tr]))))
# (C)
semi = big & ~isp; pr = isp
print('(C) primes n=%d max|T|=%.1e ; semiprimes/large-factor composites n=%d max|T|=%.1e ; AUC prime vs those = %.3f' % (pr.sum(), np.abs(T[pr]).max(), semi.sum(), np.abs(T[semi]).max(), auc(np.abs(T[pr]), np.abs(T[semi]))))
print('(C) AUC |T| small-factor (h1<=Q/1.5) vs h1>1.58Q = %.4f' % auc(np.abs(T[big]), np.abs(T[small])))
# full table by h1
print('table by h1: h1 n mean std min max')
for h in sorted(set(h1)):
    s = h1 == h; print('  %3d %5d %+.3f %.3f %+.3f %+.3f' % (h, s.sum(), T[s].mean(), T[s].std(), T[s].min(), T[s].max()))
# (D)
d = json.load(open('d_curve.json'))
print('(D) h | y | n | mean T | std T | mean |T - v(1/y)| | frac<0.03 | sqrt(c y) (even/odd mix)')
import collections
g = collections.defaultdict(list)
for h, y, pp, Nn, mm, yy, Tt, vv in d: g[(h, y)].append((Tt, vv, mm, yy))
for key in sorted(g):
    arr = np.array(g[key]); Tt, vv, mm, yy = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]
    cs = np.where(mm == 1, ce, co); pred = np.sqrt(cs*yy).mean()
    print('  %2d %5.2f n=%2d mean=%+.3f std=%.3f |T-v|=%.4f frac=%.2f predRMS=%.3f ratio std/pred=%.2f' % (key[0], key[1], len(Tt), Tt.mean(), Tt.std(), np.abs(Tt-vv).mean(), (np.abs(Tt-vv) < 0.03).mean(), pred, Tt.std()/pred))
