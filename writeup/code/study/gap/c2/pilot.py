import sys, json, numpy as np, random
from lib import *
x0 = int(float(sys.argv[1])); w = float(sys.argv[2]); c = float(sys.argv[3]); nwin = int(sys.argv[4]); seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
Nmax = int(c*x0*1.1); d = dsieve(max(Nmax, int(1.2*x0)+200))
rng = random.Random(seed); hs = [2, 10, 100]
rows = []
for _ in range(nwin):
    x = rng.randrange(x0, int(1.1*x0))
    r = n_needed(x, hs, w, d, Nmax)
    rows.append({'x': x, **{str(h): r[h] for h in hs}})
sg = sigma_tail(x0*1.05, w, d, Nmax)
out = {'x0': x0, 'w': w, 'Nmax': Nmax, 'rows': rows}
print("x0=%g w=%.2f Nmax/x=%.1f" % (x0, w, Nmax/x0))
for h in hs:
    nn = np.array([r[str(h)][0]/r['x'] for r in rows]); fin = np.array([abs(r[str(h)][1]) for r in rows])
    ok = fin < 0.5
    med = np.median(nn[ok]) if ok.any() else float('nan')
    # sigma at the median N_needed
    s_at = sg[int(med*x0*1.05)-1] if ok.any() else float('nan')
    print(" h=%3d solved %d/%d  N/x median %.2f  min %.2f max %.2f  max|final err| %.3f  sigma_tail(at median)=%.3f" % (h, ok.sum(), len(rows), med, nn[ok].min() if ok.any() else 0, nn[ok].max() if ok.any() else 0, fin.max(), s_at))
    out['h%d' % h] = {'solved': int(ok.sum()), 'median': float(med), 'sigma_at': float(s_at)}
# N where sigma_tail = 0.1, 0.2
for lev in (0.3, 0.2, 0.1, 0.05):
    k = np.nonzero(sg < lev)[0]
    print(" sigma_tail<%.2f from N/x = %.2f" % (lev, (k[0]+1)/(x0*1.05) if len(k) else float('nan')))
json.dump(out, open('pilot_%d_w%02d.json' % (x0, int(round(w*100))), 'w'))
