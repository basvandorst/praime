"""h233 Q5, held out: w_frag at 1e11, reference minimiser + h224's, 20 % window, random Y."""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h232')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
import core
import _decomp as decomp
from _mine import minim_mine

Yc, nY, seed = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
X = int(math.isqrt(Yc) // 2)
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = Yc + rng.integers(0, int(0.2 * Yc), nY)       # 20 % window, random Y
rows = []
for Y in Ys:
    r = decomp.runs_of(int(Y), xs, x2)
    if r is None:
        continue
    B, ell, x0, frag, V = r
    rows.append(dict(Y=int(Y), Sf=float(B[frag].sum()), Qf=float((B[frag]**2).sum()),
                     Sb=float(B[~frag].sum()), Qb=float((B[~frag]**2).sum()),
                     nf=int(frag.sum()), lf=float(ell[frag].mean()), nr=int(B.size),
                     lb=float(ell[~frag].mean()), nb=int((~frag).sum())))
a = {k: np.array([r[k] for r in rows], float) for k in rows[0]}
rat = lambda u, v: float(np.sum(u) / np.sum(v))
def boot(u, v, n=400, s=11):
    g = np.random.default_rng(s); m = len(u)
    return float(np.std([rat(u[i], v[i]) for i in (g.integers(0, m, m) for _ in range(n))]))
w = rat(a['Qf'], a['Qf'] + a['Qb'])
T2f = rat(a['Sf']**2, a['Qf'])
rmsf = float(np.sqrt(np.mean(a['Sf']**2 / a['Qf'])))
out = dict(Yc=Yc, nY=len(rows), seed=seed, w=w, w_se=boot(a['Qf'], a['Qf'] + a['Qb']),
           T2f=T2f, rms_f=rmsf, nf=float(a['nf'].mean()), lf=float(a['lf'].mean()),
           nb=float(a['nb'].mean()), lb=float(a['lb'].mean()),
           Qf=float(a['Qf'].mean()), Qb=float(a['Qb'].mean()))
print('HELD OUT 1e%d: w_frag = %.4f +- %.4f  (Q5 band 0.13 +- 0.035)' %
      (round(math.log10(Yc)), out['w'], out['w_se']))
print('  rms(S_f/sqrt(Q_f)) = %.4f  (Q5 band [0.35, 0.52]);  T2_frag = %.4f' % (rmsf, T2f))
print('  nf=%.1f lf=%.2f nb=%.1f lb=%.1f' % (out['nf'], out['lf'], out['nb'], out['lb']))

# second implementation on a subsample
sub = Ys[:12]
d1 = [decomp.runs_of(int(Y), xs, x2) for Y in sub]
d2 = [decomp.runs_of(int(Y), xs, x2, minim=minim_mine) for Y in sub]
dB = max(float(np.max(np.abs(p[0] - q[0]))) for p, q in zip(d1, d2))
dF = max(int(np.sum(p[3] != q[3])) for p, q in zip(d1, d2))
print('  two implementations on 12 Y: max|dB| = %.3e, fragment-flag differences = %d' % (dB, dF))
out['max_dB'] = dB; out['frag_diff'] = dF
json.dump(out, open('h1e11.json', 'w'), indent=1)
