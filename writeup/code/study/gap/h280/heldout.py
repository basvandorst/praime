import sys, os, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import spearmanr
from passlib import block_passages, per_k, cf_maxpq
SEED = 48244
rng = np.random.default_rng(SEED + 11)
rnd = random.Random(SEED + 3)
Yc = 10**12
Ys = [rnd.randrange(Yc, int(1.2*Yc)) for _ in range(10)]
rows, kd = [], []
for Y in Ys:
    d = block_passages(Y, 1.0)
    nar = d['narrow']; B = d['B'][nar]
    net = float(B.sum()); sab = float(np.abs(B).sum())
    ks, xi, ab, npk = per_k(d)
    rows.append(dict(Y=Y, npass=int(nar.sum()), net=net, sumabs=sab, R=abs(net)/sab,
                     depth=sab/max(abs(net),1e-9), sumabs_over_Y13=sab/Y**(1/3)))
    for i, k in enumerate(ks):
        v = math.sqrt(Y/k)
        kd.append(dict(Y=Y, k=int(k), xi=float(xi[i]), s4=cf_maxpq(v), s2=int(k) % 2))
R = np.array([r['R'] for r in rows]); S = np.array([r['sumabs_over_Y13'] for r in rows])
Dp = np.array([r['depth'] for r in rows])
xi = np.array([r['xi'] for r in kd]); s4 = np.array([r['s4'] for r in kd], float)
Yl = sorted({r['Y'] for r in kd}); idx = {y: [i for i,r in enumerate(kd) if r['Y']==y] for y in Yl}
nrm = np.ones_like(xi)
for y in Yl:
    I = idx[y]; nrm[I] = math.sqrt(float((xi[I]**2).sum()))
def cc(v): return spearmanr(s4, v/nrm).statistic, spearmanr(s4, np.sign(v)).statistic
om, osg = cc(xi)
nm, nsg = [], []
for _ in range(400):
    v = xi.copy()
    for y in Yl:
        I = idx[y]; v[I] = rng.permutation(v[I])
    a, b = cc(v); nm.append(a); nsg.append(b)
nm = np.array(nm); nsg = np.array(nsg)
out = dict(seed=SEED, Yc=Yc, nY=len(R), n_kpairs=len(kd),
           R_median=float(np.median(R)), R_min=float(R.min()), R_max=float(R.max()),
           maxmin=float(R.max()/R.min()), depth_median=float(np.median(Dp)),
           sumabs_relsd=float(S.std(ddof=1)/S.mean()), sumabs_mean=float(S.mean()),
           frac_pos=float((xi>0).mean()), N=len(xi),
           z_mag_s4=float((om-nm.mean())/nm.std(ddof=1)),
           z_sign_s4=float((osg-nsg.mean())/nsg.std(ddof=1)),
           rows=rows)
json.dump(out, open('heldout.json','w'), indent=1)
print(json.dumps({k: (round(v,4) if isinstance(v,float) else v) for k,v in out.items() if k!='rows'}, indent=1))
