import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import spearmanr
rng = np.random.default_rng(48244)
D = json.load(open('run_a.json'))
kd = D['kdata']
Ys = sorted({r['Y'] for r in kd})
idx = {Y: [i for i, r in enumerate(kd) if r['Y'] == Y] for Y in Ys}
xi = np.array([r['xi'] for r in kd])
stats = {s: np.array([r[s] for r in kd], float) for s in ('s1','s2','s3','s4','s5','s6')}
# per-Y normalisation for the magnitude target
nrm = np.ones_like(xi)
for Y in Ys:
    I = idx[Y]; nrm[I] = math.sqrt(float((xi[I]**2).sum()))
def targets(v):
    return {'sign': np.sign(v), 'mag': v/nrm}
def corrs(v):
    t = targets(v); out = {}
    for tn, tv in t.items():
        for sn, sv in stats.items():
            out[(tn, sn)] = spearmanr(sv, tv).statistic
    return out
obs = corrs(xi)
NSH = 400
null = {kk: [] for kk in obs}
for _ in range(NSH):
    v = xi.copy()
    for Y in Ys:
        I = idx[Y]; v[I] = rng.permutation(v[I])
    c = corrs(v)
    for kk in obs: null[kk].append(c[kk])
res = {}
for kk in obs:
    a = np.array(null[kk]); z = (obs[kk]-a.mean())/a.std(ddof=1)
    res[f"{kk[0]}:{kk[1]}"] = dict(obs=round(float(obs[kk]),5), null_mean=round(float(a.mean()),5),
                                  null_sd=round(float(a.std(ddof=1)),5), z=round(float(z),3))
pos = float((xi > 0).mean()); N = len(xi)
sign_bal = dict(frac_pos=round(pos,4), N=N, SE=round(0.5/math.sqrt(N),4),
                z=round((pos-0.5)/(0.5/math.sqrt(N)),3))
# P5 detection floor: bias signs toward s2 with probability p
floor = {}
for p in (0.05, 0.10, 0.15, 0.20, 0.30):
    zs = []
    for rep in range(6):
        v = xi.copy()
        flip = rng.random(N) < p
        want = np.where(stats['s2'] > 0.5, 1.0, -1.0)
        v[flip] = np.abs(v[flip]) * want[flip]
        c = spearmanr(stats['s2'], np.sign(v)).statistic
        a = np.array(null[('sign','s2')])
        zs.append(abs((c-a.mean())/a.std(ddof=1)))
    floor[p] = round(float(np.mean(zs)),2)
out = dict(n_pairs=N, nY=len(Ys), nshuffle=NSH, correlations=res, sign_balance=sign_bal,
           injection_z_by_p=floor,
           max_abs_z=round(max(abs(v['z']) for v in res.values()),3),
           argmax=max(res, key=lambda k: abs(res[k]['z'])))
json.dump(out, open('run_b.json','w'), indent=1)
print(json.dumps(out, indent=1))
