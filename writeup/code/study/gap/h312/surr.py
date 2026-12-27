"""P3 (S1: per-passage random phase) and P4 (S2: synthetic ramps)."""
import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx, narrow_set
from od import cd_profile

Y = 10**8; M = 2000; SEED = 20261227
d = perx(Y)
x, u, pid, kk = narrow_set(d)
N = len(x); P = int(d['narrow'].sum()); ell = N / P
dmax = int(4*ell) + 10
c0, _ = cd_profile(x, u, M, dmax)
ds0 = int(np.argmax(c0[1:]) + 1)

# same-passage-only contribution of the true u
lo, hi = x.min(), x.max()
pmap = np.full(hi-lo+1, -1, dtype=np.int64); pmap[x-lo] = pid
upos = np.full(hi-lo+1, np.nan); upos[x-lo] = u
inN = np.zeros(hi-lo+1, dtype=bool); inN[x-lo] = True
same_od = 0.0
from od import DM
for dd in range(1, dmax+1):
    xp = x + dd; ok = (xp <= hi); ok[ok] = inN[xp[ok]-lo]
    if not ok.any(): continue
    t = upos[xp[ok]-lo] - u[ok]
    s = pmap[xp[ok]-lo] == pid[ok]
    same_od += 2.0*DM(t[s], M).sum()/(M*N)

# relabel to contiguous passage ids
uniq, pidx = np.unique(pid, return_inverse=True)
nP = len(uniq)
rng = np.random.default_rng(SEED)

def s1(seed):
    r = np.random.default_rng(seed)
    th = r.random(nP)
    return (u + th[pidx]) % 1.0

# per-passage mean slope of u (unwrapped within passage)
slope = np.zeros(nP); x0 = np.zeros(nP)
for p in range(nP):
    sel = pidx == p
    xs_ = x[sel].astype(float); us_ = u[sel]
    x0[p] = xs_[0]
    if len(xs_) > 2:
        du = np.diff(us_); du -= np.round(du)
        slope[p] = np.median(du)

def s2(seed):
    r = np.random.default_rng(seed)
    th = r.random(nP)
    return (th[pidx] + slope[pidx]*(x.astype(float) - x0[pidx])) % 1.0

res = dict(Y=Y, M=M, dstar_true=ds0, c_dstar_true=float(c0[ds0]),
           OD_true=float(c0.sum()), same_passage_OD=float(same_od), ell=ell, S1=[], S2=[])
for i in range(20):
    uu = s1(SEED + i)
    cc, _ = cd_profile(x, uu, M, dmax)
    res['S1'].append(dict(seed=SEED+i, OD=float(cc.sum()),
                          maxc=float(cc[1:].max()), argmax=int(np.argmax(cc[1:])+1)))
for i in range(3):
    uu = s2(SEED + 100 + i)
    cc, _ = cd_profile(x, uu, M, dmax)
    am = int(np.argmax(cc[1:])+1)
    res['S2'].append(dict(seed=SEED+100+i, OD=float(cc.sum()), maxc=float(cc[1:].max()),
                          argmax=am, arg_over_ell=am/ell))
o1 = np.array([r['OD'] for r in res['S1']]); m1 = np.array([r['maxc'] for r in res['S1']])
res['S1_summary'] = dict(OD_mean=float(o1.mean()), OD_sd=float(o1.std(ddof=1)),
                         maxc_mean=float(m1.mean()), maxc_max=float(m1.max()))
print(json.dumps({k: v for k, v in res.items() if k not in ('S1',)}, indent=1))
print("S1 OD range:", float(o1.min()), float(o1.max()))
json.dump(res, open('surr.json','w'), indent=1)
