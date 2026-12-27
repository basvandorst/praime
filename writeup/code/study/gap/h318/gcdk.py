"""UNREGISTERED follow-up (P3 relocated the mechanism into the passage selection):
split c_d by gcd(d, k) where k is the Farey minimiser of the passage holding x."""
import sys, json
import numpy as np
sys.path.insert(0, '.')
from pl import perx, DM
from lib import detrend, zgap

Y = int(sys.argv[1]); M = int(sys.argv[2]); tag = sys.argv[3]
D = perx(Y)
m = D['narrow'][D['pid']]
x = D['x'][m]; u = D['u'][m]; kx = D['k'][D['pid'][m]]
N = len(x); lo, hi = int(x.min()), int(x.max())
pos = np.full(hi - lo + 1, -1, dtype=np.int64); pos[x - lo] = np.arange(N)
dmax = 3 * int(D['W'])
c = np.zeros(dmax + 1); cg1 = np.zeros(dmax + 1); cgt = np.zeros(dmax + 1)
fgt = np.zeros(dmax + 1)
for d in range(1, dmax + 1):
    xp = x + d; ok = xp <= hi
    idx = np.full(N, -1, dtype=np.int64); idx[ok] = pos[xp[ok] - lo]
    sel = idx >= 0
    if not sel.any(): continue
    t = u[idx[sel]] - u[sel]
    v = DM(t, M)
    g = np.gcd(np.int64(d), kx[sel])
    c[d] = 2.0 * v.sum() / (M * N)
    cg1[d] = 2.0 * v[g == 1].sum() / (M * N)
    cgt[d] = 2.0 * v[g > 1].sum() / (M * N)
    fgt[d] = float((g > 1).mean())
dstar = int(np.argmax(c[1:]) + 1)
ds = np.arange(max(1, dstar // 2), min(dmax, (3 * dstar) // 2) + 1)
r, r1, rt = detrend(ds, c), detrend(ds, cg1), detrend(ds, cgt)
isp = np.array([all(int(d) % q for q in range(2, int(int(d)**0.5)+1)) and d > 1 for d in ds])
ev = ds % 2 == 0
out = {'Y': Y, 'dstar': dstar, 'kmed': float(np.median(kx)), 'W': int(D['W']),
       'frac_gcd_gt1_mean': float(fgt[ds].mean()),
       'frac_gcd_gt1_even': float(fgt[ds][ev].mean()), 'frac_gcd_gt1_prime': float(fgt[ds][isp].mean()),
       'gap_full': float(r[isp].mean()-r[ev].mean()),
       'gap_gcd1': float(r1[isp].mean()-r1[ev].mean()),
       'gap_gcdgt1': float(rt[isp].mean()-rt[ev].mean()),
       'share_gcd1': None, 'z_full': zgap(r, isp)[0], 'z_gcd1': zgap(r1, isp)[0],
       'z_gcdgt1': zgap(rt, isp)[0]}
out['share_gcd1'] = out['gap_gcd1']/out['gap_full'] if out['gap_full'] else None
print(json.dumps(out, indent=1)); json.dump(out, open(f'gcdk_{tag}.json','w'), indent=1)
