"""Does the autocovariance of psi in x PREDICT the passage-level lag-1 correlation?
Cov(B_p,B_{p+1}) = sigma^2 sum_m w(m) r_m with w(m)=#{(i,j): i+j=m-1, i<L1, j<L2};
Var(B_p)        = sigma^2 sum_{|h|<L} (L-|h|) r_h.   No free parameter."""
import sys, json, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block

exp, nY, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
MAXH = 400
rng = np.random.default_rng(294)
base = 10**exp
Ys = [int(base + rng.integers(1, base//8)) for _ in range(nY)]
res = {'exp': exp, 'per_Y': []}
for Y in Ys:
    d = block(Y); psi = d['psi']; nar = d['narrow']
    v = psi - psi.mean(); s2 = float((v*v).mean())
    r = np.array([1.0] + [float((v[:-h]*v[h:]).mean())/s2 for h in range(1, MAXH+1)])
    idx = np.where(nar)[0]
    adj = idx[1:][(idx[1:]-idx[:-1]) == 1]; i0 = adj - 1
    L, B = d['L'], d['B']
    L1, L2 = L[i0], L[adj]
    # predicted covariance, exact finite-run weights, truncated at MAXH
    cov_pred = np.zeros(len(adj))
    for a in range(len(adj)):
        l1, l2 = min(int(L1[a]), MAXH), min(int(L2[a]), MAXH)
        m = np.arange(1, l1+l2)
        w = np.minimum.reduce([m, np.full(m.shape, l1), np.full(m.shape, l2), l1+l2-m])
        mm = np.minimum(m, MAXH)
        cov_pred[a] = s2 * float((w * r[mm]).sum())
    # predicted variance per run
    def varpred(l):
        l = min(int(l), MAXH)
        h = np.arange(1, l)
        return s2 * (l + 2.0*float(((l-h) * r[h]).sum()))
    vp = np.array([varpred(x) for x in L[nar]])
    Bn = B[nar]
    meas_cov = float(np.cov(B[i0], B[adj])[0,1])
    meas_var = float(Bn.var())
    rho_pred = float(cov_pred.mean()) / float(vp.mean())
    bb = Bn - Bn.mean()
    rho_meas = float(((bb[:-1]*bb[1:]).mean())/meas_var)
    res['per_Y'].append({'Y': Y, 'sigma2': s2, 'nadj': int(len(adj)),
        'cov_pred': float(cov_pred.mean()), 'cov_meas': meas_cov,
        'var_pred': float(vp.mean()), 'var_meas': meas_var,
        'rho_pred': rho_pred, 'rho_meas': rho_meas,
        'sum_m_r_m': float((np.arange(1,MAXH+1)*r[1:]).sum())})
pm = lambda kk: float(np.mean([x[kk] for x in res['per_Y']]))
res['pooled'] = {kk: pm(kk) for kk in ('sigma2','cov_pred','cov_meas','var_pred','var_meas','rho_pred','rho_meas','sum_m_r_m')}
json.dump(res, open(out,'w'), indent=1)
p = res['pooled']
print("exp=%d  nY=%d" % (exp, nY))
print("  sigma^2(psi)      %.5f   sum_m m r_m  %+.3f" % (p['sigma2'], p['sum_m_r_m']))
print("  Cov(B_p,B_p+1)    predicted %+.4f   measured %+.4f   ratio %.3f"
      % (p['cov_pred'], p['cov_meas'], p['cov_pred']/p['cov_meas']))
print("  Var(B)            predicted %+.4f   measured %+.4f   ratio %.3f"
      % (p['var_pred'], p['var_meas'], p['var_pred']/p['var_meas']))
print("  rho_1             predicted %+.4f   measured %+.4f" % (p['rho_pred'], p['rho_meas']))
