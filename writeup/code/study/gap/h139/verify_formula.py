# Verify: (i) a(beta') = 1 - m_W(beta'), m_W = min_{1<=k<=W} (k^2 gamma + ||k beta'||); (ii) |k*| = argmin k (k_min).
import numpy as np, json, sys
exec(open('kstar_scan.py').read().split('t0 = time.time()')[0])
M = int(sys.argv[2]); rng = np.random.default_rng(139)
bps = np.concatenate([(np.arange(M) + 0.5) / M, rng.random(M)])
a, k = scan(bps)
kk = np.arange(1, W + 1)
m = np.empty(len(bps)); kmin = np.empty(len(bps), int)
for i, b in enumerate(bps):
    v = kk**2 * gamma + np.minimum(np.mod(kk * b, 1), 1 - np.mod(kk * b, 1))
    j = int(v.argmin()); m[i] = v[j]; kmin[i] = kk[j]
d = np.abs((1 - a) - m)
res = dict(R=R, gamma=gamma, W=W, n=len(bps), max_abs_diff_a=float(d.max()), frac_kstar_eq_kmin=float((np.abs(k) == kmin).mean()),
           n_mismatch=int((np.abs(k) != kmin).sum()), max_kmin=int(kmin.max()), bound_1145=1.1447 * gamma**(-1/3),
           max_kmin3gamma=float((kmin.astype(float)**3 * gamma).max()), mean_kmin_over_g13=float(kmin.mean() * gamma**(1/3)),
           mean_m_over_g13=float(m.mean() / gamma**(1/3)))
mis = np.where(np.abs(k) != kmin)[0][:5]
res['mismatch_examples'] = [dict(beta=float(bps[i]), kstar=int(k[i]), kmin=int(kmin[i]), m=float(m[i]), one_a=float(1 - a[i])) for i in mis]
print(json.dumps(res)); json.dump(res, open(f'verify_R{int(R)}.json', 'w'))
