# Count the linear pieces of a(beta') (slope changes) and the distribution of the deciding slope |k*|.
import numpy as np, json, sys
exec(open('lemmaI_var.py').read().split('t0 = time.time()')[0])
M = int(sys.argv[3]) if len(sys.argv) > 3 else 40000; bgrid = np.linspace(0, 1, M, endpoint=False)
a = np.concatenate([a_of_beta(bgrid[i:i+500]) for i in range(0, M, 500)])
slope = np.diff(np.concatenate([a, a[:1]])) * M          # ~ k* on each grid step
ks_round = np.rint(slope).astype(int)
changes = int((np.diff(ks_round) != 0).sum())
absk = np.abs(ks_round)
res = dict(R=R, W=W, M=M, pieces=changes, var_a=float(np.abs(slope).sum() / M), mean_abs_kstar=float(absk.mean()),
           max_abs_kstar=int(absk.max()), frac_kstar_le_R23=float((absk <= R ** (2/3)).mean()),
           kstar_hist_top=dict(sorted({int(k): int((absk == k).sum()) for k in np.unique(absk)}.items(), key=lambda t: -t[1])[:8]),
           rho=0.692543 * gamma ** (1/3), one_over_rho=1 / (0.692543 * gamma ** (1/3)))
print(json.dumps(res)); json.dump(res, open(f'pieces_R{int(R)}.json', 'w'))
