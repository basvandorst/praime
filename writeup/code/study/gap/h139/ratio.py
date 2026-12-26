# For beta' on a grid: k*, 1-a, m(beta') = min_k (k^2 gamma + ||k beta'||), ratios gamma k*^2/(1-a) and gamma k*^2/m; also j0 (left endpoint of the old edge).
import numpy as np, json, sys
exec(open('kstar_scan.py').read().split('t0 = time.time()')[0])
M = int(sys.argv[2]); bps = (np.arange(M) + 0.5) / M
a, k = scan(bps)
kk = np.arange(1, W + 1)
m = np.array([np.min(kk**2 * gamma + np.minimum(np.mod(kk * b, 1), 1 - np.mod(kk * b, 1))) for b in bps])
one_a = 1 - a
r1 = gamma * k.astype(float)**2 / one_a
r2 = gamma * k.astype(float)**2 / m
r3 = one_a / m
# j0: left hull neighbour of the deciding edge just before the jump (edge covering 0)
def j0_of(bp, al, kst):
    h = np.floor(al - ks * bp + ks**2 * gamma).astype(int)
    pts = list(zip(ks.tolist(), h.tolist())); H = []
    for p in pts:
        while len(H) >= 2 and (H[-1][0]-H[-2][0])*(p[1]-H[-2][1])-(H[-1][1]-H[-2][1])*(p[0]-H[-2][0]) <= 0: H.pop()
        H.append(p)
    xs = [p[0] for p in H]
    # edge covering 0
    for i in range(len(xs) - 1):
        if xs[i] <= 0 <= xs[i + 1]:
            return xs[i], xs[i + 1]
    return None
sel = np.argsort(-r1)[:8]
worst = []
for i in sel:
    e = j0_of(bps[i], a[i] - 1e-9, k[i])
    worst.append(dict(beta=float(bps[i]), kstar=int(k[i]), one_minus_a=float(one_a[i]), m=float(m[i]), r1=float(r1[i]), r2=float(r2[i]), edge_before=e))
res = dict(R=R, gamma=gamma, M=M, max_r1=float(r1.max()), frac_r1_gt1=float((r1 > 1).mean()), max_r2=float(r2.max()), max_r3=float(r3.max()),
           mean_r3=float(r3.mean()), max_k3gamma=float((np.abs(k)**3 * gamma).max()), worst=worst,
           quantiles_r1=[float(q) for q in np.quantile(r1, [0.5, 0.9, 0.99, 1.0])])
print(json.dumps(res)); json.dump(res, open(f'ratio_R{int(R)}.json', 'w'))
