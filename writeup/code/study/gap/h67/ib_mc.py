# I_B = int lambda^(-1/3) E[(N_first - 1)^+] dlambda, with h42's exact line model:
# line m: width W_m = 2 sqrt(2 (m+phi)/lambda), phase distance d_m = ||theta0 + m s||,
# points on line m: floor(W/2 - d) + floor(W/2 + d) + 1 if d <= W/2 else 0.
import numpy as np, sys, json
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def stats(lam, n):
    phi = rng.random(n); th = rng.random(n); s = rng.random(n)
    alive = np.ones(n, bool); first = np.zeros(n, int); done = np.zeros(n, bool)
    m = 0
    while alive.any() and m < 100000:
        W = 2*np.sqrt(2*(m+phi)/lam)
        d = np.abs(((th + m*s) % 1.0 + 0.5) % 1.0 - 0.5)
        cnt = np.where(d <= W/2, np.floor(W/2 - d) + np.floor(W/2 + d) + 1, 0).astype(int)
        hit = alive & (cnt > 0)
        first[hit] = cnt[hit]; alive &= ~hit
        m += 1
    steps = np.maximum(first - 1, 0)
    return (first >= 2).mean(), steps.mean(), (steps**2).mean()
lams = np.exp(np.arange(np.log(0.01), np.log(400), 0.1))
n = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
rows = []
for lam in lams:
    pe, es, es2 = stats(lam, n)
    rows.append((float(lam), float(pe), float(es), float(es2)))
rows = np.array(rows)
lam, pe, es = rows[:,0], rows[:,1], rows[:,2]
w = lam**(-1/3)
# trapezoid in log lambda: d lambda = lambda dlog
dl = 0.1
I_edge = np.sum(w*pe*lam)*dl
I_B = np.sum(w*es*lam)*dl
# tails: lambda < 0.01: P_edge = 1 - lam/4, E steps ~ W_0 mean: (N-1) ~ 2 sqrt(2 phi/lam) - 1 -> int_0^phi... approximate numerically with es at lam0 scaling lam^(-1/2)
lam0 = lam[0]
head_edge = 1.5*lam0**(2/3) - (3/20)*lam0**(5/3)   # int_0^lam0 lam^(-1/3)(1 - lam/4)
head_B = es[0]*lam0**0.5 * lam0**(1/6)/(1/6)        # es ~ es0 (lam0/lam)^(1/2): int lam^(-5/6) = 6 lam^(1/6)
tail_edge = 2*lam[-1]**(-4/3)                        # 8/(3 lam^2) tail
tail_B = tail_edge
print(json.dumps(dict(I_edge=I_edge+head_edge+tail_edge, I_B=I_B+head_B+tail_B, I_edge_grid=I_edge, I_B_grid=I_B, head_B=head_B, head_edge=head_edge, es_small=list(map(float,es[:5])), lam_small=list(map(float,lam[:5])), es_mid=[(float(l),float(e),float(p)) for l,e,p in zip(lam[::20],es[::20],pe[::20])])))
np.save('ib_rows_%s.npy' % (sys.argv[1] if len(sys.argv)>1 else 1), rows)
