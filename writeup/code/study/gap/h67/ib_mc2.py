import numpy as np, sys, json
seed = int(sys.argv[1]); n = int(sys.argv[2])
rng = np.random.default_rng(seed)
def stats(lam, n):
    phi = rng.random(n); th = rng.random(n); s = rng.random(n)
    alive = np.ones(n, bool); first = np.zeros(n, int); m = 0
    while alive.any():
        W = 2*np.sqrt(2*(m+phi)/lam)
        d = np.abs(((th + m*s) % 1.0 + 0.5) % 1.0 - 0.5)
        cnt = np.where(d <= W/2, np.floor(W/2 - d) + np.floor(W/2 + d) + 1, 0).astype(int)
        hit = alive & (cnt > 0); first[hit] = cnt[hit]; alive &= ~hit; m += 1
    steps = np.maximum(first - 1, 0)
    return (first >= 2).mean(), steps.mean()
dl = 0.05
lams = np.exp(np.arange(np.log(1e-4), np.log(500), dl))
pe = []; es = []
for lam in lams:
    nn = n if lam > 0.05 else max(n//10, 20000)
    a, b = stats(lam, nn); pe.append(a); es.append(b)
pe = np.array(pe); es = np.array(es); w = lams**(-1/3)
I_edge = np.sum(w*pe*lams)*dl; I_B = np.sum(w*es*lams)*dl
l0 = lams[0]
head_edge = 1.5*l0**(2/3) - (3/20)*l0**(5/3)
head_B = es[0]*l0**0.5*6*l0**(1/6)
tail = 2*lams[-1]**(-4/3)
out = dict(seed=seed, I_edge=I_edge+head_edge+tail, I_B=I_B+head_B+tail, head_B=head_B, es_times_sqrtlam_small=[float(e*np.sqrt(l)) for e,l in zip(es[:8],lams[:8])])
print(json.dumps(out)); np.save(f'ib2_{seed}.npy', np.vstack([lams,pe,es]))
