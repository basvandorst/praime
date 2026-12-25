import numpy as np, json, sys
sys.path.insert(0, '.')
import mc44 as mc
mc.rng = np.random.default_rng(5)
out = {}
for mu in [0.3, 1.0, 3.0, 10.0, 30.0]:
    n = 3000; ks = []; cnts = []
    for i in range(n):
        npts, k, j = mc.sample(mu); ks.append(k); cnts.append(npts)
    ks = np.array(ks); f = ks >= 3
    out[mu] = dict(P=float(f.mean()), Ek=float(ks[f].mean()), n=n)
    print(mu, out[mu], flush=True)
json.dump(out, open('ek.json', 'w'), indent=1)
