"""The discrete leading-order law's own finite-lambda term: lambda * (I_discrete(lambda) - I_inf) against a + b ln lambda,
for the primes (step 2, G = 10 lambda). No data. Writes r180d.json."""
import os, json, math, time
import numpy as np
import r180
I_INF = 0.26965
rows = []
for lam in (20, 30, 50, 70, 100, 140, 200):
    G = int(10 * lam) // 2 * 2; t = time.time(); Id = r180.discrete(lam, 2, G)
    rows.append((lam, Id, lam * (Id - I_INF))); print('lambda %4d: I_disc - I_inf %+.5f, lambda * that %.4f, %d s' % (lam, Id - I_INF, lam * (Id - I_INF), time.time() - t), flush=True)
L = np.array([r[0] for r in rows], float); y = np.array([r[2] for r in rows])
A = np.stack([np.ones_like(L), np.log(L)], 1); (a, b), *_ = np.linalg.lstsq(A, y, rcond=None)
print('fit lambda * (I_disc - I_inf) = a + b ln lambda: a %.4f b %.4f (round 70 from data: 0.43, 0.142); residuals %s' % (a, b, np.round(y - A @ (a, b), 4)))
json.dump({'rows': rows, 'a': a, 'b': b, 'I_inf': I_INF}, open(os.path.join(r180.OUT, 'r180d.json'), 'w'), indent=1)
