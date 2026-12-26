# sup over rationals p/q of C(p,q) = min_{1<=k<q} dist_q(k p) / (1 - (k/q)^2); the limit constant in |k*|^3 gamma <= C.
# (k* = q at beta' = p/q iff q^2 gamma <= k^2 gamma + ||k p/q|| for all k < q iff gamma <= C(p,q)/q^3.)
import numpy as np, json, sys, math
Q = int(sys.argv[1]); best = (0, None); per_q = []
for q in range(2, Q + 1):
    ps = np.array([p for p in range(1, q) if math.gcd(p, q) == 1])
    ks = np.arange(1, q)
    kp = (ks[None, :] * ps[:, None]) % q
    dist = np.minimum(kp, q - kp).astype(float)
    C = (dist / (1 - (ks / q)**2)[None, :]).min(axis=1)
    j = int(C.argmax()); per_q.append((q, float(C[j]), int(ps[j])))
    if C[j] > best[0]: best = (float(C[j]), (q, int(ps[j])))
top = sorted(per_q, key=lambda t: -t[1])[:10]
print(json.dumps(dict(Q=Q, sup_C=best[0], at=best[1], top10=top, minkowski_bound=1.5)))
json.dump(dict(Q=Q, sup_C=best[0], at=best[1], per_q=per_q), open(f'supC_Q{Q}.json', 'w'))
