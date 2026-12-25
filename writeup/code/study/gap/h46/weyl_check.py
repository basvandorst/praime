"""Numerical size of the direction Weyl sums W(a,b) = sum_v e(a t + b N_v / t) over primitive v with
|v| = t in [T, 2T], N_v = the root of -1 mod n = t^2 attached to v (N_v p' = q mod n), and of the
mean Erdos-Turan quantity M_H(k) = (1/#v) sum_v min(1, 1/(H ||k1 t + k2 N_v/t||)).

Pure cases (b = 0: van der Corput; a = 0: Weil + reciprocity) are proved to be O(T^(3/2+eps));
the mixed case is the open lemma.  Square-root cancellation means |W| / sqrt(#v) = O(1).
"""
import numpy as np, json, math, sys
from math import gcd, isqrt

def directions(T):
    qs, ps, Ns, ts = [], [], [], []
    T2 = 2*T
    for q in range(-T2, T2+1):
        for p in range(-T2, T2+1):
            n = q*q + p*p
            if n < T*T or n > 4*T*T or gcd(abs(q), abs(p)) != 1:
                continue
            # N p' = q (mod n); p' coprime to n
            N = (q * pow(p % n, -1, n)) % n
            assert (N*N + 1) % n == 0
            qs.append(q); ps.append(p); Ns.append(N); ts.append(math.sqrt(n))
    return np.array(ts), np.array(Ns, dtype=float), np.array(qs), np.array(ps)

if __name__ == '__main__':
    out = {}
    for T in (50, 100, 200, 400):
        t, N, q, p = directions(T)
        nv = len(t)
        u = N / t                      # N_v / t = s_v t
        pyth = np.sum(np.abs(t - np.round(t)) < 1e-9)
        row = dict(nv=nv, pyth=int(pyth), pyth_pred_frac=1/(3*1.5*T), pyth_frac=float(pyth/nv))
        for (a, b) in [(1,0),(2,0),(0,1),(0,2),(1,1),(1,-1),(2,1),(1,2),(3,-2)]:
            W = np.sum(np.exp(2j*np.pi*(a*t + b*u)))
            row['W(%d,%d)/sqrt(nv)' % (a, b)] = float(abs(W)/math.sqrt(nv))
        if T in (50, 100, 200):
            for H in (60, 600):
                for (k1, k2) in [(1,0),(0,1),(1,1),(1,-1),(2,1)]:
                    x = k1*t + k2*u
                    d = np.abs(x - np.round(x))
                    M = np.mean(np.minimum(1.0, 1.0/(H*np.maximum(d, 1e-300))))
                    row['M_H%d(%d,%d)' % (H, k1, k2)] = float(M)
                row['koksma_level_H%d' % H] = (2 + 2*math.log(H))/H
        out[T] = row
        print(T, json.dumps(row))
    with open('weyl_check.json', 'w') as fh:
        json.dump(out, fh, indent=1)
