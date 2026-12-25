"""Joint distribution of the lattice-line phases (phi, theta_0) = ({r t}, {floor(r t) N_v / n}) over
primitive directions v with t = |v| in a shell (lambda = t^3/r in [0.5, 4]) and over radii r:
integer r = R..R+nrad-1 against random real r in the same range.  Fourier coefficients
c(k1,k2) = mean e(k1 phi + k2 theta_0) for |k| <= 3, and the model edge probability fed with the
actual phases (so the model, exact for the disc, says what the phases imply)."""
import sys, json, math, random
import numpy as np
from math import gcd

def directions(T1, T2):
    qs, ps, Ns, ns = [], [], [], []
    for q in range(-T2, T2+1):
        for p in range(-T2, T2+1):
            n = q*q + p*p
            if n < T1*T1 or n > T2*T2 or gcd(abs(q), abs(p)) != 1:
                continue
            N = (q * pow(p % n, -1, n)) % n
            qs.append(q); ps.append(p); Ns.append(N); ns.append(n)
    return np.array(ns, dtype=float), np.array(Ns, dtype=float)

def count_points(x, h):
    return np.maximum(np.ceil(h - x) + np.ceil(h + x) - 1, 0)

def model_E(lam, s, phi, th0):
    E = np.zeros(len(lam), dtype=np.int8); done = np.zeros(len(lam), dtype=bool)
    for j in range(int(lam.max() // 8) + 5):
        h = np.sqrt(2.0*(j + phi)/lam)
        x = np.mod(th0 - j*s, 1.0)
        c = count_points(x, h)
        newly = (~done) & (c >= 1)
        E[newly & (c >= 2)] = 1
        done |= newly
    return E

if __name__ == '__main__':
    R = int(sys.argv[1]); nrad = int(sys.argv[2])
    L1 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5; L2 = float(sys.argv[4]) if len(sys.argv) > 4 else 4.0
    T1 = int((L1*R)**(1/3)); T2 = int((L2*R)**(1/3)) + 1
    n, N = directions(T1, T2)
    t = np.sqrt(n); s = N/n
    out = {}
    rng = random.Random(11)
    for kind in ('int', 'rnd'):
        if kind == 'int':
            rs = [float(R + j) for j in range(nrad)]
        else:
            rs = [math.sqrt(rng.randrange(16*R*R, 16*(R+nrad)**2))/4 for _ in range(nrad)]
        C = {}
        for k1 in range(-3, 4):
            for k2 in range(-3, 4):
                C[(k1, k2)] = 0.0
        Esum = 0.0; cnt = 0
        hist = np.zeros((6, 6))
        for r in rs:
            G = r*t
            m0 = np.floor(G); phi = G - m0
            th0 = np.mod(m0*N/n, 1.0)       # exact enough: m0*N < 1e5*2e3 fits double exactly? use fmod on ints
            th0 = np.mod((m0.astype(np.int64) * N.astype(np.int64)) % n.astype(np.int64), n) / n
            lam = t**3/r
            sel = (lam >= L1) & (lam <= L2)
            ph = phi[sel]; th = th0[sel]
            for (k1, k2) in C:
                C[(k1, k2)] += np.sum(np.exp(2j*np.pi*(k1*ph + k2*th)))
            cnt += sel.sum()
            Esum += model_E(lam[sel], s[sel], ph, th).sum()
            h, _, _ = np.histogram2d(ph, th, bins=6, range=[[0, 1], [0, 1]])
            hist += h
        res = {'%d,%d' % k: [float(abs(v)/cnt), float(np.angle(v))] for k, v in C.items() if k != (0, 0)}
        res['count'] = int(cnt); res['model_edge_prob'] = float(Esum/cnt)
        res['noise_level'] = float(1/math.sqrt(cnt))
        res['hist_phi_theta'] = (hist/cnt*36).round(3).tolist()
        out[kind] = res
        big = sorted(((v[0], k) for k, v in res.items() if ',' in k), reverse=True)[:8]
        print(kind, 'count', cnt, 'model edge prob %.5f' % res['model_edge_prob'],
              'noise %.4f' % res['noise_level'])
        print('  largest |c(k1,k2)|:', [(k, round(a, 4)) for a, k in big])
        print('  hist phi x theta (rows phi):'); print(np.array(res['hist_phi_theta']))
    with open('phases_%d_%g_%g.json' % (R, L1, L2), 'w') as fh:
        json.dump(out, fh)
