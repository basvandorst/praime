"""Exact-direction model with the ACTUAL shift s of each direction: V_mod_s(Y) = 1 + sum_dirs P^{(s)}(lam),
P^{(s)}(lam) = MC over (phi, theta0) uniform with s = (p'^-1 mod q)/q fixed, theta_j = theta0 + j s.
Compared with the s-uniform table value. Usage: model_s.py Y [LMAX] [samples]"""
import sys, json
from math import isqrt, gcd, sqrt, log
import numpy as np
tab = json.load(open("pedge_tab.json")); L = np.array([t[0] for t in tab]); P = np.array([t[1] for t in tab])

def dirs(Y, LMAX):
    A = isqrt(Y); z = int(round(Y ** 0.41))
    nmax = int((LMAX * sqrt(Y) / 2) ** (2 / 3)) + 1
    out = []
    for q in range(1, isqrt(nmax) + 1):
        plo = max(q, (Y * q) // (A * A)); phi_ = min((Y * q) // (z * z) + 1, nmax // q + 1)
        for pp in range(plo, phi_ + 1):
            if gcd(q, pp) != 1: continue
            n = q * pp; xs2 = Y * q / pp
            if not (z * z < xs2 <= A * A): continue
            lam = 2 * n ** 1.5 / sqrt(Y)
            if lam > LMAX: continue
            inv = pow(pp, -1, q) if q > 1 else 0
            out.append((q, pp, lam, inv / q))
    return out, A, z

def pedge_s(lam, s, S, rng):
    """lam, s arrays (D,), S samples each -> P^{(s)}(lam) estimate (D,)"""
    D = len(lam)
    phi = rng.random((D, S)); th0 = rng.random((D, S))
    lam2 = lam[:, None]; s2 = s[:, None]
    done = np.zeros((D, S), bool); edge = np.zeros((D, S), bool)
    for j in range(3000):
        if done.all(): break
        W = 2 * np.sqrt(2 * (j + phi) / lam2)
        th = (th0 + j * s2) % 1.0
        kmin = np.floor(-W / 2 - th) + 1; kmax = np.ceil(W / 2 - th) - 1
        cnt = np.maximum(0, kmax - kmin + 1)
        new = (~done) & (cnt >= 1)
        edge |= new & (cnt >= 2); done |= new
    return edge.mean(axis=1)

if __name__ == "__main__":
    Y = int(float(sys.argv[1])); LMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 60.0
    S = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    rng = np.random.default_rng(5)
    D, A, z = dirs(Y, LMAX)
    lam = np.array([d[2] for d in D]); s = np.array([d[3] for d in D]); q = np.array([d[0] for d in D])
    Ps = np.zeros(len(D))
    for i in range(0, len(D), 4000):
        Ps[i:i + 4000] = pedge_s(lam[i:i + 4000], s[i:i + 4000], S, rng)
    Pu = np.interp(lam, L, P, left=1.0, right=0.0)
    norm = Y ** (1 / 3) * log(A / z)
    # tail beyond LMAX from the table
    byq = {}
    for qq in sorted(set(q.tolist())):
        m = q == qq
        byq[int(qq)] = (int(m.sum()), round(float(Ps[m].sum()), 1), round(float(Pu[m].sum()), 1))
    out = dict(Y=Y, LMAX=LMAX, samples=S, ndir=len(D), cprime_mod_s=round(float((1 + Ps.sum()) / norm), 4),
               cprime_mod_uniform=round(float((1 + Pu.sum()) / norm), 4),
               small_q_share_of_edges=round(float(Ps[q <= 10].sum() / Ps.sum()), 3),
               by_q_first12={k: byq[k] for k in list(byq)[:12]})
    print(json.dumps(out))
