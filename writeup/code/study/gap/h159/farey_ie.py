# Farey inclusion-exclusion for the vertex event: depth, measures, overlap structure.
# For gamma, grid beta' in [0,1): m_k = k^2 gamma + ||k beta'||, primitive (k, round(k beta')).
# Keep the three smallest primitive m_k below T0 and the count; integrals over t are exact algebra.
import numpy as np, json, sys, math
from math import gcd
def totients(n):
    phi = np.arange(n+1)
    for p in range(2, n+1):
        if phi[p] == p:
            phi[p::p] -= phi[p::p] // p
    return phi
out = {}
for gamma, M in [(1e-6, 4_000_000), (1e-8, 4_000_000)]:
    T0 = (1.5)**(2/3) * gamma**(1/3)
    K0 = int(math.floor(math.sqrt(T0/gamma))) + 1
    rng = np.random.default_rng(1)
    b = (np.arange(M) + rng.random()) / M
    m1 = np.full(M, np.inf); m2 = np.full(M, np.inf); m3 = np.full(M, np.inf)
    k1 = np.zeros(M, np.int32); k2 = np.zeros(M, np.int32); k3 = np.zeros(M, np.int32)
    cnt = np.zeros(M, np.int32)          # primitive points below T0
    cnt_all = np.zeros(M, np.int32)      # all (k, j) below T0
    sum_all = np.zeros(M)                # sum over all (k,j) of (T0 - m)_+
    for k in range(1, K0+1):
        kk = k*k*gamma
        if kk >= T0: break
        kb = k*b
        j = np.rint(kb)
        m = kk + np.abs(kb - j)
        below = m < T0
        cnt_all += below
        sum_all += np.where(below, T0 - m, 0.0)
        prim = below & (np.gcd(j.astype(np.int64), k) == 1)
        cnt += prim
        mp = np.where(prim, m, np.inf)
        # insert mp into sorted triple (m1<=m2<=m3)
        s3 = mp < m3
        s2 = mp < m2
        s1 = mp < m1
        # shift
        m3 = np.where(s2, m2, np.where(s3, mp, m3)); k3 = np.where(s2, k2, np.where(s3, k, k3))
        m2 = np.where(s1, m1, np.where(s2, mp, m2)); k2 = np.where(s1, k1, np.where(s2, k, k2))
        m1 = np.where(s1, mp, m1);                    k1 = np.where(s1, k, k1)
    maxdepth = int(cnt.max())
    f1 = np.where(np.isfinite(m1), T0 - m1, 0.0)
    f2 = np.where(np.isfinite(m2), T0 - m2, 0.0)
    f3 = np.where(np.isfinite(m3), T0 - m3, 0.0)
    union = f1.mean()                      # int 1[N>=1] dt = T0 - m_(1)
    parts = (f1 + f2 + f3).mean()          # int N dt
    pairs = (f2 + 2*f3).mean()             # int C(N,2) dt
    triples = f3.mean()                    # int C(N,3) dt
    rho = T0 - union
    # exact primitive parts sum
    phi = totients(K0+1)
    ks = np.arange(1, K0+1)
    s_ex = sum((phi[k]/k)*(T0 - k*k*gamma)**2 for k in ks if k*k*gamma < T0)
    s_all_ex = sum((T0 - k*k*gamma)**2 for k in ks if k*k*gamma < T0)
    # pair structure: k+k' and determinant for pairs (m2 finite)
    pm = np.isfinite(m2)
    ksum = (k1[pm] + k2[pm]).astype(np.int64)
    # determinant |k j' - k' j|
    j1 = np.rint(k1[pm]*b[pm]); j2 = np.rint(k2[pm]*b[pm])
    det = np.abs(k1[pm]*j2 - k2[pm]*j1).astype(np.int64)
    dets = {int(d): int(c) for d, c in zip(*np.unique(det, return_counts=True))}
    res = dict(gamma=gamma, M=M, T0=T0, K0=K0, rho_over_g13=rho/gamma**(1/3),
               union_over_g13=union/gamma**(1/3), parts_prim_over_g13=parts/gamma**(1/3),
               parts_prim_exact_over_g13=s_ex/gamma**(1/3), parts_all_exact_over_g13=s_all_ex/gamma**(1/3),
               parts_all_grid_over_g13=sum_all.mean()/gamma**(1/3),
               pairs_over_g13=pairs/gamma**(1/3), triples_over_g13=triples/gamma**(1/3),
               identity_check=float(np.abs(f1+f2+f3 - (f2+2*f3) + f3 - f1).max()),
               max_depth_prim=maxdepth, max_depth_all=int(cnt_all.max()),
               frac_depth2=float((cnt>=2).mean()), frac_depth3=float((cnt>=3).mean()),
               min_ksum_pairs=int(ksum.min()) if ksum.size else None, inv_T0=1/T0,
               pred_6pi2_815=(6/math.pi**2)*(8/15)*(1.5**(2/3))**2*1.5**(1/3),
               dets=dets, c_prime=0.6925430942)
    print(json.dumps(res, indent=1)); sys.stdout.flush()
    out[str(gamma)] = res
json.dump(out, open('farey_ie.json','w'), indent=1)
