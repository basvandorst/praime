# F_q[t] short-interval prime counts from the group algebra of G_m = {1 + a_1 t + ... + a_m t^m} (mod t^(m+1)).
# Monic f of degree d, f = t^d + f_{d-1} t^(d-1) + ...: class c(f) = rev(f) mod t^(m+1), a_i = f_{d-i}. Multiplicative.
# index of a class: e = sum a_i q^(i-1); index of a monic f of degree d: sum f_j q^j (j<d).
import numpy as np
def digits(N, q, m):
    e = np.arange(N); D = np.zeros((N, m), dtype=np.int64)
    for i in range(m): D[:, i] = e % q; e //= q
    return D
def table(q, m):
    N = q**m; D = digits(N, q, m)
    T = np.zeros((N, N), dtype=np.int64)
    for i in range(m):               # coefficient a_{i+1} of the product
        c = D[:, i][:, None] + D[:, i][None, :]
        for j in range(i):           # a_{j+1} * b_{i-j}
            c = c + D[:, j][:, None] * D[:, i-1-j][None, :]
        T += (c % q) * q**i
    return T
class GA:
    def __init__(s, q, m):
        s.q, s.m, s.N = q, m, q**m; s.T = table(q, m); s.Tr = s.T.ravel(); s.ops = 0
    def conv(s, A, B):
        s.ops += s.N * s.N
        return np.rint(np.bincount(s.Tr, weights=np.outer(A, B).ravel(), minlength=s.N))
    def A(s, d):                     # sum over monic f of degree d of [c(f)]
        v = np.zeros(s.N)
        if d >= s.m: v[:] = s.q**(d - s.m)
        else: v[np.arange(s.q**d)] = 1.0      # a_1..a_d free, the rest 0
        return v
    def frob(s, v, e):               # push forward under a -> a^e
        P = np.zeros(s.N, dtype=np.int64); base = np.arange(s.N)
        for _ in range(e): P = s.T[P, base]
        return np.bincount(P, weights=v, minlength=s.N)
    def psi(s, n):                   # Psi_j = sum_{deg f = j} Lambda(f)[c(f)], j <= n  (u L'/L in the group algebra)
        Ps = [None]
        for j in range(1, n+1):
            v = j * s.A(j)
            for i in range(1, j): v -= s.conv(Ps[i], s.A(j - i))
            Ps.append(v)
        return Ps
    def pi(s, n):                    # Pi_d = sum over irreducible P of degree d of [c(P)], d | n
        Ps = s.psi(n); Pi = {}
        for d in [d for d in range(1, n+1) if n % d == 0]:
            v = Ps[d].copy()
            for e in [e for e in range(1, d) if d % e == 0]: v -= e * s.frob(Pi[e], d // e)
            Pi[d] = np.rint(v / d)
        return Pi, Ps
def irreducibles(q, N):
    """irr[d] bool array of length q^d over monic f of degree d (index = lower coefficients), by products."""
    comp = [np.zeros(q**d, dtype=bool) for d in range(N+1)]
    for da in range(1, N//2 + 1):
        Da = digits(q**da, q, da)
        for db in range(da, N - da + 1):
            Db = np.concatenate([digits(q**db, q, db), np.ones((q**db, 1), dtype=np.int64)], axis=1)  # with lead
            for ia in range(q**da):
                a = list(Da[ia]) + [1]
                R = np.zeros((q**db, da + db + 1), dtype=np.int64)
                for i, ai in enumerate(a):
                    if ai: R[:, i:i+db+1] += ai * Db
                R %= q
                idx = (R[:, :da+db] * (q ** np.arange(da+db))[None, :]).sum(axis=1)
                comp[da+db][idx] = True
    return [~c for c in comp]
def classes(q, d, m):
    """class index of every monic f of degree d, in index order"""
    D = digits(q**d, q, d); c = np.zeros(q**d, dtype=np.int64)
    for i in range(1, min(d, m) + 1): c += D[:, d - i] * q**(i-1)
    return c
