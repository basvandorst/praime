import numpy as np, gmpy2, math, sympy
def v_even(x): return 2*np.exp(-np.pi*x*x)*(2*np.pi*x*x-0.5)
def v_odd(x):  return 2*x*np.exp(-np.pi*x*x)*(2*np.pi*x*x-1.5)
def vN(N): return v_even if N % 4 == 1 else v_odd
def w_of(v, x, M=80):
    m = np.arange(1, M+1, dtype=float)[:, None]
    return v(m*m*x[None, :]).sum(axis=0)
def chi_arr(N, K):
    k = np.arange(1, K+1)
    return np.array([int(gmpy2.jacobi(int(j), N)) for j in range(1, K+1)], dtype=np.int8), k
_sq = {}
def sqfree_mask(K):
    if K in _sq: return _sq[K]
    m = np.ones(K+1, dtype=bool)
    for p in sympy.primerange(2, math.isqrt(K)+1): m[p*p::p*p] = False
    _sq[K] = m[1:]; return m[1:]
def hs_of(N, lim):
    hs = {1}
    for p in sympy.factorint(N):
        for h in list(hs):
            hh = h*p
            while hh <= lim: hs.add(hh); hh *= p
    for p in sympy.factorint(N):
        for h in list(hs):
            hh = h*p
            while hh <= lim: hs.add(hh); hh *= p
    return sorted(hs)
def T_and_parts(N, K=None):
    v = vN(N); y = math.sqrt(N)
    if K is None: K = int(6*y)+50
    chi, k = chi_arr(N, K); sq = sqfree_mask(K)
    T = float(np.sum((chi*w_of(v, k/y))[sq]))
    V0 = float(np.sum(chi*v(k/y)))
    return T, V0, chi, k, v, y
