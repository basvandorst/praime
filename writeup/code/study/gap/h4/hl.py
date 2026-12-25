"""Full Hardy-Littlewood conditional gap law at level z (inclusion-exclusion over the in-between
admissible offsets, exact singular-series factors for every prime l > z) and the level-z product law.
Own code; only the level-97 sampler of gap/a1/lib.py is reused for the data-free prediction."""
import numpy as np, math, sys, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/a1')
SMALL = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = False
    return np.flatnonzero(s)
PR = primes_upto(10**5).astype(np.int64)
KMAX = 24
# G[z][k][i] = sum over primes l > z with index >= i of log[(1-(k+1)/l)/(1-1/l)^(k+1)]  (generic factor: all k+1 points distinct mod l)
_G = {}
def gen_tail(z):
    if z in _G: return _G[z]
    P = PR[PR > z].astype(float)
    tab = {}
    # tail beyond 1e5: -C(k+1,2) * sum_{l>1e5} 1/l^2 ~ -C(k+1,2) * 1/(1e5 ln 1e5)
    t2 = 1.0/(1e5*math.log(1e5))
    for k in range(1, KMAX+2):
        v = np.log1p(-(k+1)/P) - (k+1)*np.log1p(-1/P)
        c = np.concatenate([np.cumsum(v[::-1])[::-1], [0.0]]) - math.comb(k+1, 2)*t2
        tab[k] = c
    _G[z] = (P.astype(np.int64), tab)
    return _G[z]
def mert(z): return float(np.prod([l/(l-1) for l in SMALL if l <= z]))
def cz(z):
    P = PR[PR > z].astype(float)
    return float(np.exp(np.sum(np.log1p(-1/(P-1)**2))) ) * math.exp(-1.0/(1e5*math.log(1e5)))
def fz(d, z):
    f = 1.0
    for l in PR[(PR > z) & (PR <= d)]:
        if d % l == 0: f *= (l-1)/(l-2)
    return f
def admissible(n, d, z):
    """offsets t in (0,d) with gcd(n+t, z#) = 1 (n stands for p)"""
    t = np.arange(1, d)
    ok = np.ones(len(t), bool)
    for l in SMALL:
        if l <= z: ok &= (n + t) % l != 0
    return t[ok]
def product_law(n, d, z):
    m = mert(z); c = cz(z); L = math.log(n)
    B = admissible(n, d, z)
    q = lambda t: min(0.999, m*c*fz(int(t), z)/L)
    P = q(d)
    for t in B: P *= 1 - q(t)
    return P, len(B)
_subsets = {}
def subsets(b):
    if b not in _subsets:
        idx = np.arange(1 << b, dtype=np.int64)
        _subsets[b] = ((idx[:, None] >> np.arange(b)) & 1).astype(bool)
    return _subsets[b]
def hl_law(n, d, z, cap=20):
    """P_HL(g = d | p = n mod z#, ln n): sum_T (-1)^|T| (m_z/ln n)^(|T|+1) prod_{l>z} (1-nu_l/l)/(1-1/l)^(|T|+2).
    Returns (P, |B|, exact_flag)."""
    B = admissible(n, d, z); b = len(B)
    if b > cap:
        return product_law(n, d, z)[0], b, False
    Pl, tab = gen_tail(z)
    L = math.log(n); m = mert(z)
    S = subsets(b)                       # (2^b, b)
    k = S.sum(1) + 1                     # number of extra points (T plus d)
    pos = np.concatenate([[0], B, [d]])  # all positions; 0 and d always in
    logf = np.zeros(len(S))
    # primes l in (z, d]: nu depends on T
    small_l = Pl[Pl <= d]
    i0 = len(small_l)                    # generic tail starts at index i0 (primes > d)
    for l in small_l:
        r = pos % l
        pres = np.zeros((len(S), l), bool)
        pres[:, r[0]] = True; pres[:, r[-1]] = True
        for j in range(b):
            pres[:, r[j+1]] |= S[:, j]
        nu = pres.sum(1)
        logf += np.log1p(-nu/l) - (k+1)*np.log1p(-1/l)
    for kk in np.unique(k):
        logf[k == kk] += tab[int(kk)][i0]
    sign = np.where((k-1) % 2 == 0, 1.0, -1.0)
    P = float(np.sum(sign * (m/L)**k * np.exp(logf)))
    return P, b, True
def pairwise_law(n, d, z, cap=20):
    """HL law with every genuine k-point correlation dropped: sum_T (-1)^|T| q_d prod_{t in T} q_t prod_{pairs in T+{d}} cf(diff).
    Differs from the exact HL law only by the 3-point and higher deltas (O(sum_{l>z} 1/l^3) per prime)."""
    m = mert(z); c = cz(z); L = math.log(n)
    B = admissible(n, d, z); b = len(B)
    if b > cap: return product_law(n, d, z)[0]
    q = lambda t: min(0.999, m*c*fz(int(t), z)/L)
    pos = np.concatenate([B, [d]]); qs = np.array([q(t) for t in pos])
    cf = np.ones((b+1, b+1))
    for i in range(b+1):
        for j in range(i+1, b+1): cf[i, j] = cf[j, i] = c*fz(int(pos[j]-pos[i]), z)
    S = subsets(b); k = S.sum(1)
    sign = np.where(k % 2 == 0, 1.0, -1.0)
    Sd = np.concatenate([S, np.ones((len(S), 1), bool)], 1)
    lq = np.log(qs); lcf = np.log(cf)
    val = sign*np.exp(Sd @ lq)
    pairterm = np.zeros(len(S))
    for i in range(b+1):
        for j in range(i+1, b+1): pairterm += (Sd[:, i] & Sd[:, j])*lcf[i, j]
    return float(np.sum(val*np.exp(pairterm)))
def first_order(n, d, z):
    """product law times (1 - sum_t q(t) (c f(d-t) - 1)/(1-q(t))): the leading in-between pair correction"""
    m = mert(z); c = cz(z); L = math.log(n)
    B = admissible(n, d, z)
    q = lambda t: min(0.999, m*c*fz(int(t), z)/L)
    P = q(d); corr = 0.0
    for t in B:
        P *= 1 - q(t); corr += q(t)*(c*fz(int(d-t), z) - 1)/(1 - q(t))
    return P*(1 - corr)
def cell_primes(a, b):
    hi = b + 2000
    base = primes_upto(int(hi**.5)+1)
    s = np.ones(hi-a, bool)
    for l in base:
        st = max(l*l, (a+l-1)//l*l); s[st-a::l] = False
    P = np.flatnonzero(s) + a
    n = int(np.sum(P < b))
    return P[:n].astype(np.int64), (P[1:n+1]-P[:n]).astype(np.int64)
