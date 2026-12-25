import numpy as np, math
def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
def seg_flags(lo, hi, plist):
    """flags[i] = True if lo+i has no prime factor in plist (and lo+i > plist max handled by caller)."""
    f = np.ones(hi-lo, bool)
    for q in plist:
        st = max(q*q, (lo+q-1)//q*q)
        f[st-lo::q] = False
    return f
def cell_K(lo, hi, u, margin=4000):
    """For each prime p in [lo,hi) with next prime < hi+margin: K = #z-rough integers in (p, p'], z = floor(xc^(1/u))."""
    xc = (lo+hi)/2; z = int(xc**(1.0/u))
    P = primes_upto(int((hi+margin)**0.5)+2)
    isp = seg_flags(lo, hi+margin, P)                 # primes in segment (all > sqrt handled: st = q*q)
    rough = seg_flags(lo, hi+margin, P[P <= z])       # z-rough
    pr = np.nonzero(isp)[0]
    cr = np.concatenate([[0], np.cumsum(rough)])
    keep = pr[pr < hi-lo]; nxt = pr[1:len(keep)+1] if len(pr) > len(keep) else None
    if nxt is None or len(nxt) < len(keep): keep = keep[:len(pr)-1]; nxt = pr[1:len(keep)+1]
    K = cr[nxt+1] - cr[keep+1]
    return z, math.log(xc)/math.log(z), K
def s_of_u(u): return 1.0/(1.0+math.log(u-1.0))
def h2(s): return -s*math.log2(s)-(1-s)*math.log2(1-s) if 0 < s < 1 else 0.0
def R_of_u(u): s = s_of_u(u); return h2(s)/s
def loss(K, s): return -(math.log2(s) + (K-1)*math.log2(1-s))
