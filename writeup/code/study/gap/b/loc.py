# Oracle-model locator: next prime after p from counts pi(y)-pi(p) mod m only.
# Oracle simulated from a sieve (measurement of query counts, not a cost claim).
import numpy as np, sys, math
D = {2:2,3:6,4:8,5:12,6:16,7:20,8:26,9:30,10:32,11:36,12:42,13:48}  # narrowest admissible k-tuple diameters
def sieve_seg(lo, hi):
    n = int(hi**0.5)+1
    s = np.ones(n+1, bool); s[:2]=False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i]=False
    seg = np.ones(hi-lo, bool)
    for q in np.nonzero(s)[0]:
        st = max(q*q, (lo+q-1)//q*q); seg[st-lo::q]=False
    return seg
lo = int(float(sys.argv[1])); L = 400000
seg = sieve_seg(lo, lo+L); cum = np.concatenate([[0], np.cumsum(seg)])  # cum[i] = #primes in [lo, lo+i)
pr = lo + np.nonzero(seg)[0]
def run(m):
    nq = []; ok = True
    for i in range(len(pr)-1000):
        p = int(pr[i]); q = 0
        def cnt(y):  # oracle: (pi(y)-pi(p)) mod m ; m=0 means exact
            c = int(cum[y-lo+1] - cum[p-lo+1]); return c if m == 0 else c % m
        if m == 0:
            # exact count: gallop then bisect
            h = 2
            while True:
                q += 1
                if cnt(p+h) > 0: break
                h *= 2
            a, b = p + h//2 if h > 2 else p, p + h
        else:
            a = p; h = D[m]   # any window (a, a+D(m)] holds fewer than m primes (it would need an m-tuple of diameter < D(m))
            while True:
                q += 1
                if cnt(a+h) != 0: break
                a += h
            b = a + h
        while b - a > 1:   # invariant: count(a)==0, count(b)!=0, fewer than m primes in (a,b]
            mid = (a+b)//2; q += 1
            if cnt(mid) != 0: b = mid
            else: a = mid
        if b != int(pr[i+1]): ok = False
        nq.append(q)
    return ok, np.mean(nq), np.max(nq)
g = np.diff(pr[:len(pr)-999]); print("x0",lo,"primes",len(g),"mean gap %.2f"%g.mean())
for m in (2,3,4,6,12,0):
    ok, mean, mx = run(m)
    pred = (g.mean()/D[m] + math.log2(D[m])) if m else float('nan')
    print("m=%2d all correct=%s mean queries %.2f max %d (rough g/D+log2 D = %.2f)"%(m, ok, mean, mx, pred))
