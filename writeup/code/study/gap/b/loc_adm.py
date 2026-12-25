# Oracle-model: parity queries only at admissible offsets (gcd(p+d, z#)=1). Measurement via sieve oracle.
import numpy as np, sys, math
def sieve_seg(lo, hi):
    n = int(hi**0.5)+1; s = np.ones(n+1, bool); s[:2]=False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i]=False
    seg = np.ones(hi-lo, bool)
    for q in np.nonzero(s)[0]:
        st = max(q*q, (lo+q-1)//q*q); seg[st-lo::q]=False
    return seg
lo = int(float(sys.argv[1])); L = 400000
seg = sieve_seg(lo, lo+L); cum = np.concatenate([[0], np.cumsum(seg)]); pr = lo + np.nonzero(seg)[0]
small = [2,3,5,7,11,13,17,19,23,29,31]
for z in (2, 7, 31):
    P = [l for l in small if l <= z]; M = math.prod(P)
    nq = []; ok = True
    for i in range(len(pr)-1000):
        p = int(pr[i]); q = 0; r = p % M; d = 0
        b0 = int(cum[p-lo+1]) & 1
        while True:
            d += 1
            if any((r + d) % l == 0 for l in P): continue
            q += 1
            if (int(cum[p+d-lo+1]) & 1) != b0: break
        if p + d != int(pr[i+1]): ok = False
        nq.append(q)
    g = np.diff(pr[:len(pr)-999]).mean()
    print("x0=%g z=%2d correct=%s queries/prime mean %.2f max %d  (g/2 = %.2f; predicted g*prod(1-1/l) = %.2f)" % (lo, z, ok, np.mean(nq), max(nq), g/2, g*math.prod(1-1/l for l in P)))
