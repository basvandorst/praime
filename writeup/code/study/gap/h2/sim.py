# Oracle simulation: parity oracle from a segmented sieve (measurement only); queries only at z-rough offsets.
import numpy as np, math, json, sys
def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
lo = int(float(sys.argv[1])); L = 400_000; hi = lo + L
SP = primes_upto(int(hi**0.5)+1)
seg = np.ones(L, bool)
for q in SP:
    st = max(q*q, (lo+q-1)//q*q); seg[st-lo::q] = False
pr = (lo + np.nonzero(seg)[0]).tolist()
cum = np.concatenate([[0], np.cumsum(seg)])
res = {}
for z in (31, 211, 1009, 10007):
    P = [int(l) for l in SP[SP <= z]]
    rough = np.ones(L, bool)
    for l in P:
        st = (lo + l - 1)//l*l; rough[st-lo::l] = False
    Q = 0; wrong = 0; n = 0
    for i in range(len(pr)-1):
        p = pr[i]; b0 = int(cum[p-lo+1]) & 1; d = 0
        while True:
            d += 1
            if not rough[p+d-lo]: continue
            Q += 1
            if (int(cum[p+d-lo+1]) & 1) != b0: break
        if p + d != pr[i+1]: wrong += 1
        n += 1
    R = int(rough[pr[0]-lo+1 : pr[-1]-lo+1].sum())   # z-rough integers in (p_first, p_last]
    res[z] = dict(located=n, queries=Q, mean=Q/n, wrong=wrong, rough_in_span=R, identity_exact=(Q == R))
    print("lo=%d z=%d located=%d mean=%.4f wrong=%d rough=%d identity=%s" % (lo, z, n, Q/n, wrong, R, Q == R))
json.dump(res, open('sim_%d.json' % lo, 'w'), indent=1)
