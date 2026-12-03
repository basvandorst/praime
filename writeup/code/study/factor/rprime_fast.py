import math
from math import gcd, isqrt
from collections import Counter, defaultdict
import sys

def rprime_G(N):
    """Efficient re-implementation of study r9.rprime_G: only iterate the valid b-band.
       r' = size of the largest G-bin among consecutive-b Lehman candidates."""
    r = round(N ** (1/3)); sN = math.sqrt(N); Q0, Q1 = sN, 2*sN
    valid = defaultdict(set)
    amax = isqrt(r)
    for a in range(1, amax+1):
        # valid b-band: b>=a, 0.8a<=b<=4.4a, b<=r//a, 16ab>r
        bmin = max(a, math.ceil(0.8*a), (r//(16*a))+1)
        bmax = min(r//a, math.floor(4.4*a))
        if bmax < bmin: continue
        for b in range(bmin, bmax+1):
            if 16*a*b <= r: continue
            if gcd(a,b) != 1: continue
            k = a*b
            x0 = isqrt(4*k*N); x0 += (x0*x0 < 4*k*N)
            disc = (x0+1)**2 - 4*k*N
            if disc < 0: continue
            sq = math.sqrt(disc)
            lo = ((x0+1)-sq)/(2*a); hi = ((x0+1)+sq)/(2*a)
            if hi < Q0 or lo > Q1: continue
            valid[a].add(b)
    byG = defaultdict(list)
    for a, bs in valid.items():
        for b in bs:
            if (b+1) in bs:
                g1 = isqrt(4*a*b*N); g1 += (g1*g1 < 4*a*b*N)
                g2 = isqrt(4*a*(b+1)*N); g2 += (g2*g2 < 4*a*(b+1)*N)
                byG[g2-g1].append((a,b))
    if not byG:
        return 0, 0, (0,0), 0, r, 0.0
    Gbest, cluster = max(byG.items(), key=lambda kv: len(kv[1]))
    rp = len(cluster); cl = sorted(cluster)
    das = [cl[i+1][0]-cl[i][0] for i in range(len(cl)-1)]
    dbs = [cl[i+1][1]-cl[i][1] for i in range(len(cl)-1)]
    stepc = Counter((da,db) for da,db in zip(das,dbs))
    (dq,dp),_ = stepc.most_common(1)[0] if stepc else ((0,0),0)
    a_med = cl[len(cl)//2][0]
    rho = a_med / (N**(1/6))
    p = abs(dp) if dp else 0
    return rp, Gbest, (dq,dp), p, r, rho

if __name__ == "__main__":
    print("%14s %5s %6s %5s %9s %8s %8s %10s" %
          ("N","r'","p","rho","pred_r'","r'/N^1/6","r'/N^1/15","law_ratio"))
    # study went to 1e24; push further. 1e27 ~ 2.7e9 inner steps -> minutes; cap per time budget.
    Ns = [10**18, 10**20, 10**22, 10**24, 10**25, 10**26,
          3*10**24+1, 7*10**25+3, 10**26+37]
    for N in sorted(Ns):
        rp, G, step, p, r, rho = rprime_G(N)
        pred = math.sqrt(2) * (p**2.5) * rho**3 if p else 0
        n16 = N**(1/6); n115 = N**(1/15)
        ratio = rp/pred if pred else 0
        print("%14.2e %5d %6d %5.2f %9.1f %8.3f %8.3f %10.2f" %
              (N, rp, p, rho, pred, rp/n16, rp/n115, ratio))
        sys.stdout.flush()
