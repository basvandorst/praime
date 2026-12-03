import math, statistics, random
from math import isqrt
from sympy import isprime
import cypari2; pari=cypari2.Pari(); pari.allocatemem(1<<30)

def fdp(N): return N if N%4==1 else 4*N
def cf_period(D):
    a0=isqrt(D)
    if a0*a0==D: return 0,[]
    m,q,a=0,1,a0; qs=[]; L=0
    while True:
        m=a*q-m; q=(D-m*m)//q; a=(a0+m)//q; qs.append(a); L+=1
        if q==1: break
        if L>3_000_000: break
    return L,qs
def gk(qs):
    n=len(qs)
    if n<50: return float('nan')
    from collections import Counter; c=Counter(qs); d=0.0
    for k in range(1,5):
        d=max(d,abs(c.get(k,0)/n-math.log2(1+1/(k*(k+2)))))
    return d

rr=random.Random(99)
def rp(b):
    while True:
        x=rr.getrandbits(b)|(1<<(b-1))|1
        if isprime(x): return x
print(f"{'N':>14} {'R':>11} {'logR/.5logN':>11} {'period':>9} {'period/sqrtN':>12} {'GKdev':>7}")
pts=[]; gks=[]
for bits in (12,13,14,15,16,17,18,19,20):
    N=rp(bits)*rp(bits); D=fdp(N)
    try: R=float(pari.quadregulator(D))
    except Exception: R=float('nan')
    L,qs=cf_period(D); g=gk(qs); gks.append(g); pts.append((N,L))
    lr=math.log(R)/(0.5*math.log(N)) if R==R else float('nan')
    print(f"{N:>14} {R:>11.1f} {lr:>11.3f} {L:>9} {L/math.sqrt(N):>12.3f} {g:>7.3f}")
xs=[math.log(N) for N,L in pts if L>0]; ys=[math.log(L) for N,L in pts if L>0]
n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
c=sum((xs[i]-mx)*(ys[i]-my) for i in range(n))/sum((xs[i]-mx)**2 for i in range(n))
print(f"\nCF period scaling: L(D) ~ N^{c:.3f}  [predict ~0.5 => cycle Theta(sqrt N), SQUFOF=sqrt(L)=N^1/4]")
print(f"Gauss-Kuzmin dev mean = {statistics.mean([g for g in gks if g==g]):.3f} (small => partial quotients max-random => sqrt-BSGS optimal, no theta>1/2)")
