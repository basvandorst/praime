import cmath, math
from lf import *
def gauss_angles(k,m,P=None):
    if P is None: P=primes(k)[0]
    log=logtable(P); N=(1<<k)-1; s=N//m
    out={}
    for j in range(1,m):
        g=0
        for x in range(1,1<<k):
            tr=0; y=x
            for _ in range(k): tr^=y; y=mulmod(y,y,P)
            g+=(-1)**tr*cmath.exp(2j*math.pi*(log[x]*s*j%N)/N)
        out[j]=(abs(g),(cmath.phase(g)/(2*math.pi))%1)
    return out
if __name__=="__main__":
    for k,m in ((2,3),(3,7),(4,15),(4,5),(4,3)):
        print(k,m,{j:"%.3f %.5f"%v for j,v in gauss_angles(k,m).items()})
