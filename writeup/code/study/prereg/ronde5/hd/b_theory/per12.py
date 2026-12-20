import sys
from lf import *
import lf
from stab import orbit
def ratapprox2(x,tol=1e-11,qmax=1000):
    fr=Fraction(x).limit_denominator(qmax)
    return fr if abs(float(fr)-x)<tol else None
lf.ratapprox=ratapprox2
def order_t(P):
    x=2; n=1
    while x!=1: x=mulmod(x,2,P); n+=1
    return n
S={}
for l in open("stab12.txt"):
    f=l.split(); S[int(f[0],2)]=f[1]
e=12; ms=[3,5,7,9,15,21]
done=set()
for P in primes(e):
    if P in done: continue
    O=sorted(orbit(P)); done|=set(O)
    rows=[]
    for Q in O:
        log=logtable(Q); cells=[]
        for m in ms:
            rp=lf.ratpairs(zero_angles(Q,log,m))
            if rp: cells.append("m%d:%s"%(m,",".join(str(r) for _,_,r in rp)))
        rows.append((bin(Q)[2:],S[Q],order_t(Q)," ".join(cells)))
    if any(r[3] for r in rows) or any(r[1]!="|S|=1" for r in rows):
        print("ORBIT size",len(O))
        for r in rows: print("  ",*r)
