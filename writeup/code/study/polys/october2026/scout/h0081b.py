import sys, numpy as np
from sympy import isprime
N=int(sys.argv[1]); kind=int(sys.argv[2]); s=1 if kind==1 else -1
L=4*N+4
sv=np.ones(L,dtype=bool); sv[:2]=False
for i in range(2,int(L**0.5)+1):
    if sv[i]: sv[i*i::i]=False
p=np.nonzero(sv[:N])[0]
st=p[sv[2*p+s] & (sv[4*p+3*s] if len(sys.argv)<4 else True)]
print(len(st),"starters <",N, flush=True)
for idx in range(len(st)):
    c=int(st[idx]); q=st[:idx]; t=2*c-q
    pos=np.searchsorted(st,t); pos[pos>=len(st)]=0
    D=c-q[st[pos]==t]
    if len(D)<4: continue
    Ds=set(int(d) for d in D); best=None
    for a in Ds:
        for b in Ds:
            if b<a and a+b in Ds and a-b in Ds and a!=2*b:
                x,y=a,b
                M=[[c+x,c-x-y,c+y],[c-x+y,c,c+x-y],[c-y,c+x+y,c-x]]
                if len(set(t for r in M for t in r))==9: best=M;break
        if best: break
    if best:
        lines=[sum(r) for r in best]+[sum(best[i][j] for i in range(3)) for j in range(3)]+[best[0][0]+best[1][1]+best[2][2],best[0][2]+best[1][1]+best[2][0]]
        ok=all(isprime(t) and isprime(2*t+s) and (len(sys.argv)>3 or isprime(4*t+3*s)) for r in best for t in r)
        print("kind",kind,"center",c,"sum",3*c,best,"lines",set(lines),"verified",ok)
        for k in (1,2): print([[ (2**k)*t+s*(2**k-1) for t in r] for r in best])
        break
