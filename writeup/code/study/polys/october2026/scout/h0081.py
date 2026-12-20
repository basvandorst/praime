import sys, gmpy2
from sympy import isprime
N=int(sys.argv[1]); kind=int(sys.argv[2])
s=1 if kind==1 else -1
ip=gmpy2.is_prime
st=[p for p in range(2,N) if ip(p) and ip(2*p+s) and ip(4*p+3*s)]
S=set(st); print(len(st),"starters <",N)
for idx,c in enumerate(st):
    D=[c-q for q in st[:idx] if 2*c-q in S]
    Ds=set(D); best=None
    for a in D:
        for b in D:
            if b<a and a+b in Ds and a-b in Ds and a!=2*b:
                x,y=a,b
                M=[[c+x,c-x-y,c+y],[c-x+y,c,c+x-y],[c-y,c+x+y,c-x]]
                v=[t for r in M for t in r]
                if len(set(v))==9: best=M;break
        if best: break
    if best:
        lines=[sum(r) for r in best]+[sum(best[i][j] for i in range(3)) for j in range(3)]+[best[0][0]+best[1][1]+best[2][2],best[0][2]+best[1][1]+best[2][0]]
        ok=all(isprime(t) and isprime(2*t+s) and isprime(4*t+3*s) for r in best for t in r)
        print("kind",kind,"center",c,"sum",3*c,best,"lines",set(lines),"verified",ok)
        for k in (1,2): print([[ (2**k)*t+s*(2**k-1) for t in r] for r in best])
        break
