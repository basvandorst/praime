from sympy import primerange
import sys
LIM=10**int(sys.argv[1])
DF={1:{},2:{2:1},3:{3:1},4:{2:2},6:{2:1,3:1},7:{7:1},8:{2:3},9:{3:2}}
def phi(f):
    r=1
    for p,e in f.items():
        if e>0: r*=(p-1)*p**(e-1)
    return r
def check(n,f):
    s=str(n)
    if '0' in s or '5' in s: return False
    tot=0
    for ch in s:
        d=int(ch); g=dict(f)
        for p,e in DF[d].items():
            if g.get(p,0)<e: return False
            g[p]-=e
        tot+=phi(g)
        if tot>n: return False
    return tot==n
res=set()
extra=[None]+[p for p in primerange(11,3000)]
for p in extra:
    pe=1;e=0
    while pe<=LIM:
        a2=1;a=0
        while pe*a2<=LIM:
            b3=1;b=0
            while pe*a2*b3<=LIM:
                c7=1;c=0
                while pe*a2*b3*c7<=LIM:
                    n=pe*a2*b3*c7
                    f={2:a,3:b,7:c}
                    if p: f[p]=e
                    if check(n,f): res.add(n)
                    c7*=7;c+=1
                b3*=3;b+=1
            a2*=2;a+=1
        if p is None: break
        pe*=p;e+=1
print(sorted(res))
