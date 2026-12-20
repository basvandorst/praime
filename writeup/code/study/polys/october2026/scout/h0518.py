import subprocess, sys, gmpy2
from sympy import primerange
def emirp(p):
    r=int(str(p)[::-1]); return r!=p and gmpy2.is_prime(r)
def nth(idx):
    out=subprocess.run(["nice","-n","19","./h0518_nth"],input="\n".join(map(str,idx)),capture_output=True,text=True).stdout
    return {int(a):int(b) for a,b in (l.split() for l in out.split("\n") if l)}
X=int(sys.argv[1]); maxlev=int(sys.argv[2])
chains=[[p] for p in primerange(2,X) if emirp(p)]
for lev in range(2,maxlev+1):
    m=nth(sorted({c[-1] for c in chains}))
    nxt=[]
    for c in chains:
        q=m[c[-1]]
        if emirp(q): nxt.append(c+[q])
        else: print("exact",len(c),c[0],c[-1]) if len(c)>=4 else None
    chains=nxt; print("level",lev,"alive",len(chains),"min",chains[0] if chains else None,flush=True)
for c in chains: print("C",*c)
