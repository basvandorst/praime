import json,sys
from mods import deg, pmod, clmul
from sym import mulm, powm
from engine import gcd
def evalpoly(f,s,m):
    r=0; p=1
    while f:
        if f&1: r^=p
        p=mulm(p,s,m); f>>=1
    return r
def autos(m):
    D=deg(m); out=[]
    for s in range(1<<D):
        if evalpoly(m,s,m)!=0: continue
        img=set(evalpoly(a,s,m) for a in range(1<<D))
        if len(img)==1<<D: out.append(s)
    return out
def candidates(m,G):
    return [(s,y) for s in autos(m) for y in G]
def phi(m,s,y,a,n):
    return mulm(evalpoly(a,s,m),powm(y,n,m),m)
def valid_syms(m,E,n0=12,n1=24):
    G=E['G']; ok=[]
    for s,y in candidates(m,G):
        good=True
        for n in range(n0,n1+1):
            pi=dict(zip(G,E['pi'][str(n)]))
            for a in G:
                b=phi(m,s,y,a,n)
                if pi.get(b)!=pi[a]: good=False; break
            if not good: break
        if good: ok.append((s,y))
    return ok
def orbits(m,G,syms,n):
    par={r:r for r in G}
    def find(x):
        while par[x]!=x: x=par[x]
        return x
    for s,y in syms:
        for a in G:
            u,v=find(a),find(phi(m,s,y,a,n))
            if u!=v: par[u]=v
    orb={}
    for r in G: orb.setdefault(find(r),[]).append(r)
    return sorted(sorted(o) for o in orb.values())
if __name__=='__main__':
    ex=json.load(open('exact30.json')); out={}
    for M in map(int,open('moduli.txt').read().split()):
        E=ex[str(M)]
        S=valid_syms(M,E)
        out[M]=S
        print(M,len(E['G']),'autos',len(autos(M)),'valid syms',len(S),S[:8])
    json.dump(out,open('syms_train.json','w'))
