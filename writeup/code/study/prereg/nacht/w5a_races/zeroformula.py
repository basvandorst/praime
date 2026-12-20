import json, cmath, math, sys
from chars import Lzeros
from mods import deg
from engine import gcd
def primefactors(m):
    out=[]; f=2
    while m>1 and f<=m:
        if deg(f)>=1:
            from mods import pmod
            while m>1 and pmod(m,f)==0:
                q=0; mm=m
                from mods import clmul
                if f not in out: out.append(f)
                r=m; quo=0
                while r and deg(r)>=deg(f):
                    sh=deg(r)-deg(f); quo^=1<<sh; r^=f<<sh
                m=quo
        f+=1
    return out
def lower_counts(fn):
    low={}
    for line in open(fn):
        p=line.split()
        if p[0]=='M': low.setdefault(p[2],{})[int(p[1])]=list(map(int,p[3:]))
    return low
def predict(M,ns,low):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M); g=len(G)
    ps=primefactors(M)
    res={}
    for n in ns:
        psi0=2**n-sum(deg(P) for P in ps if n%deg(P)==0)
        tot=[psi0/g]*g
        for ch,al in out:
            if all(x==0 for x in ch): continue
            s=-sum(a**n for a in al)
            for i in range(g): tot[i]+=(cmath.exp(-2j*math.pi*val(ch,i))*s).real/g
        for k in range(2,n+1):
            if n%k: continue
            m=n//k
            for i in range(g):
                a=i
                for _ in range(k-1): a=mul[a][i]
                c=low[str(M)][m][G[i]] if m in low[str(M)] else None
                if m==1: c=1 if deg(G[i])==1 else 0
                tot[a]-=m*c
        pr=[t/n for t in tot]
        res[n]=pr
    return G,res
if __name__=='__main__':
    low=lower_counts('sieve_train.txt')
    gr=json.load(open('exact32_pred.json'))
    out={}; worst=0; disagree=0
    for M in map(int,open('moduli.txt').read().split()):
        G,res=predict(M,range(25,33),low)
        out[M]={}
        for n,pr in res.items():
            r=[round(x) for x in pr]; worst=max(worst,max(abs(x-round(x)) for x in pr))
            out[M][n]=r
            if r!=gr[str(M)]['pi'][str(n)]: disagree+=1
    json.dump(out,open('PRED_1b.json','w'))
    print('max distance to integer',worst,'disagreements with group ring',disagree)
