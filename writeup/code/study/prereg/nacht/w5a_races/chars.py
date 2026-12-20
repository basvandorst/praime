import cmath, math
from engine import group
from mods import deg
def basis(G,ix,mul):
    g=len(G); e=ix[1]
    def order(i):
        k=1; a=i
        while a!=e: a=mul[a][i]; k+=1
        return k
    H={e:()}; gens=[]
    while len(H)<g:
        best=None
        for i in range(g):
            o=order(i); a=e; ok=True; pts=[]
            for k in range(o):
                if k and a in H: ok=False; break
                a=mul[a][i]
            if ok and (best is None or o>best[1]): best=(i,o)
        i,o=best; gens.append(best)
        newH={}
        for h,v in H.items():
            a=h
            for k in range(o):
                newH[a]=v+(k,); a=mul[a][i]
        H=newH
    return gens,H
def characters(M):
    D,G,ix,mul=group(M)
    gens,H=basis(G,ix,mul)
    assert len(H)==len(G)
    ords=[o for _,o in gens]
    chars=[]
    def rec(k,acc):
        if k==len(ords): chars.append(tuple(acc)); return
        for j in range(ords[k]): rec(k+1,acc+[j])
    rec(0,[])
    def val(ch,i):
        v=H[i]; return sum(ch[k]*v[k]/ords[k] for k in range(len(ords)))%1.0
    return D,G,ix,mul,ords,chars,val
def roots(c):
    while len(c)>1 and abs(c[-1])<1e-12: c=c[:-1]
    d=len(c)-1
    if d==0: return []
    z=[0.9*cmath.exp(1j*(0.4+2*math.pi*k/d)) for k in range(d)]
    for it in range(5000):
        mv=0
        for k in range(d):
            pv=c[d]
            for i in range(d-1,-1,-1): pv=pv*z[k]+c[i]
            den=c[d]
            for j in range(d):
                if j!=k: den*=(z[k]-z[j])
            dz=pv/den; z[k]-=dz; mv=max(mv,abs(dz))
        if mv<1e-15: break
    return z
def Lzeros(M):
    D,G,ix,mul,ords,chars,val=characters(M)
    out=[]
    for ch in chars:
        c=[0j]*D
        for i,r in enumerate(G): c[deg(r)]+=cmath.exp(2j*math.pi*val(ch,i))
        al=[1/z for z in roots(c)]
        out.append((ch,al))
    return D,G,ix,mul,ords,chars,val,out
def torsion(z,Mmax=2000,tol=1e-9):
    w=z/abs(z)
    a=1+0j
    for m in range(1,Mmax+1):
        a*=w
        if abs(a-1)<tol: return m
    return 0
if __name__=='__main__':
    import sys
    for M in map(int,open('moduli.txt').read().split()):
        D,G,ix,mul,ords,chars,val,out=Lzeros(M)
        tors=[];free=0;one=0
        for ch,al in out:
            if all(x==0 for x in ch): continue
            for a in al:
                if abs(abs(a)-1)<1e-8: one+=1; continue
                assert abs(abs(a)-2**.5)<1e-8,(M,ch,a)
                t=torsion(a)
                if t: tors.append(t)
                else: free+=1
        print(M,'deg',D,'|G|',len(G),'ords',ords,'unit-zeros',one,'sqrt2-zeros torsion',len(tors),'orders',sorted(set(tors)),'non-torsion',free)
