import cmath, math
from fractions import Fraction
from chars import Lzeros
def lll(B, delta=0.75):
    B=[list(map(float,b)) for b in B]; n=len(B)
    def dot(u,v): return sum(x*y for x,y in zip(u,v))
    def gso():
        Bs=[]; mu=[[0.0]*n for _ in range(n)]
        for i in range(n):
            v=B[i][:]
            for j in range(i):
                mu[i][j]=dot(B[i],Bs[j])/dot(Bs[j],Bs[j])
                v=[a-mu[i][j]*b for a,b in zip(v,Bs[j])]
            Bs.append(v)
        return Bs,mu
    Bs,mu=gso(); k=1
    while k<n:
        for j in range(k-1,-1,-1):
            q=round(mu[k][j])
            if q:
                B[k]=[a-q*b for a,b in zip(B[k],B[j])]
                Bs,mu=gso()
        if dot(Bs[k],Bs[k])>=(delta-mu[k][k-1]**2)*dot(Bs[k-1],Bs[k-1]): k+=1
        else:
            B[k],B[k-1]=B[k-1],B[k]; Bs,mu=gso(); k=max(k-1,1)
    return B
def analyse(M,T):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M)
    angs=[]
    for ch,al in out:
        if all(x==0 for x in ch): continue
        for a in al:
            if abs(abs(a)-2**.5)<1e-8: angs.append(cmath.phase(a)/(2*math.pi)%1)
    if not angs: return 0,0,[]
    red=[]
    for a in angs:
        r=(a*T)%1
        if min(abs(r),abs(r-1))<1e-8: continue
        if any(min(abs(r-x)%1,1-abs(r-x)%1)<1e-8 or min(abs(r+x)%1,1-abs(r+x)%1)<1e-8 for x in red): continue
        red.append(r)
    k=len(red)
    if k==0: return len(angs),0,[]
    C=1e11
    rows=[[1 if i==j else 0 for j in range(k)]+[0]+[C*red[i]] for i in range(k)]
    rows.append([0]*k+[1]+[C])
    L=lll(rows)
    rels=[r for r in L if abs(r[-1])<1e-2*C*1e-6 and max(abs(x) for x in r[:k])<=50]
    return len(angs),k-len(rels),red
if __name__=='__main__':
    import sys
    for M in map(int,sys.argv[1:]):
        D=M.bit_length()-1
        for T in (2*((1<<D)-1)*4*3*5*7,):
            n,rank,red=analyse(M,T)
            print(M,'zeros',n,'T',T,'distinct reduced',len(red),'rank',rank,['%.6f'%x for x in red][:8])
