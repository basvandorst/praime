import json, cmath, math, sys
from chars import Lzeros
def model(M,NMAX):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M)
    g=len(G); e=ix[1]
    Zs=[]; U=0; Zmax=0
    for ch,al in out:
        if all(x==0 for x in ch): continue
        big=[a/2**.5 for a in al if abs(abs(a)-2**.5)<1e-8]
        U+=len(al)-len(big); Zmax=max(Zmax,len(big))
        Zs.append((ch,big))
    def rk(k):
        r=[0]*g
        for i in range(g):
            a=i
            for _ in range(k-1): a=mul[a][i]
            r[a]+=1
        return r
    R={k:rk(k) for k in range(2,NMAX+1)}
    F={}; Bk={}
    for n in range(2,NMAX+1):
        f=[0.0]*g
        for ch,big in Zs:
            s=sum(b**n for b in big)
            if s==0: continue
            for i in range(g):
                f[i]-=(cmath.exp(-2j*math.pi*val(ch,i))*s).real/g
        bk=[0.0]*g
        for k in range(2,n+1):
            if n%k: continue
            for i in range(g):
                f[i]-=R[k][i]/g*2**(n/k-n/2)
                bk[i]+=R[k][i]*(Zmax+2)*2**(n/(2*k)-n/2)
        F[n]=f; Bk[n]=bk
    Bu={n:2*U/g*2**(-n/2) for n in F}
    return G,F,Bk,Bu
if __name__=='__main__':
    n0,n1,NMAX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    ex=json.load(open(sys.argv[4])) if len(sys.argv)>4 else None
    res={}
    for M in map(int,open('moduli.txt').read().split()):
        G,F,Bk,Bu=model(M,NMAX)
        res[M]=(G,F,Bk,Bu)
        if not ex: continue
        E=ex[str(M)]; g=len(G); stats=[0,0,0,0]; worst=0
        for n in range(n0,n1+1):
            pi=E['pi'][str(n)]
            for i in range(g):
                for j in range(i+1,g):
                    ee=n*(pi[i]-pi[j])/2**(n/2); p=F[n][i]-F[n][j]; B=Bk[n][i]+Bk[n][j]+Bu[n]
                    worst=max(worst,abs(ee-p)/B)
                    if abs(p)<=B: stats[3]+=1
                    elif (p>0)==(ee>0) and ee!=0: stats[0]+=1
                    else: stats[1]+=1
        print(M,g,'correct',stats[0],'wrong',stats[1],'abstain',stats[3],'max|err|/B %.3f'%worst)
