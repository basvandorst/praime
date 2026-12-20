import sys,json
from lib import clmul
def classes(m):
    return 1<<m
def cls_of(f,d,m):
    r=0
    for i in range(m+1):
        j=d-i
        if j<0: break
        if f>>j&1: r|=1<<i
    return r>>1
def run(m,nmax):
    G=1<<m; mask=(1<<(m+1))-1
    tab=[[0]*G for _ in range(G)]
    for a in range(G):
        for b in range(G):
            tab[a][b]=(clmul((a<<1)|1,(b<<1)|1)&mask)>>1
    Z=[]
    for d in range(m+1):
        v=[0]*G
        for low in range(1<<d):
            v[cls_of((1<<d)|low,d,m)]+=1
        Z.append(v)
    R=[[0]*G]; R[0][0]=1
    for n in range(1,nmax+1):
        acc=[0]*G
        for k in range(1,n+1):
            X=R[n-k]
            if k<=m:
                Zk=Z[k]
                for a in range(G):
                    za=Zk[a]
                    if not za: continue
                    row=tab[a]
                    for b in range(G):
                        xb=X[b]
                        if xb: acc[row[b]]+=za*xb
            else:
                s=sum(X)*(1<<(k-m))
                if s:
                    for c in range(G): acc[c]+=s
        R.append([-x for x in acc])
    return R
if __name__=='__main__':
    nmax=int(sys.argv[1]); out={}
    for m in range(1,int(sys.argv[2])+1):
        R=run(m,nmax)
        out[m]={n:sum(x*x for x in R[n]) for n in range(m,nmax+1)}
        print(m,{n:round(out[m][n]/2**(n-1),4) for n in range(max(m,nmax-6),nmax+1)},flush=True)
    json.dump({str(m):{str(n):v for n,v in d.items()} for m,d in out.items()},open(sys.argv[3],'w'))
