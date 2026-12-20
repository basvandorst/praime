import json, cmath, math, sys
from chars import Lzeros
def limfun(M):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M); g=len(G)
    r2=[0]*g
    for i in range(g): r2[mul[i][i]]+=1
    zs=[(ch,a/2**.5) for ch,al in out if not all(x==0 for x in ch) for a in al if abs(abs(a)-2**.5)<1e-8]
    def lim(n):
        f=[]
        for i in range(g):
            s=0
            for ch,b in zs: s-=(cmath.exp(-2j*math.pi*val(ch,i))*b**n).real/g
            if n%2==0: s-=r2[i]/g
            f.append(s)
        return f
    return G,lim
if __name__=='__main__':
    ex=json.load(open(sys.argv[1])); n0,n1=int(sys.argv[2]),int(sys.argv[3])
    for M in (8,15,16,17,4,5):
        G,lim=limfun(M); E=ex[str(M)]; ok=bad=0; minlim=9
        for n in range(n0,n1+1):
            L=lim(n); pi=E['pi'][str(n)]
            for i in range(len(G)):
                for j in range(i+1,len(G)):
                    d=L[i]-L[j]
                    if abs(d)<1e-9: continue
                    minlim=min(minlim,abs(d))
                    s=pi[i]-pi[j]
                    if s!=0 and (s>0)==(d>0): ok+=1
                    else: bad+=1; print('  bad',M,n,G[i],G[j],d,s)
        print(M,'ok',ok,'bad',bad,'min |limit| %.4f'%minlim)
