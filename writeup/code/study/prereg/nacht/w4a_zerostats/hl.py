import math, sys
def deg(a): return a.bit_length()-1
def pmod(a,p):
    dp=deg(p)
    while a and deg(a)>=dp: a^=p<<(deg(a)-dp)
    return a
def pmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        b>>=1;a<<=1
    return r
def mu(n):
    r=1;q=2
    while q*q<=n:
        if n%q==0:
            n//=q
            if n%q==0: return 0
            r=-r
        q+=1
    return -r if n>1 else r
def npi(n): return sum(mu(d)*2**(n//d) for d in range(1,n+1) if n%d==0)//n
def irreducibles(maxd):
    pr=[]
    for e in range(1,maxd+1):
        for f in range(1<<e,2<<e):
            if all(pmod(f,p) for p in pr if 2*deg(p)<=e): pr.append(f)
    return pr
C=math.exp(sum(npi(n)*math.log(1-1/(2**n-1)**2) for n in range(2,80)))
def gtable(J):
    n=1<<(J+1)
    g=[1.0]*n
    for Q in irreducibles(J):
        e=deg(Q)
        if e<2: continue
        r=(2**e-1)/(2**e-2)
        for l in range(1,1<<(J-e+1)):
            g[pmul(Q,l)]*=r
    return g
def make(D,mmax=25):
    J=max(mmax-D-1,2)
    g=gtable(J)
    T=0b110
    mult=[pmul(T,l) for l in range(1,1<<(J-1))]
    base={}
    for j in range(2,J+1): base[j]=sum(g[k] for k in mult if deg(k)<=j)
    return g,mult,base
def K_HL(P,tab,mmax=25):
    g,mult,base=tab
    D=deg(P); Phi=2**D-1; out=[]
    rP=(2**D-1)/(2**D-2)
    for m in range(1,mmax+1):
        psi0=sum(e*npi(e) for e in range(1,m+1) if m%e==0)-(D if m%D==0 else 0)
        S2=sum(e*e*npi(e) for e in range(1,m+1) if m%e==0)-(D*D if m%D==0 else 0)
        J=m-D-1
        G=0.0
        if J>=2:
            G=base[J]
            if J>=D:
                for k in mult:
                    if deg(k)<=J and pmod(k,P)==0: G+=g[k]/rP-g[k]
        OD=2**m*4*C*rP*G
        j=m-D
        A1=2**j*(Phi+1)/Phi if j>=2 else 0.0
        out.append((Phi*(S2+OD+2*A1+1)-(psi0+1)**2)/((Phi-1)*2**m))
    return out
def mean_K(D,mmax=25):
    prs=[p for p in irreducibles(D) if deg(p)==D]
    tab=make(D,mmax); acc=[0.0]*mmax
    for P in prs:
        for i,x in enumerate(K_HL(P,tab,mmax)): acc[i]+=x
    return [a/len(prs) for a in acc], len(prs)
if __name__=='__main__':
    D=int(sys.argv[1]); k,n=mean_K(D)
    print('C %.6f nprimes %d'%(C,n))
    print(' '.join('%.4f'%a for a in k))
