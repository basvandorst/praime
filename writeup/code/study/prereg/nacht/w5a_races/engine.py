import sys, json
from mods import deg, pmod, clmul
def gcd(a,b):
    while b: a,b=b,pmod(a,b)
    return a
def group(M):
    D=deg(M)
    G=[r for r in range(1,1<<D) if gcd(M,r)==1]
    ix={r:i for i,r in enumerate(G)}
    mul=[[ix[pmod(clmul(a,b),M)] for b in G] for a in G]
    return D,G,ix,mul
def gmul(x,y,mul,n):
    z=[0]*n
    for i,a in enumerate(x):
        if a:
            row=mul[i]
            for j,b in enumerate(y):
                if b: z[row[j]]+=a*b
    return z
def counts(M,NMAX):
    D,G,ix,mul=group(M); g=len(G); e=ix[1]
    P=[[0]*g for _ in range(D)]
    for r in G: P[deg(r)][ix[r]]+=1
    Q=[[0]*g for _ in range(D+1)]
    for k in range(D):
        for i in range(g):
            Q[k][i]+=P[k][i]; Q[k+1][i]-=2*P[k][i]
    for i in range(g): Q[D][i]+=1
    S=[None]*(NMAX+1)
    for n in range(1,NMAX+1):
        s=[n*c for c in Q[n]] if n<=D else [0]*g
        for j in range(1,min(n-1,D)+1):
            t=gmul(Q[j],S[n-j],mul,g)
            for i in range(g): s[i]-=t[i]
        S[n]=s
    pw={}
    pi={}
    for n in range(1,NMAX+1):
        psi=S[n][:]; psi[e]+=2**n
        for k in range(2,n+1):
            if n%k: continue
            m=n//k
            if k not in pw: pw[k]=[0]*g
            for i in range(g):
                c=pi[m][i]
                if c:
                    a=i
                    for _ in range(k-1): a=mul[a][i]
                    psi[a]-=m*c
        for i in range(g): assert psi[i]%n==0,(M,n)
        pi[n]=[x//n for x in psi]
    return G,pi
if __name__=='__main__':
    NMAX=int(sys.argv[1])
    out={}
    for M in map(int,open('moduli.txt').read().split()):
        G,pi=counts(M,NMAX)
        out[M]={'G':G,'pi':{n:pi[n] for n in pi}}
        print(M,len(G),file=sys.stderr)
    json.dump(out,open(sys.argv[2],'w'))
