# exact arithmetic in Z[zeta15] (vectors of 8 ints mod Phi15 = x^8-x^7+x^5-x^4+x^3-x+1)
PHI=[1,-1,0,1,-1,1,0,-1,1]  # coeffs low->high
def red(a):
    a=a[:]
    for d in range(len(a)-1,7,-1):
        c=a[d]
        if c:
            for i in range(9): a[d-8+i]-=c*PHI[i]
    a=a[:8]+[0]*(8-len(a[:8]))
    return a
def mul(a,b):
    r=[0]*15
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: r[i+j]+=x*y
    return red(r)
def add(a,b): return [x+y for x,y in zip(a,b)]
def sc(c,a): return [c*x for x in a]
def z(k):
    v=[0]*15; v[k%15]=1; return red(v)
ONE=z(0); ZERO=[0]*8
def conj(a):
    r=[0]*15
    for i,x in enumerate(a): r[(-i)%15]+=x
    return red(r)
M=0b10011
def mulmod(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
        if a&16:a^=M
    return r
def pm(a,m):
    dm=m.bit_length()-1
    while a and a.bit_length()-1>=dm: a^=m<<(a.bit_length()-1-dm)
    return a
LOG={};x=1
for i in range(15): LOG[x]=i; x=mulmod(x,2)
Lc={}
for j in range(15):
    c=[ZERO]*4
    for k in range(4):
        for F in range(1<<k,2<<k):
            r=pm(F,M)
            if r: c[k]=add(c[k],z(j*LOG[r]))
    Lc[j]=c
# exact zeros: 2v = sqrt5 + i sqrt3 ; sqrt5 = 1+2(z5+z5^4), i sqrt3 = 1+2 z3 ; z5=zeta15^3, z3=zeta15^5
s5=add(ONE,sc(2,add(z(3),z(12)))); i3=add(ONE,sc(2,z(5)))
assert mul(s5,s5)==sc(5,ONE) and mul(i3,i3)==sc(-3,ONE)
V2=add(s5,i3)  # 2v
V2b=conj(V2)   # 2 vbar
def expand(r1,r2):  # (1-u)(1-r1 u/2)(1-r2 u/2) times 4 -> coefficient list
    # 4*(1 - (r1+r2)/2 u + r1 r2/4 u^2) = 4 -2(r1+r2)u + r1r2 u^2 ; times (1-u)
    a0=sc(4,ONE); a1=sc(-2,add(r1,r2)); a2=mul(r1,r2)
    return [a0, add(a1,sc(-1,a0)), add(a2,sc(-1,a1)), sc(-1,a2)]
ok=True
claims={1:(mul(V2,z(6)),mul(V2,z(9))), 2:(sc(-1,mul(V2,z(3))),sc(-1,mul(V2,z(12)))), 5:(V2b,sc(-1,V2))}
for j,(r1,r2) in claims.items():
    e=expand(r1,r2); good=all(e[k]==sc(4,Lc[j][k]) for k in range(4)); ok&=good
    print("L(u,chi_%d) = (1-u)(1-w1 u)(1-w2 u) with claimed exact zeros:"%j,good)
for j in range(1,15):
    same=Lc[j]==Lc[(4*j)%15]; ok&=same
print("L(chi_j)=L(chi_4j) for all j:",all(Lc[j]==Lc[(4*j)%15] for j in range(15)))
# exact counts pi(n;a) for all 15 classes via explicit formula
def psi_all(N):
    out={}
    for j in range(15):
        if j==0:
            out[0]=[None]+[sc(2**m-(4 if m%4==0 else 0),ONE) for m in range(1,N+1)]; continue
        c=Lc[j]; p=[ZERO]*(N+1)
        for t in range(1,N+1):
            s=sc(-t,c[t]) if t<=3 else ZERO
            for i in range(1,min(t,4)): s=add(s,sc(-1,mul(c[i],p[t-i])))
            p[t]=s
        out[j]=[None]+[sc(-1,p[m]) for m in range(1,N+1)]
    return out
def mobius(k):
    r=1;p=2
    while p*p<=k:
        if k%p==0:
            k//=p
            if k%p==0: return 0
            r=-r
        p+=1
    return -r if k>1 else r
import sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 400
PS=psi_all(N)
def counts(n):
    npi={}
    for j in range(15):
        s=ZERO
        for k in range(1,n+1):
            if n%k==0:
                mu=mobius(k)
                if mu: s=add(s,sc(mu,PS[(j*k)%15][n//k]))
        npi[j]=s
    res={}
    for a in (5,10):
        s=ZERO
        for j in range(15): s=add(s,mul(z(-j*a),npi[j]))
        assert all(x==0 for x in s[1:]) and s[0]%(15*n)==0, (n,s)
        res[a]=s[0]//(15*n)
    return res
# sieve check for n<=24 written by cnt_golden
bad=0;inh=0;inhok=0
prev={}
for n in range(1,N+1):
    c=counts(n); D=c[5]-c[10]; prev[n]=D
    tie_pred=(n%2==1 and n%10!=5) or n%20==0
    if (D==0)!=tie_pred: bad+=1; print("TIE LAW FAIL n=",n,D)
    if n%20==10:
        inh+=1
        if (D>0)==(prev[n//2]>0) and D!=0: inhok+=1
print("golden tie law exact for n=1..%d: failures %d"%(N,bad))
print("inheritance sign(D(n))=sign(D(n/2)) for n=10 mod 20: %d/%d"%(inhok,inh))
open('golden_D.txt','w').write('\n'.join("%d %d"%(n,prev[n]) for n in range(1,N+1)))
