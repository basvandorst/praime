import random, sys
from collections import defaultdict
N=16
def pmul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
    return r
def pmod(a,m):
    dm=m.bit_length()-1
    while a and a.bit_length()-1>=dm: a^=m<<(a.bit_length()-1-dm)
    return a
MOD=None
for c in range(1<<N|1,1<<(N+1),2):
    x=2;ok=True;y=x
    for i in range(1,N):
        y=pmod(pmul(y,y),c)
        if i<N and pmod(y^2,c)==0 and i<N: ok=False;break
    if not ok: continue
    y=pmod(pmul(y,y),c)
    if y!=2: continue
    # check gcd with x^(2^(N/p)) - x for p=2
    z=2
    for i in range(N//2): z=pmod(pmul(z,z),c)
    if z==2: continue
    MOD=c;break
Q=1<<N
# log tables with a primitive element
def mulm(a,b): return pmod(pmul(a,b),MOD)
g=None
for cand in range(2,50):
    x=1;seen=0
    o=None
    for p in (3,5,17,257):
        e=(Q-1)//p; r=1;bb=cand;ee=e
        while ee:
            if ee&1:r=mulm(r,bb)
            bb=mulm(bb,bb);ee>>=1
        if r==1: break
    else:
        g=cand;break
EXP=[0]*(2*Q);LOG=[0]*Q
x=1
for i in range(Q-1):
    EXP[i]=x;LOG[x]=i;x=mulm(x,g)
for i in range(Q-1,2*Q):EXP[i]=EXP[i-(Q-1)]
def M(a,b): return 0 if a==0 or b==0 else EXP[LOG[a]+LOG[b]]
def I(a): return EXP[(Q-1-LOG[a])%(Q-1)]
def tr(a,m):
    s=0;y=a
    for i in range(m): s^=y; y=M(y,y)
    return s
def beta(roots):
    b=0
    for i in range(len(roots)):
        for j in range(i+1,len(roots)):
            s=roots[i]^roots[j]; b^=M(M(roots[i],roots[j]),I(M(s,s)))
    return b
def polyeval(coeffs,x):  # coeffs over F2 as int bits
    r=0
    for i in range(coeffs.bit_length()-1,-1,-1):
        r=M(r,x)
        if coeffs>>i&1: r^=1
    return r
fails=0;checks=0
# (1) Berlekamp lemma over F2: products of distinct irreducibles with degree | 16
def irreducibles(d):
    out=[]
    for f in range(1<<d,2<<d):
        ok=True
        for p in range(2,1<<(d//2+1)):
            if p.bit_length()-1>=1 and p.bit_length()-1<=d//2 and pmod(f,p)==0: ok=False;break
        if ok: out.append(f)
    return out
irr={d:irreducibles(d) for d in (1,2,4,8)}
random.seed(1)
allp=[(d,p) for d in irr for p in irr[d]]
for trial in range(400):
    k=random.randint(1,5); S=random.sample(allp,k)
    n=sum(d for d,p in S)
    if n>14: continue
    roots=[x for x in range(Q) if any(polyeval(p,x)==0 for d,p in S)]
    assert len(roots)==n
    b=beta(roots); checks+=1
    if b not in (0,1) or b!=(n-k)%2: fails+=1; print("BERL FAIL",S,b)
print("Berlekamp lemma over F2 (factor degrees in {1,2,4,8}):",checks,"checks",fails,"fails")
# (2) B(alpha)=beta(L(x)-alpha) is b0+b1*alpha for L=A^2+t
def lam_small(f):
    # parity of number of irreducible factors with multiplicity, trial division
    n=0;p=2
    while f.bit_length()>1:
        if pmod(f,p)==0:
            q=0;a=f;dp=p.bit_length()-1
            while a and a.bit_length()-1>=dp:
                s=a.bit_length()-1-dp;q|=1<<s;a^=p<<s
            f=q;n+=1
        else: p+=1
    return -1 if n%2 else 1
random.seed(2)
Ls=[]
for da in (2,3,4):
    for t in range(6):
        A=(1<<da)|random.randrange(1<<da)
        Ls.append(pmul(A,A)^2)
for L in Ls:
    d=L.bit_length()-1
    fib=defaultdict(list)
    for x in range(Q): fib[polyeval(L,x)].append(x)
    vals=set();cnt=0;bad=0
    lL=lam_small(L);lL1=lam_small(L^1)
    b0=0 if lL==1 else 1; b1=(0 if lL1==1 else 1)^b0
    for a,rs in fib.items():
        if len(rs)==d:
            B=beta(rs);cnt+=1
            if B!=(b0 ^ (a if b1 else 0)): bad+=1
    checks+=cnt;fails+=bad
    print("L=%s d=%d split fibres=%d  beta==b0+b1*alpha (b0=%d,b1=%d) violations=%d"%(bin(L)[2:],d,cnt,b0,b1,bad))
print("TOTAL",checks,fails)
