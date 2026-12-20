from f2 import *
def sqrtpoly(a): return sqrt_(a)
def det(M):
    n=len(M)
    if n==1: return M[0][0]
    r=0
    for j in range(n):
        if M[0][j]:
            sub=[row[:j]+row[j+1:] for row in M[1:]]
            r^=mul(M[0][j],det(sub))
    return r
def resR(A,L):
    n=deg(A)
    if n<=0: return 1
    Lm=mod(L,A)
    cols=[mod(mul(Lm,1<<i),A) for i in range(n)]
    M=[[((cols[j]>>i)&1)^(2 if i==j else 0) for j in range(n)] for i in range(n)]
    return det(M)
def inv_mod(a,m):
    r0,r1,s0,s1=m,mod(a,m),0,1
    while r1:
        qq,r=divmod2(r0,r1)
        r0,r1=r1,r
        s0,s1=s1,s0^mul(qq,s1)
    if r0!=1: return None
    return mod(s0,m)
def powersums(F,J):
    k=deg(F)
    e=[1]+[(F>>(k-i))&1 if i<=k else 0 for i in range(1,J+1)]
    p=[0]*(J+1)
    for j in range(1,J+1):
        s=(j&1)*e[j]
        for i in range(1,j): s^=e[i]&p[j-i]
        p[j]=s
    return p
def vec(F,J,R2):
    k=deg(F)
    bits=[k&1, omega(F)&1]
    p=powersums(F,J)
    bits+= [p[j] for j in range(1,J+1,2)]
    if deg(R2)>0:
        iv=inv_mod(F,R2)
        if iv is None: return None
        g=mod(mul(deriv(F),iv),R2)
        bits+=[(g>>i)&1 for i in range(deg(R2))]
    return bits
def solve(rows):
    piv={}
    for v,b in rows:
        x=0
        for i,t in enumerate(v):
            if t: x|=1<<i
        x|=b<<len(v)
        n=len(v)
        for i in range(n):
            if not (x>>i)&1: continue
            if i in piv: x^=piv[i]
            else:
                piv[i]=x;break
        else:
            if (x>>n)&1: return None
    return piv
def predict(piv,v):
    n=len(v)
    x=0
    for i,t in enumerate(v):
        if t: x|=1<<i
    for i in range(n):
        if (x>>i)&1:
            if i in piv: x^=piv[i]
            else: return None
    return (x>>n)&1
def setup(L):
    A=sqrtpoly(deriv(L))
    R=resR(A,L)
    return A,R,mul(R,R)
