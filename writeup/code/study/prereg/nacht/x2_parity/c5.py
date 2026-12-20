import random, itertools
from gf import *
def pdet(K,M):
    n=len(M)
    if n==1: return M[0][0]
    r=[]
    for j in range(n):
        if M[0][j]:
            sub=[row[:j]+row[j+1:] for row in M[1:]]
            r=padd(r,pmul(K,M[0][j],pdet(K,sub)))
    return r
def sqrtpoly(K,f):
    return trim([K.sqrt[f[i]] for i in range(0,len(f),2)])
def resR(K,A,L):
    n=len(A)-1
    if n<=0: return [1]
    Am=monic(K,A)
    Lm=pmod(K,L,Am)
    cols=[pmod(K,pmul(K,Lm,[0]*i+[1]),Am) for i in range(n)]
    M=[[trim([(cols[j][i] if i<len(cols[j]) else 0)]+([1] if i==j else [])) for j in range(n)] for i in range(n)]
    return monic(K,pdet(K,M))
def inv_mod(K,a,m):
    r0,r1,s0,s1=m,pmod(K,a,m),[],[1]
    while r1:
        qq,r=pdivmod(K,r0,r1)
        r0,r1=r1,r
        s0,s1=s1,padd(s0,pmul(K,qq,s1))
    if len(r0)!=1: return None
    c=K.inv[r0[0]]
    return pmod(K,[K.mul[c][x] for x in s0],m)
def bits(K,x): return [(x>>i)&1 for i in range(K.r)]
def vec(K,F,M):
    F=monic(K,F);k=len(F)-1
    v=[k&1, omega(K,F)&1]+bits(K,F[k-1] if k>=1 else 0)
    if len(M)>1:
        iv=inv_mod(K,F,M)
        if iv is None: return None
        g=pmod(K,pmul(K,deriv(F),iv),M)
        for i in range(len(M)-1): v+=bits(K,g[i] if i<len(g) else 0)
    return v
def setup(K,L,mode):
    A=sqrtpoly(K,deriv(L))
    R=resR(K,A,L)
    if mode=='R': M=R
    elif mode=='R2': M=pmul(K,R,R)
    else:
        rad=pdivmod(K,R,pgcd(K,R,deriv(R)))[0] if deriv(R) else None
        M=pdivmod(K,pmul(K,R,R),rad)[0] if rad else pmul(K,R,R)
    return A,R,M
def irreducibles(K,maxdeg):
    out=[]
    for k in range(1,maxdeg+1):
        for c in itertools.product(range(K.q),repeat=k):
            F=list(c)+[1]
            if omega(K,F)==1: out.append(F)
    return out
