import gmpy2
from math import log10
def S(x): return sum(map(int,gmpy2.digits(x)))
def lemma_check():
    import random
    for n in (3,5,7,19):
        for _ in range(300):
            C=random.randint(1,10**n)
            assert S((10**n-1)*C)==9*n
    print("lemma ok")
lemma_check()
def full_small(n,k,coef,S_,t=1):
    y=gmpy2.mpz(10)**k
    Q=sum(c*y**i for i,c in enumerate(coef))
    SQ=S(Q)
    N=9*((10**n-1)//9)*Q**S_
    rhs=9*n*(2*S_+1)
    return S(N)==rhs, S(N), rhs
print(full_small(19,40,[1,999,100],5))
print(full_small(19,40,[1,8,1],18))
print(full_small(23,50,[1,3,1],30))
def plan(n,coef,SQ,maxS,mod7cond=True):
    for s in range(maxS,0,-1):
        num=9*n*(2*s+1)-6-n-SQ*s
        if num%7==0: return s,num//7
n=86453
s,M=plan(n,[1,999,100],29,28425)
print("1100^S<10^n", gmpy2.mpz(1100)**s < gmpy2.mpz(10)**n, s, M, (s+1)*0)
digQ=len(gmpy2.digits(gmpy2.mpz(10)**390636+999*gmpy2.mpz(10)**195317+1))
print("N digits approx", s*390636+ n + M)
