import random
from feat import split,deg,pmod
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1;b>>=1
    return r
def mulmod(a,b,f): return pmod(mul(a,b),f)
def gcdx(a,b):
    x0,x1=1,0
    while b:
        q=0;r=a
        while r and deg(r)>=deg(b): s=deg(r)-deg(b); q|=1<<s; r^=b<<s
        a,b=b,r; x0,x1=x1,x0^mul(q,x1)
    return a,x0
def inv(a,f):
    g,x=gcdx(pmod(a,f),f); return pmod(x,f) if g==1 else None
def deriv(a): return (a>>1)&int('01'*40,2)
def trace(x,f):
    n=deg(f);s=0
    for j in range(n):
        y=mulmod(x,1<<j,f); s^=(y>>j)&1
    return s
random.seed(1)
bad=tot=0
for c in [2,3,8,0xa,0x2a,0x28,0x24,0x6e,0x3a7,0x1b5]:
    a,b=split(c)
    for _ in range(40):
        m=random.randint(4,9); h=(1<<m)|random.getrandbits(m)
        f=mul(mul(h,h),mul(h,h))^c
        bi=inv(mul(b,b),f)
        if bi is None: continue
        x=mulmod(mulmod(mul(mul(h,h),h),deriv(h),f),bi,f)
        tot+=1; bad+=(trace(x,f)!=(m&1))
print('Tr(h^3 h\'/b^2) == deg h mod 2: checked',tot,'violations',bad)
