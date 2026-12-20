import math,sys
def mob(n):
    r=1;p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            if n%p==0: return 0
            r=-r
        p+=1
    return -r if n>1 else r
def I(q,d): return sum(mob(e)*q**(d//e) for e in range(1,d+1) if d%e==0)//d
def S(q,divides_h_deg1=0,maxd=None):
    if maxd is None: maxd=max(8,int(700/math.log(q)/2))
    # nu_P=2 for all P except `divides_h_deg1` of the degree-1 primes, which have nu=1
    lg=0.0
    for d in range(1,maxd):
        Q=float(q)**d; n_irr=I(q,d) if q**d<1e15 else Q/d
        k=n_irr
        if d==1:
            k-=divides_h_deg1; lg+=divides_h_deg1*(-math.log1p(-1/Q))
        if k>0:
            if Q<=2: return 0.0
            lg+=k*(math.log1p(-2/Q)-2*math.log1p(-1/Q))
    return math.exp(lg)
