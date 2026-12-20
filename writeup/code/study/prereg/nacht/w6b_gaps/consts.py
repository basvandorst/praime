import math
def mu(m):
    r=1;p=2
    while p*p<=m:
        if m%p==0:
            m//=p
            if m%p==0: return 0
            r=-r
        p+=1
    return -r if m>1 else r
def I(n): return sum(mu(n//d)*2**d for d in range(1,n+1) if n%d==0)//n
lb=sum(I(d)*math.log1p(-1/(2**d-1)**2) for d in range(2,200))
print(repr(math.exp(lb)))
