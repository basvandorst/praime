from fractions import Fraction as F
import math
ok=True
for k in range(2,61):
    q=F(2**k)
    a=1+1/(q-1)**3; b=(1+1/((q-2)*(q-1)))*(1-1/(q-1)**2)
    c=q/(q-1)**3; d=(1/((q-2)*(q-1)))*(1-1/(q-1)**2)
    ok&=(a==b and c==d)
print("local identities exact for q=2^2..2^60:",ok)
def mob(n):
    r=1;p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            if n%p==0: return 0
            r=-r
        p+=1
    return -r if n>1 else r
lk=0.0
for k in range(2,400):
    I=sum(mob(d)*2**(k//d) for d in range(1,k+1) if k%d==0)//k
    lk+=I*math.log1p(-1.0/(2.0**k-1)**2)
print("4K = %.15f   S0 (W4b) = 3.331513539708375   diff %.1e"%(4*math.exp(lk),4*math.exp(lk)-3.331513539708375))
