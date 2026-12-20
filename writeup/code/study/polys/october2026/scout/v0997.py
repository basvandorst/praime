from math import isqrt
def holds(m,s):
    return all(m-n+s-(m*s)//n==1 for n in range(s+1,m))
bad=0;cnt=0
for m in range(3,400):
    for s in range(1,m-1):
        d=m-s
        volpatti=(d+1)**2<=4*m+1
        vandelden=(d+1)**2<=4*m
        h=holds(m,s); cnt+=1
        if h!=volpatti: bad+=1; print('VOLPATTI MISMATCH',m,s)
        if h and not vandelden: print('holds but van Delden/Vantieghem condition fails: m=%d s=%d (m-s=%d, sqrt m + sqrt s=%.3f)'%(m,s,d,m**.5+s**.5)) if m<40 else None
print('pairs checked',cnt,'mismatches with (m-s+1)^2<=4m+1:',bad)
# identity check: m*s = n(m+s-n) - (m-n)(n-s)
import random
for _ in range(1000):
    m=random.randint(3,10**6); s=random.randint(1,m-2); n=random.randint(s+1,m-1)
    assert m*s==n*(m+s-n)-(m-n)*(n-s)
print('identity ok')
