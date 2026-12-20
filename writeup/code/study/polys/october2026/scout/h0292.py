from sympy import primerange
def Nexact(b,z):
    t=b**(2*b-4); u=(b**(b-1)-1)//(b-1); v=(t**z-1)//(t-1); return (u*u-t)*v+t**z
def digits_ok(b,z):
    n=Nexact(b,z); ds=[]
    while n: ds.append(n%b); n//=b
    exp=[]
    up=list(range(1,b))+list(range(b-2,0,-1))
    s=[1]
    for _ in range(z): s+=list(range(2,b))+list(range(b-2,0,-1))
    return ds[::-1]==s
assert all(digits_ok(b,z) for b in (3,4,5,10) for z in (1,2,3))
Z=720
for b in range(3,41):
    cov=[None]*(Z+1)
    for p in primerange(2,3000):
        t=pow(b,2*b-4,p); u=(pow(b,b-1,p)-1)*pow(b-1,-1,p)%p if (b-1)%p else (b-1)%p  # u = 1+b+..+b^(b-2)
        if (b-1)%p==0: u=(b-1)%p
        A=(u*u-t)%p; tz=1; v=0
        for z in range(1,Z+1):
            v=(v+tz)%p; tz=tz*t%p
            if cov[z] is None and (A*v+tz)%p==0: cov[z]=p
    unc=[z for z in range(2,Z+1) if cov[z] is None]
    print(b,len(unc),unc[:12])
