def deg(a): return a.bit_length()-1
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1; b>>=1
    return r
def mod(a,m):
    dm=deg(m)
    while a and deg(a)>=dm: a^=m<<(deg(a)-dm)
    return a
def divmod2(a,m):
    dm=deg(m);qq=0
    while a and deg(a)>=dm:
        s=deg(a)-dm; qq|=1<<s; a^=m<<s
    return qq,a
def gcd(a,b):
    while b: a,b=b,mod(a,b)
    return a
def deriv(a):
    return (a>>1)&0x5555555555555555555555555555555555555555555555555555555555555555
def sq(a):
    r=0;i=0
    while a:
        if a&1: r|=1<<(2*i)
        a>>=1;i+=1
    return r
def sqrt_(a):
    r=0;i=0
    while a:
        if a&1: r|=1<<i
        a>>=2;i+=1
    return r
def om_sf(f):
    cnt=0;h=2;d=0
    while 2*(d+1)<=deg(f):
        d+=1
        h=mod(sq(h),f)
        g=gcd(f,h^2)
        if deg(g)>0:
            cnt+=deg(g)//d
            f=divmod2(f,g)[0]
            h=mod(h,f)
    if deg(f)>0: cnt+=1
    return cnt
def omega(f):
    if deg(f)<=0: return 0
    df=deriv(f)
    if df==0: return 2*omega(sqrt_(f))
    g=gcd(f,df)
    if deg(g)==0: return om_sf(f)
    return om_sf(divmod2(f,g)[0])+omega(g)
def lam(f): return -1 if omega(f)&1 else 1
def compose(F,L):
    r=0
    for i in range(deg(F),-1,-1):
        r=mul(r,L)^((F>>i)&1)
    return r
def is_irred(f): return deg(f)>0 and omega(f)==1
