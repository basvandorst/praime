import math,sys
x=int(sys.argv[1])
def lam(n):
    if n<3 or n%2==0: return 0.0
    p=None
    m=n
    for q in range(3,int(n**0.5)+1,2):
        if m%q==0:
            p=q;break
    if p is None: return math.log(n)
    while m%p==0: m//=p
    return math.log(p) if m==1 else 0.0
L=[lam(n) for n in range(x+1)]
C2=1.32032363169373914785562422002911155686524672056946682
def S(h):
    s=C2;m=h
    while m%2==0: m//=2
    q=3
    while q*q<=m:
        if m%q==0:
            s*=(q-1)/(q-2)
            while m%q==0: m//=q
        q+=2
    if m>1: s*=(m-1)/(m-2)
    return s
e2=0;R2=0;X=0
for h in range(2,x,2):
    r=sum(L[n]*L[n+h] for n in range(1,x-h+1))
    hl=S(h)*(x-h)
    e2+=(r-hl)**2;R2+=r*r;X+=hl*(r-hl)
s2=sum(v*v for v in L);s4=sum(v**4 for v in L)
d=(s2*s2-s4)/2
n3=0
for m in range(1,x+1):
    if L[m]==0: continue
    for h in range(2,x,2):
        if m+h>x or m-h<1: break
        n3+=L[m]**2*L[m-h]*L[m+h]
print("kappa",e2/d,"R2",R2,"X",X,"n3x2",2*n3)
