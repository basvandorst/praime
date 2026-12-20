import math,sys,random
H=int(sys.argv[1]) if len(sys.argv)>1 else 200000
N=2*H+10000
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j:spf[j]=i
def oddprimes(n):
    n=abs(n);s=set()
    while n>1:
        p=spf[n];s.add(p)
        while n%p==0:n//=p
    s.discard(2);return s
P=[p for p in range(3,N+1) if spf[p]==p]
C2=1.0;C3=1.0
for p in P:
    C2*=1-1/(p-1)**2
    if p>3:C3*=(1-3/p)/(1-1/p)**3
# tails beyond N negligible at this precision for the constants we compare
A0=-(0.5772156649015329+math.log(2*math.pi))/2
def S2(h):
    v=2*C2
    for p in oddprimes(h):v*=(p-1)/(p-2)
    return v
def S3(a,b):
    ps=oddprimes(a)|oddprimes(b)|oddprimes(a-b)
    v=4*C3
    nu3=len({0,a%3,b%3})
    if nu3==3:return 0.0
    v*=(1-nu3/3)/(1-1/3)**3
    for p in ps:
        if p==3:continue
        nu=len({0,a%p,b%p})
        v*=(1-nu/p)/(1-3/p)
    return v

s=0.0
for h in range(2,H+1,2):s+=S2(h)*(H-h)
print("pair tent const:",(s-H*H/2+0.5*H*math.log(H)-H/2)/H,"A0",A0)
for h1 in [2,4,6,8,10,12,14,30]:
    s1=S2(h1);t=0.0
    for h2 in range(-H,H+1,2):
        if h2==0 or h2==h1:continue
        t+=S3(h1,h2)/s1*(H-abs(h2))
    print(f"h1={h1:3d} S={s1:.4f} const per cross-pair side = {(t-H*H+2*(H*math.log(H)-H))/(4*H):.4f}")
