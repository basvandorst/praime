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
    C2*=1-1/(p-1)**2;C3*=(1-3/p)/(1-1/p)**3
# tails beyond N negligible at this precision for the constants we compare
A0=-(0.5772156649015329+math.log(2*math.pi))/2
def S2(h):
    v=2*C2
    for p in oddprimes(h):v*=(p-1)/(p-2)
    return v
def S3(a,b):
    ps=oddprimes(a)|oddprimes(b)|oddprimes(a-b)
    v=4*C3
    for p in ps:
        nu=len({0,a%p,b%p})
        v*=(1-nu/p)/(1-3/p)
    return v
s=0.0
for h in range(2,H+1,2):s+=S2(h)
print("pair: sum_{h<=H} S - H + 0.5 log H =",s-H+0.5*math.log(H),"A0=",A0)
random.seed(1)
for h1 in [2,4,6,8,10,12,30,210,2310,1000,9998,random.randrange(2,2000,2),random.randrange(2,2000,2)]:
    s1=S2(h1);t=0.0
    for h2 in range(-H,H+1,2):
        if h2==0 or h2==h1:continue
        t+=S3(h1,h2)/s1
    lg=0.5*(math.log(H)+math.log(H)+math.log(H-h1)+math.log(H+h1))
    print(f"h1={h1:5d} S(h1)={s1:.4f}  [sum S3/S - 2H + logs]/4 = {(t-2*H+lg)/4:.4f}  (A0 {A0:.4f})")
