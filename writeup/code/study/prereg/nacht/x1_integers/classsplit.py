import math,sys,collections
k=int(sys.argv[1]); x=2**k
C3p=0.635166354300828
diag={};E={};S={}
for l in open(f'd{k}'):
    j,v=l.split(); diag[int(j)]=float(v)
for l in open(f'd{k}.E'):
    j,e,s=l.split(); E[int(j)]=float(e); S[int(j)]=float(s)
samp=[tuple(map(float,l.split())) for l in open(f'd{k}.hl')]
def s3(h):
    if h%3: return 0
    s=9*C3p; m=h//2
    while m%3==0: m//=3
    p=5
    while p*p<=m:
        if m%p==0:
            s*=(p-1)/(p-3)
            while m%p==0: m//=p
        p+=2
    if m>1 and m!=3: s*=(m-1)/(m-3)
    return s
cls=lambda j:(2*j%3==0, 2*j%5==0)
acc=collections.defaultdict(lambda:[0.0]*5)
for j in E:
    h=2*j
    n3=2*s3(h)*(math.lgamma(x-h+1)-math.lgamma(h+1)) if (h%3==0 and x-2*h>=1) else 0
    a=acc[cls(j)]
    a[0]+=E[j]**2; a[1]+=diag[j]; a[2]+=n3; a[3]+=2*S[j]**2*(x-h)
sr=collections.defaultdict(lambda:[0.0,0.0,0])
for j,r,w in samp:
    t=sr[cls(int(j))]; t[0]+=r; t[1]+=w; t[2]+=1
for c in sorted(acc):
    a=acc[c]; t=sr[c]
    d4=t[0]/t[1]*a[3]
    res=a[0]-a[1]-a[2]-d4
    print(c, f"nsamp={t[2]} res/W1={res/a[3]:.3f} res/diag={res/a[1]:.4f}")
