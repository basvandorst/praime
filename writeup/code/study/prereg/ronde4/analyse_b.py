import math, sys, collections

def deg(a): return a.bit_length()-1
def clmul(a,b):
    r=0; i=0
    while b:
        if b&1: r^=a<<i
        b>>=1; i+=1
    return r
def polymod(f,g):
    dg=deg(g)
    while f and deg(f)>=dg: f^=g<<(deg(f)-dg)
    return f
def mobius(n):
    r=1; m=n; d=2
    while d*d<=m:
        if m%d==0:
            m//=d
            if m%d==0: return 0
            r=-r
        d+=1
    if m>1: r=-r
    return r
def I(n): return sum(mobius(d)*2**(n//d) for d in range(1,n+1) if n%d==0)//n

IRR=[]
for d in range(1,15):
    for low in range(1<<d):
        f=(1<<d)|low
        if all(polymod(f,p) for p in IRR if deg(p)<=d//2): IRR.append(f)
IRR.sort(key=deg)

def factors(h):
    out=[]
    for p in IRR:
        if deg(p)>deg(h): break
        if polymod(h,p)==0: out.append(p)
    return out

LS0=0.0
for d in range(2,61):
    Q=2.0**d; cnt=I(d)
    LS0+=cnt*(math.log1p(-2/Q)-2*math.log1p(-1/Q))
S0=math.exp(LS0)

def S(h):
    s=4.0*S0
    for p in factors(h):
        if deg(p)>=2:
            Q=2.0**deg(p); s*= (Q-1)/(Q-2)
    return s

data=collections.defaultdict(dict)
nirr={}
cur=None
for line in open(sys.argv[1] if len(sys.argv)>1 else 'b_raw.txt'):
    w=line.split()
    if w[0]=='n': cur=int(w[1]); nirr[cur]=int(w[3])
    elif w[0]=='T': data[cur][int(w[1])]=int(w[2])

def moments(v):
    m=sum(v)/len(v); s=math.sqrt(sum((x-m)**2 for x in v)/len(v))
    if s==0: return m,s,0,0
    sk=sum(((x-m)/s)**3 for x in v)/len(v); ku=sum(((x-m)/s)**4 for x in v)/len(v)-3
    return m,s,sk,ku
def corr(a,b):
    ma=sum(a)/len(a); mb=sum(b)/len(b)
    sa=math.sqrt(sum((x-ma)**2 for x in a)); sb=math.sqrt(sum((x-mb)**2 for x in b))
    if sa==0 or sb==0: return 0.0
    return sum((x-ma)*(y-mb) for x,y in zip(a,b))/(sa*sb)

print(f"{'n':>3} {'shifts':>6} {'I(n) ok':>7} {'RMS Z':>8} {'sd z':>7} {'mean z':>8} {'skew':>7} {'kurt':>7} {'max|Z|':>8}")
rows=[]
for n in sorted(data):
    hs=sorted(data[n]);
    if len(hs)<2: continue
    Z=[]; z=[]
    for h in hs:
        A=data[n][h]; M=S(h)*I(n)**2/2**n
        Z.append(n*(A-M)/2**(n/2)); z.append((A-M)/math.sqrt(M))
    rmsZ=math.sqrt(sum(x*x for x in Z)/len(Z))
    mz,sz,sk,ku=moments(z)
    ok='yes' if nirr[n]==I(n) else 'NO'
    print(f"{n:>3} {len(hs):>6} {ok:>7} {rmsZ:>8.3f} {sz:>7.3f} {mz:>8.3f} {sk:>7.3f} {ku:>7.3f} {max(abs(x) for x in Z):>8.2f}")
    rows.append((n,rmsZ,sz,mz,hs,z))

print("\nB1 exponent fit, log2(RMS|A-M| * n) on n, n = 20..max:")
pts=[]
for n,rmsZ,sz,mz,hs,z in rows:
    if n<20: continue
    absres=math.sqrt(sum(((zz*math.sqrt(S(h)*I(n)**2/2**n)))**2 for zz,h in zip(z,hs))/len(hs))
    pts.append((n, math.log2(absres*n)))
sx=sum(p[0] for p in pts)/len(pts); sy=sum(p[1] for p in pts)/len(pts)
num=sum((p[0]-sx)*(p[1]-sy) for p in pts); den=sum((p[0]-sx)**2 for p in pts)
theta=num/den
c=2**(sy-theta*sx)
print(f"  theta = {theta:.4f}   (prediction 0.5 +- 0.05)   c = {c:.3f}")
print(f"  points: " + " ".join(f"{n}:{y:.2f}" for n,y in pts))

for n in (28,30):
    if n not in data: continue
    hs=sorted(data[n]); z=[]; dh=[]; om=[]; ls=[]
    for h in hs:
        A=data[n][h]; M=S(h)*I(n)**2/2**n
        z.append((A-M)/math.sqrt(M)); dh.append(deg(h)); om.append(len(factors(h))); ls.append(math.log(S(h)))
    print(f"\nB3 n={n}: corr(z,deg h) = {corr(z,dh):+.3f}   corr(z,omega) = {corr(z,om):+.3f}   corr(z,lnS) = {corr(z,ls):+.3f}")
