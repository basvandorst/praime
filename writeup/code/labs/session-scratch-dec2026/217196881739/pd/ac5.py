import math,collections
q=3
def deg3(h):
    d=-1; k=0; x=h
    while x: 
        if x%3: d=k
        x//=3; k+=1
    return d
def polydiv_mod(f,g):
    # polynomials as lists of coefficients mod 3, little endian
    f=f[:]; dg=len(g)-1
    while len(f)-1>=dg and any(f):
        while f and f[-1]==0: f.pop()
        if len(f)-1<dg: break
        sh=len(f)-1-dg; c=f[-1]*pow(g[-1],-1,3)%3
        for i,gc in enumerate(g): f[i+sh]=(f[i+sh]-c*gc)%3
    while f and f[-1]==0: f.pop()
    return f
def tolist(h):
    out=[]
    while h: out.append(h%3); h//=3
    return out
def mobius(n):
    r=1;m=n;d=2
    while d*d<=m:
        if m%d==0:
            m//=d
            if m%d==0: return 0
            r=-r
        d+=1
    if m>1: r=-r
    return r
def I(n): return sum(mobius(d)*3**(n//d) for d in range(1,n+1) if n%d==0)//n
IRR=[]
for d in range(1,8):
    for low in range(3**d):
        f=tolist(low)+[0]*(d-len(tolist(low)))+[1]
        if all(polydiv_mod(f,p) for p in IRR if len(p)-1<=d//2): IRR.append(f)
LS0=0.0
for d in range(1,41):
    Q=3.0**d; LS0+=I(d)*(math.log1p(-2/Q)-2*math.log1p(-1/Q))
S0=math.exp(LS0)
def S(h):
    s=S0; hl=tolist(h)
    for p in IRR:
        if len(p)-1>len(hl)-1: break
        if not polydiv_mod(hl,p):
            Q=3.0**(len(p)-1); s*=((Q-1)/Q)/((Q-2)/Q)
    return s
data=collections.defaultdict(dict); nirr={}; cur=None
for line in open('/tmp/claude-1000/s/217196881739/scratchpad/pd/f3all.txt'):
    w=line.split()
    if w[0]=='q': cur=int(w[3]); nirr[cur]=int(w[5])
    elif w[0]=='T': data[cur][int(w[1])]=int(w[2])
print("F3 twin irreducibles: dispersion of the error term  (registered: sd(z) = sqrt(3/S), i.e. kappa = 3)")
print(f"{'n':>3} {'I ok':>5} {'shifts':>7} {'mean S':>7} {'kappa=Var(w)':>12} {'sd(z) meas':>11} {'sqrt(3/S)':>10} {'ratio':>7}")
for n in sorted(data):
    hs=sorted(data[n]); base=I(n)**2/3**n
    W=[]; Z=[]; Ss=[]
    for h in hs:
        A=data[n][h]; s=S(h); M=s*base
        W.append((A-M)/math.sqrt(base)); Z.append((A-M)/math.sqrt(M)); Ss.append(s)
    def sd(v):
        m=sum(v)/len(v); return math.sqrt(sum((x-m)**2 for x in v)/(len(v)-1))
    k=sd(W)**2; sz=sd(Z); pred=sum(math.sqrt(3/s) for s in Ss)/len(Ss)
    print(f"{n:>3} {'yes' if nirr[n]==I(n) else 'NO':>5} {len(hs):>7} {sum(Ss)/len(Ss):>7.3f} {k:>12.3f} {sz:>11.4f} {pred:>10.4f} {sz/pred:>7.3f}")
