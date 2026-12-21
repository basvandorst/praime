import sys, itertools, time
from harness import *
G=np.loadtxt("zeros.txt")
LT={}
def lam_true(m):
    if m in LT: return LT[m]
    v=0.0
    if m>=2:
        for q in PR:
            q=int(q)
            if q*q>m: v=math.log(m); break
            if m%q==0:
                k=m
                while k%q==0: k//=q
                v=math.log(q) if k==1 else 0.0; break
    LT[m]=v; return v
# kernels: weight w(g/T) on zeros g<=cut*T, T=Om*x ; k(t) = response to a unit mass at offset t (t = x ln(m/x))
def make(kind):
    if kind=="flat":  return 1.0, (lambda r: np.ones_like(r)), (lambda z: np.sinc(z/np.pi)),            (lambda Om: math.pi/Om)
    if kind=="fejer": return 1.0, (lambda r: 1-r),             (lambda z: np.sinc(z/(2*np.pi))**2),     (lambda Om: 2*math.pi/Om)
    if kind=="gauss": return 1.0, (lambda r: np.exp(-(2.6*r)**2)), (lambda z: np.exp(-(z/2.6)**2/4)),   (lambda Om: 2*2.6*math.sqrt(math.pi)/Om)
def Ehat(xs,Om,kind):
    cut,w,k,K0=make(kind); out=np.empty(len(xs))
    for i,x in enumerate(xs):
        T=Om*x; g=G[G<=cut*T]
        out[i]=K0(Om)*(1-2*(w(g/T)*np.cos(g*math.log(x))).sum()/math.sqrt(x))
    return out
def R(x,m,Om,kind):
    return np.sqrt(x/m)*make(kind)[2](Om*x*np.log(m/x))
def check_model(Om,kind,x0=3000.0):
    xs=np.array([x0,x0+0.5,x0+7,x0+11.5]); e=Ehat(xs,Om,kind)
    ms=np.arange(2,200000); L=np.array([lam_true(int(m)) for m in ms])
    return max(abs(e[i]-(L*R(x,ms,Om,kind)).sum()) for i,x in enumerate(xs))
def decode(lo,hi,Om,kind,cand,J=12,P=1500,smallq=(2,3)):
    if Om*(hi+8*J+10)>G[-1]: return None
    xs=np.arange(lo-6,hi+8*J+10,0.5); E=Ehat(xs,Om,kind); x0=xs[0]
    combos=np.array(list(itertools.product((0,1),repeat=J)),dtype=float)
    cands=[m for m in range(lo,hi+8*J+40) if cand(m)]
    dec={}; errs=tot=0; ci=0
    def known_noncand(m):
        t=lam_true(m)
        return t   # non-candidates are multiples of the wheel primes: their Lambda is known without testing
    while ci<len(cands) and cands[ci]<=hi:
        win=cands[ci:ci+J]; S=np.arange(win[0]-3,win[-1]+0.5,0.5)
        ms=np.arange(max(2,int(win[0]-P)),int(win[-1]+P)); fill=np.ones(len(ms))
        for k,m in enumerate(ms):
            m=int(m)
            if m<win[0]: fill[k]=dec[m] if m in dec else lam_true(m)
            elif m<=win[-1]: fill[k]=0.0 if cand(m) else known_noncand(m)
        base=np.array([E[int(round((x-x0)*2))]-(fill*R(x,ms,Om,kind)).sum() for x in S])
        A=np.array([[math.log(c)*R(x,c,Om,kind) for x in S] for c in win])
        b=combos[np.argmin(((combos@A-base)**2).sum(axis=1))]
        c=win[0]; t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t
        else:
            dec[c]=math.log(c)*b[0]; tot+=1; errs+=(b[0]==1)!=bool(SV[c])
        ci+=1
    return errs,tot
CANDS={"odd":lambda n:n%2==1,"6k+-1":lambda n:n%6 in (1,5),"coprime30":lambda n:math.gcd(n,30)==1,"coprime210":lambda n:math.gcd(n,210)==1}
if __name__=="__main__":
    kinds=sys.argv[1].split(","); cs=sys.argv[2].split(","); fr=[float(x) for x in sys.argv[3].split(",")]; lo,hi=int(sys.argv[4]),int(sys.argv[5]); J=int(sys.argv[6]) if len(sys.argv)>6 else 12
    for kind in kinds:
        print(f"{kind}: model check at band 0.25 pi: {check_model(0.25*math.pi,kind):.4f}",flush=True)
        for cn in cs:
            for f in fr:
                t=time.time(); r=decode(lo,hi,f*math.pi,kind,CANDS[cn],J=J)
                print(f"  {kind:5s} {cn:10s} {lo}-{hi} J={J} zeros up to {f:.3f} pi n ({(G<=f*math.pi*hi).sum():5d}): "+("needs more zeros" if r is None else f"errors {r[0]:3d} of {r[1]}")+f"  [{time.time()-t:.0f}s]",flush=True)
