"""
Round 12 (clean): is the sqrt(N)-resonance an EXPONENT effect (theta>1/2) or a bounded CONSTANT?

Object (exact, integer): s_k = dist(4Nk, nearest square) = Lehman window at product k.
MATCHED NULL: replace {4Nk} by random integers y in the SAME range [4N, 4N*X]; same square-spacing
prefactor, so comparing the running-min slope of real vs null isolates the resonance alone.

theta_eff defined by  s_min(X) = C * X^(-theta_eff).  Real-vs-null:
  real slope == null slope  => resonance is a CONSTANT-factor enhancement, theta_eff = null (no exponent gain).
  real slope steeper (more negative) than null band => super-square-root, theta_eff > null  => candidate N^(<1/5).

PRE-REGISTERED (refined): real slope lands INSIDE the null band (no exponent gain); any constant offset
(real s_min smaller by a bounded factor) only improves the N^(1/5) CONSTANT, not its exponent.
"""
import math
from math import isqrt
import random

def running_min_curve(values_iter, Xmax, cps):
    best=None; out=[]; it=iter(sorted(cps)); nxt=next(it)
    for k,v in enumerate(values_iter, start=1):
        if best is None or v<best: best=v
        if k==nxt:
            out.append((k,best))
            try: nxt=next(it)
            except StopIteration: break
    return out

def real_values(N, Xmax):
    for k in range(1,Xmax+1):
        v=4*k*N; m=isqrt(v)
        yield min(v-m*m,(m+1)*(m+1)-v)

def null_values(N, Xmax, seed):
    rnd=random.Random(seed); lo=4*N; hi=4*N*Xmax
    for _ in range(Xmax):
        y=rnd.randrange(lo,hi+1); m=isqrt(y)
        yield min(y-m*m,(m+1)*(m+1)-y)

def slope(pts):
    xs=[math.log(x) for x,_ in pts]; ys=[math.log(max(s,1)) for _,s in pts]
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    num=sum((xs[i]-mx)*(ys[i]-my) for i in range(n)); den=sum((xs[i]-mx)**2 for i in range(n))
    return num/den

def analyze(N,label,Xmax=10**7,nullseeds=6):
    cps=[int(10**(3+0.25*j)) for j in range(0,int((math.log10(Xmax)-3)/0.25)+1)]
    cps=sorted(set(c for c in cps if c<=Xmax));
    if Xmax not in cps: cps.append(Xmax)
    real=running_min_curve(real_values(N,Xmax),Xmax,cps)
    sr=slope(real)
    nulls=[]
    for s in range(nullseeds):
        npts=running_min_curve(null_values(N,Xmax,100+s),Xmax,cps)
        nulls.append((slope(npts), npts[-1][1]))
    nslopes=sorted(x[0] for x in nulls)
    nmin_last=sorted(x[1] for x in nulls)
    import statistics
    nmean=statistics.mean(nslopes); nsd=statistics.pstdev(nslopes)
    print(f"\n{label}  N={N}")
    print(f"  real   theta_eff = {-sr:.3f}   s_min(Xmax)={real[-1][1]:,}")
    print(f"  null   theta_eff = {-nmean:.3f} +- {nsd:.3f}  (band [{-max(nslopes):.3f},{-min(nslopes):.3f}], {nullseeds} seeds)")
    print(f"  null   s_min(Xmax) median = {statistics.median(nmin_last):,.0f}")
    z=(sr-nmean)/nsd if nsd else 0.0
    verdict=("SUPER-sqrt (real steeper, candidate theta>1/2)" if sr < -max(nslopes)-1e-9
             else "within/above null band -> NO exponent gain")
    print(f"  real vs null slope z = {z:+.2f}   => {verdict}")
    # constant-factor gain (same exponent):
    cfac = statistics.median(nmin_last)/real[-1][1] if real[-1][1] else float('inf')
    print(f"  constant-factor window gain (null_smin/real_smin) = {cfac:.2f}x  (exponent-neutral)")
    return -sr, -nmean, nsd

if __name__=="__main__":
    analyze(860510113795463,"CHALLENGE N (50-bit)",Xmax=10**7)
    import sympy,random as R
    def rp(bits,rr):
        while True:
            x=rr.getrandbits(bits)|(1<<(bits-1))|1
            if sympy.isprime(x): return x
    rr=R.Random(2026); N60=rp(30,rr)*rp(30,rr)
    analyze(N60,"RANDOM ~60-bit semiprime",Xmax=10**7)
    rr2=R.Random(7); N80=rp(40,rr2)*rp(40,rr2)
    analyze(N80,"RANDOM ~80-bit semiprime",Xmax=10**7)
