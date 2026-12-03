"""
Round 12: can the super-Poisson sqrt(N)-resonance of {2 sqrt(kN)} be a theta>1/2 preparation?

Reduction (reasoning, round 12 header): 2 sqrt(kN) ~ m  <=>  s_k := |m^2 - 4kN| small (Lehman near-miss
at product k). A preparation scanning k<=X yields window W(X) = min_{k<=X} s_k, and by the theta law
    W(X) = sqrt(N) * X^(-theta_eff).
Random/sqrt-cancellation => theta_eff = 1/2 (gives N^(1/5)). theta_eff > 1/2 iff the closest approach
decays FASTER than X^(-1), i.e. the clustering is an EXPONENT effect, not a bounded constant.

PRE-REGISTERED PREDICTIONS (written before the run):
 P12-1 (main): for generic N, theta_eff = 0.50 +- 0.05 with NO upward trend over X=1e3..1e7.
               The resonance is a constant-factor (<= ~20x) enhancement, not an exponent. => NO gain.
 P12-2: fitted slope of log(s_min/sqrt N) vs log X equals -0.50 +- 0.05; the local slope does not
        steepen toward -1 as X grows.
 P12-3: structured N (power of 10; N with 2N near a square) show a LARGER CONSTANT (lower s_min band)
        but the SAME exponent ~1/2 as random semiprimes.
 P12-4 (control, calibration): a genuinely random real sequence u_k in [0,1) gives min-dist ~ X^(-1)
        => theta_eff = 1/2 in these units EXACTLY (validates the measurement & units).
 P12-5 (payoff gate): if ANY N shows theta_eff >= 0.55 with a rising local slope, that is a candidate
        exponent gain -> escalate (adversary + larger X). Otherwise honest negative: resonance = constant.
"""
import math
from math import isqrt
import random

def s_of_k(k, N):
    v = 4*k*N
    m = isqrt(v)
    return min(v - m*m, (m+1)*(m+1) - v)   # distance of 4kN to nearest square (>=0)

def theta_curve(N, Xmax, checkpoints):
    """running min of s_k over k<=X at log-spaced checkpoints; returns list of (X, s_min)."""
    best = None
    out = []
    cps = iter(sorted(checkpoints))
    nextcp = next(cps)
    bestk = None
    for k in range(1, Xmax+1):
        s = s_of_k(k, N)
        if best is None or s < best:
            best = s; bestk = k
        if k == nextcp:
            out.append((k, best, bestk))
            try: nextcp = next(cps)
            except StopIteration: break
    return out

def fit_slope(pts):
    """slope of log(s_min/sqrt N) vs log X (least squares) and local (last-two) slope."""
    import statistics
    xs = [math.log(x) for x,_,_ in pts]
    ys = [math.log(s) for _,s,_ in pts]   # log s_min (we report relative to sqrtN separately)
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    num = sum((xs[i]-mx)*(ys[i]-my) for i in range(n))
    den = sum((xs[i]-mx)**2 for i in range(n))
    slope = num/den
    local = (ys[-1]-ys[-2])/(xs[-1]-xs[-2])
    return slope, local

def report(N, label, Xmax=10**7):
    cps = [10**3,3*10**3,10**4,3*10**4,10**5,3*10**5,10**6,3*10**6,10**7]
    cps = [c for c in cps if c <= Xmax]
    pts = theta_curve(N, Xmax, cps)
    sN = math.sqrt(N)
    slope, local = fit_slope(pts)
    theta_eff = -slope          # since s_min ~ X^(slope); W=s_min, W/sqrtN ~ X^-theta but constant folds out of slope
    # recompute theta_eff properly from s_min = sqrtN * X^-theta  => log s_min = log sqrtN - theta log X
    # slope of log s_min vs log X = -theta_eff directly (the sqrtN constant only shifts intercept)
    print(f"\n{label}  N={N}  (sqrtN={sN:.3e})")
    print(f"  {'X':>10} {'s_min':>16} {'s_min/sqrtN':>12} {'bestk':>10}  (perfect square? => factor)")
    for X,s,bk in pts:
        issq = (isqrt(s)**2 == s)
        print(f"  {X:>10} {s:>16} {s/sN:>12.4e} {bk:>10}  {'SQUARE!' if issq and s>0 else ''}")
    print(f"  => fitted theta_eff = {theta_eff:.3f}   local slope(last) = {-local:.3f}   "
          f"[random predicts 0.50]")
    return theta_eff, local

if __name__ == "__main__":
    # control: random sequence, min distance to integer over X draws ~ 1/X  => in sqrtN units theta=1/2
    rnd = random.Random(12)
    best=1.0; ctrl=[]
    cps=[10**3,10**4,10**5,10**6,10**7]
    import bisect
    k=0
    for X in cps:
        while k<X:
            k+=1; u=rnd.random(); d=min(u,1-u)
            if d<best: best=d
        ctrl.append((X,best))
    import math as _m
    xs=[_m.log(x) for x,_ in ctrl]; ys=[_m.log(s) for _,s in ctrl]
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    sl=sum((xs[i]-mx)*(ys[i]-my) for i in range(n))/sum((xs[i]-mx)**2 for i in range(n))
    print("CONTROL (random u_k, min dist to integer): slope =",round(sl,3),
          "-> decays as X^%.2f (expect X^-1.0, theta=1/2)"%sl)

    challenge = 860510113795463
    report(challenge, "CHALLENGE N (50-bit semiprime)", Xmax=10**7)
    # a ~1e18 random semiprime
    def rp(bits,rr):
        import sympy
        while True:
            x=rr.getrandbits(bits)|(1<<(bits-1))|1
            if sympy.isprime(x): return x
    rr=random.Random(2026)
    p=rp(30,rr); q=rp(30,rr); Nsemi=p*q
    report(Nsemi, "RANDOM ~60-bit semiprime", Xmax=10**7)
    # structured: power of 10 (study: clustering sharpest here)
    report(10**18, "STRUCTURED N=10^18 (power of 10)", Xmax=10**7)
    # structured: 2N near a perfect square (strongest resonance by construction)
    import sympy
    base=10**9
    Nres = (base*base)//2 + 3    # 2*Nres ~ (10^9)^2
    report(Nres, "STRUCTURED N with 2N near a square", Xmax=10**7)
