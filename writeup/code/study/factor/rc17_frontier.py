"""
RC17: the L[1/3] barrier as a SIZE x SIEVEABILITY cost model.
ln(cost) = ln B + sum_j u_j ln u_j   (Dickman ln(1/rho(u)) ~ u ln u, #candidates ~ B / prod rho(u_j),
                                      cost/candidate ~ 1 for sieveable families)
minimized over the smoothness bound (t=ln B) and, for NFS, sieve-region (e=ln E) and degree d.
We then fit s in ln(cost) ~ C (ln N)^s (ln ln N)^(1-s).  QS -> s=1/2 ; NFS -> s=1/3.

Diagnostic 'NFS-1side': identical geometry & degree but only ONE side must be smooth -> isolates the exponent
cost of two-sidedness. 'CFRAC-like': single side, small value, but UNSIEVEABLE (cost/candidate ~ B).
"""
import math
import numpy as np
from scipy.optimize import minimize

def ulnu(u):
    if u<=1: return 0.0           # rho~1, no penalty
    return u*math.log(u)

# ---- cost models: return ln(cost) given ln N = x ----
def cost_QS(x):
    # one side, value ln-size ~ x/2, sieveable (cost/cand ~1)
    def f(logt):
        t=math.exp(logt[0])
        if t<=1: return 1e9
        u=(x/2)/t
        return t + ulnu(u)          # ln B + u ln u
    r=minimize(f,[math.log(math.sqrt(x))],method='Nelder-Mead',
               options=dict(xatol=1e-6,fatol=1e-9,maxiter=20000))
    return r.fun

def cost_CFRAC(x):
    # single side, SMALL value (~x/2 like QS residues), but UNSIEVEABLE: cost/candidate ~ B (=e^t)
    def f(logt):
        t=math.exp(logt[0])
        if t<=1: return 1e9
        u=(x/2)/t
        return t + ulnu(u) + t      # +t = ln(cost/candidate ~ B)
    r=minimize(f,[math.log(math.sqrt(x))],method='Nelder-Mead',
               options=dict(xatol=1e-6,fatol=1e-9,maxiter=20000))
    return r.fun

def cost_NFS(x, one_side=False):
    # two sides; m~N^{1/(d+1)}, 2D region E=e^e. ln-sizes: rational = e + x/(d+1); algebraic = d*e + x/(d+1).
    # PHYSICAL constraint (must produce ~B relations): 2e + ln(rho_r)+ln(rho_a) = t = ln B,
    #   i.e. G(e) := 2e - u_r*ln u_r - u_a*ln u_a - t = 0  (one_side: drop u_r term).
    # Region e is SOLVED from this (not free) -> this is what bounds d. cost_ln = 2e (= #candidates sieved).
    def solve_e(t,d):
        def G(e):
            ur=(e + x/(d+1))/t
            ua=(d*e + x/(d+1))/t
            pen = ulnu(ua) if one_side else (ulnu(ur)+ulnu(ua))
            return 2*e - pen - t
        # smallest e>=0 with G(e)>=0 (enough relations). G(0)=-t<0; G grows then (for big d) the pen term
        # (~d*e/t * ln) can overtake 2e -> G may rise then fall. bisect for first crossing.
        lo,hi=1e-9, max(10.0, 4*t)
        # expand hi until G(hi)>0 or give up
        for _ in range(200):
            if G(hi)>0: break
            hi*=1.5
            if hi>1e9: return None
        # bisection for first root in [lo,hi]
        for _ in range(200):
            mid=(lo+hi)/2
            if G(mid)>0: hi=mid
            else: lo=mid
        return hi
    best=1e18; bd=0
    dgrid=[1.5,2,2.5,3,3.5,4,5,6,8,10,14,20,30,50]
    for t in np.linspace(max(2.0,x**0.3), x**0.7, 60):
        for d in dgrid:
            e=solve_e(t,d)
            if e is None: continue
            cost=2*e
            if cost<best: best=cost; bd=d
    return best, bd

def cost_DREAM(x):
    # DIAGNOSTIC: sieveable, single value per candidate, but value size = x/(d+1) WITHOUT region-growth
    # (pretend the norm does NOT grow as E^d). degree d free. 1D region, candidates = relations/rho.
    # floor: B must beat the factor base, ln B = t >= t_floor. This isolates the E^d-growth coupling.
    tfloor=math.log(x)      # a mild physical floor on ln B
    def f(p):
        t=p[0]; d=p[1]
        if t<=tfloor or d<1: return 1e9
        u=(x/(d+1))/t
        return t + ulnu(u)   # ln(candidates) ~ ln B + u ln u ; value does NOT grow with region
    best=1e18
    for d0 in (2,5,20,100,1000):
        r=minimize(f,[2*tfloor, d0],method='Nelder-Mead',
                   options=dict(xatol=1e-7,fatol=1e-10,maxiter=40000))
        if r.fun<best: best=r.fun
    return best

def fit_exponent(xs, costs):
    # ln(cost) = C * x^s * (ln x)^(1-s)  =>  ln ln cost = ln C + s ln x + (1-s) ln ln x
    #           (ln cost is already 'cost' here, which IS ln(total cost)); so fit cost = C x^s (lnx)^(1-s)
    # take ln: ln(cost) = lnC + s ln x + (1-s) ln ln x
    A=np.array([[math.log(x), math.log(math.log(x)), 1.0] for x in xs])
    y=np.array([math.log(c) for c in costs])
    # columns: ln x, ln ln x, const ; but s and (1-s) are coupled. Reparametrize:
    # ln cost - ln ln x = lnC + s(ln x - ln ln x)
    yy=np.array([math.log(c)-math.log(math.log(x)) for c,x in zip(costs,xs)])
    XX=np.array([[math.log(x)-math.log(math.log(x)), 1.0] for x in xs])
    coef,*_=np.linalg.lstsq(XX,yy,rcond=None)
    return coef[0]   # = s

if __name__=="__main__":
    # astronomically large ln N to see the asymptotic exponent (finite-N effects wash out)
    xs=[math.exp(k) for k in (6,7,8,9,10,11,12)]   # ln N = e^6 .. e^12  (N truly astronomical)
    print("ln N values (x):", [f"{x:.3e}" for x in xs])
    qs=[cost_QS(x) for x in xs]
    cf=[cost_CFRAC(x) for x in xs]
    nf=[cost_NFS(x)[0] for x in xs]
    nf1=[cost_NFS(x,one_side=True)[0] for x in xs]
    dr=[cost_DREAM(x) for x in xs]
    ds=[cost_NFS(x)[1] for x in xs]
    print(f"\n  {'method':14s} {'exponent s':>11}  {'(expected)':>10}")
    print(f"  {'QS':14s} {fit_exponent(xs,qs):>11.3f}  {'0.500':>10}")
    print(f"  {'CFRAC(unsiev)':14s} {fit_exponent(xs,cf):>11.3f}  {'0.500':>10}")
    print(f"  {'NFS(d opt)':14s} {fit_exponent(xs,nf):>11.3f}  {'0.333':>10}")
    print(f"  {'NFS-1side':14s} {fit_exponent(xs,nf1):>11.3f}  {'<0.333?':>10}  (diagnostic: two-sidedness cost)")
    print(f"  {'DREAM(no-grow)':14s} {fit_exponent(xs,dr):>11.3f}  {'->0?':>10}  (diagnostic: norm's E^d region-growth)")
    print(f"\n  NFS optimal degree d at each x: {[f'{d:.2f}' for d in ds]}  (should grow ~ (ln N/ln ln N)^(1/3))")
    # constant check for NFS: cost ~ C x^(1/3)(ln x)^(2/3); report C at largest x
    x=xs[-1]; c=nf[-1]
    C=c/(x**(1/3)*math.log(x)**(2/3))
    print(f"  NFS constant C (cost/(x^1/3 (ln x)^2/3)) at x={x:.2e}: {C:.3f}   [(64/9)^1/3=1.923]")
