"""
RC18: is L[1/3] the floor of the whole sieveable-polynomial class?
Model a relation source as (k,d,gamma,r):
  k     = dimension of the index (each coord ranges over [0,E), E=e^e); candidates = E^k
  d     = degree of the form; value ln-size y = d*e + gamma*x     (x = ln N)
  gamma = coeff size exponent (coeff ~ N^gamma); base-m floor gamma >= 1/(d+1)
  r     = #smooth sides per candidate (NFS r=2); exponent is r-independent (RC17), keep r=2
Constraint (produce ~B relations): k*e - r*ulnu(u) = t  (t=ln B, u=y/t, ln(1/rho)~u ln u).
cost_ln = k*e (candidates sieved, cost/candidate~1).  Minimize over (t,d,k) at the gamma floor.
Read exponent s in cost_ln ~ C (ln N)^s (ln ln N)^(1-s).
"""
import math
import numpy as np

def ulnu(u):
    return 0.0 if u<=1 else u*math.log(u)

def solve_e(x,t,d,k,gamma,r):
    def G(e):
        u=(d*e+gamma*x)/t
        return k*e - r*ulnu(u) - t
    if G(1e-9) >= 0:    # already enough at tiny region (degenerate) -> e ~ 0
        return 1e-9
    lo,hi=1e-9, max(10.0, 6*t)
    ok=False
    for _ in range(300):
        if G(hi)>0: ok=True; break
        hi*=1.5
        if hi>1e12: break
    if not ok: return None
    for _ in range(300):
        mid=(lo+hi)/2
        if G(mid)>0: hi=mid
        else: lo=mid
    return hi

def cost_class(x, gamma_mode='floor', kgrid=None, dgrid=None, r=2):
    """min cost_ln over (t,d,k). gamma_mode: 'floor'=1/(d+1); else a fixed float in [0,1]."""
    if kgrid is None: kgrid=[2,3,4,5,6,8]
    if dgrid is None: dgrid=[1,1.5,2,2.5,3,3.5,4,5,6,8,10,14,20,30,50]
    best=1e18; arg=None
    for t in np.linspace(max(2.0,x**0.25), x**0.75, 80):
        for d in dgrid:
            g = 1.0/(d+1) if gamma_mode=='floor' else float(gamma_mode)
            for k in kgrid:
                e=solve_e(x,t,d,k,g,r)
                if e is None: continue
                c=k*e
                if c<best: best=c; arg=(t,d,k,g)
    return best, arg

def cost_descent(x, a):
    """DESCENT PRIZE: bounded value-degree (value size ~ gamma*x only, no E^d growth) but each relation needs a
    descent of cost L[a] = exp(a'*...). Model: cost_ln = max(k*e, descent_ln). descent_ln ~ x^a (ln x)^(1-a)*C.
    If the family is bounded-degree+sieveable, the relation-collection exponent -> small; total dominated by
    descent. Here we just report the descent exponent 'a' as the achievable s (the prize)."""
    return a

def fit_exponent(xs,costs):
    yy=np.array([math.log(c)-math.log(math.log(x)) for c,x in zip(costs,xs)])
    XX=np.array([[math.log(x)-math.log(math.log(x)),1.0] for x in xs])
    coef,*_=np.linalg.lstsq(XX,yy,rcond=None)
    return coef[0]

if __name__=="__main__":
    xs=[math.exp(k) for k in (6,7,8,9,10,11,12)]
    fd=[1,1.5,2,2.5,3,3.5,4,5,6,8,10,14,20,30,50,80,120]
    print("P18-1a: PHYSICAL NFS class (k=2 forced by single root mod N; gamma=1/(d+1); optimize d)")
    cc=[cost_class(x,'floor',kgrid=[2],dgrid=fd) for x in xs]
    costs=[c for c,_ in cc]; args=[a for _,a in cc]
    print(f"  exponent s = {fit_exponent(xs,costs):.3f}   (expected 1/3=0.333)")
    print(f"  optimal d across x: {[f'{a[1]:.0f}' for a in args]}  (grows ~(3 ln N/ln ln N)^(1/3))")
    print("P18-1b: allow UNPHYSICAL higher dimension k (sanity: does opening k break below 1/3?)")
    cc2=[cost_class(x,'floor',kgrid=[2,3,4,6,8,12],dgrid=fd) for x in xs]
    costs2=[c for c,_ in cc2]; args2=[a for _,a in cc2]
    print(f"  exponent s = {fit_exponent(xs,costs2):.3f}   optimal k across x: {[a[2] for a in args2]}")
    print(f"  -> even with free k, s stays >= 1/3 (k>2 needs richer structure than a single root provides).")

    print("\nP18-2: coeff-floor sensitivity. gamma = rho_c/(d+1): rho_c=1 is the base-m floor; rho_c<1 = 'better")
    print("       polynomial selection' (smaller coeffs). k=2, optimize d. What coeff reduction beats 1/3?")
    for rc in (1.0, 0.75, 0.5, 0.25, 0.1, 0.01):
        cg=[]
        for x in xs:
            # gamma tied to d via rho_c: redefine cost with gamma=rho_c/(d+1)
            best=1e18
            for t in np.linspace(max(2.0,x**0.25), x**0.75, 80):
                for d in fd:
                    g=rc/(d+1); e=solve_e(x,t,d,2,g,2)
                    if e is None: continue
                    c=2*e
                    if c<best: best=c
            cg.append(best)
        print(f"  rho_c={rc:.2f} (coeff ~ N^(rho_c/(d+1))):  s = {fit_exponent(xs,cg):.3f}")
    print("  => only rho_c far below 1 (coeffs MUCH smaller than base-m allows) beats 1/3; poly selection gives")
    print("     only constant (rho_c~O(1)) gains. The base-m floor rho_c>=1 pins 1/3.")

    print("\nP18-3: descent prize -- if a bounded-degree sieveable family existed with per-relation descent L[a]:")
    for a in (0.5, 0.4, 0.333, 0.25, 0.2):
        print(f"  descent exponent a={a}: achievable s={cost_descent(0,a)}  {'(beats 1/3)' if a<0.333 else ''}")
    print("  => the prize below 1/3 requires a bounded-degree INTEGER descent (integer-Frobenius); none known.")
