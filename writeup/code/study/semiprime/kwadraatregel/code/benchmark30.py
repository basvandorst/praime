#!/usr/bin/env python3
"""Benchmark: alle ideeën als methode om f uit een 30-cijferige n = (pq)² te halen; grens 30 s per methode."""
import math, time, random, signal, sys
random.seed(2026)
TIMEOUT=30
class TO(Exception): pass
def handler(s,f): raise TO()
signal.signal(signal.SIGALRM, handler)
def is_prime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def next_prime(x):
    x|=1
    while not is_prime(x): x+=2
    return x
def is_sq(x): return x>=0 and math.isqrt(x)**2==x
def run(name, fn):
    signal.alarm(TIMEOUT); t=time.time()
    try: r=fn(); dt=time.time()-t; signal.alarm(0); return name, r, dt, None
    except TO: return name, None, TIMEOUT, "tijdslimiet"
    except Exception as e: signal.alarm(0); return name, None, time.time()-t, repr(e)
# ---- methoden ----
def m_ceil(n): return math.ceil(math.isqrt(math.isqrt(n)))  # ondergrens (geheel: ⌈√(√n)⌉)
def m_rest(n):
    m=math.isqrt(n); r=m%16
    return {"f mod 2": (m+1)//2%2, "f mod 4 (als √n≡3 mod 4)": ((7-m)%8)//2%4 if m%4==3 else None, "f mod 8 ∈": "±1" if r in (1,13) else "±3" if r in (5,9) else None}
def m_proef(n):
    m=math.isqrt(n); d=3
    while m%d: d+=2
    return (d+m//d)//2
def m_hyperbool(n):
    m=math.isqrt(n); k=math.isqrt(m)+1
    while not is_sq(k*k-m): k+=1
    return k
def m_hyperbool_zeef(n):
    m=math.isqrt(n); k=math.isqrt(m)+1
    # restklassen: k²−m moet kwadraat zijn mod 16, 9, 5, 7, 11, 13
    mods=[(16,{0,1,4,9}),(9,{0,1,4,7}),(5,{0,1,4}),(7,{0,1,2,4}),(11,{0,1,3,4,5,9}),(13,{0,1,3,4,9,10,12})]
    while True:
        if all(((k*k-m)%M) in S for M,S in mods) and is_sq(k*k-m): return k
        k+=1
def m_bzoek(n):
    m=math.isqrt(n); b=0
    while not is_sq(m+b*b): b+=1
    return math.isqrt(m+b*b)
def m_fermat_n(n):
    m=math.isqrt(n); a=m+1
    while not is_sq(a*a-n): a+=1
    c=math.isqrt(a*a-n); g=math.gcd(a-c,m); return (g+m//g)//2
def m_kans(n):
    m=math.isqrt(n); hits=0; N=0; t=time.time()
    while time.time()-t<25:
        for _ in range(20000):
            if math.gcd(random.randrange(1,n),n)>1: hits+=1
        N+=20000
    P=hits/N; return f"schatting f≈{(m*P+1)/2:.3g} uit {hits} treffers op {N} trekkingen (verwacht ≈{(2*0+1)/m*N:.2g}+)"
def m_jacobi_spectrum(n):
    m=math.isqrt(n); s=0
    for k in range(m): s+=k  # placeholder-lus van lengte √n: kan nooit af
    return s
def m_telling(n):
    m=math.isqrt(n); c=0
    for k in range(1,m+1):
        if math.gcd(k,m)>1: c+=1
    return (c+1)//2
def m_rho(n):  # bekende techniek, alleen ter ijking
    m=math.isqrt(n)
    for c in range(1,50):
        x=y=2; d=1
        f=lambda v:(v*v+c)%m
        while d==1:
            x=f(x); y=f(f(y)); d=math.gcd(abs(x-y),m)
        if d!=m: return (d+m//d)//2
def m_additief(trio):
    (n1,n2,n3)=trio
    def r4(x):
        r=round(x**0.25) if x<1e300 else 0
        # exact via isqrt
        s=math.isqrt(x); 
        if s*s!=x: return None
        t=math.isqrt(s); return t if t*t==s else None
    a=r4(n1*n2//n3) if (n1*n2)%n3==0 else None; b=r4(n1*n3//n2) if (n1*n3)%n2==0 else None
    return (a+b)//2 if a and b else None
# ---- regimes ----
def maak(p_digits):
    p=next_prime(random.randrange(10**(p_digits-1),10**p_digits)); 
    q=next_prime((10**15)//p + random.randrange(0,10**(p_digits-2)+2)) if p_digits<15 else None
    return p,q
regimes=[("A dicht bij elkaar (p,q ≈ 10^7.5)", lambda: (lambda p:(p,next_prime(p+2*10**5)))(next_prime(31_600_000))),
         ("D 1 orde uiteen (p≈10^7, q≈10^8)", lambda: (lambda p:(p,next_prime(10**15//p)))(next_prime(10_000_000+random.randrange(10**6)))),
         ("B 3 orden uiteen (p≈10^6, q≈10^9)", lambda: (lambda p:(p,next_prime(10**15//p)))(next_prime(1_000_000+random.randrange(10**5)))),
         ("C ver uiteen (p≈10^3, q≈10^12)", lambda: (lambda p:(p,next_prime(10**15//p)))(next_prime(1000+random.randrange(1000))))]
for naam,gen in regimes:
    p,q=gen(); m=p*q; n=m*m; f=(p+q)//2; b=(q-p)//2
    print(f"\n=== Regime {naam}: n = {n} ({len(str(n))} cijfers), √n = {p}·{q}, f = {f}, b = {b} ===")
    print(f"  verwachte stappen: hyperbool ≈ {b*b/(2*math.sqrt(m)):.3g}, b-zoek = {b}, Fermat-op-n ≈ {2*b*b:.3g}, proefdeling = {p//2}")
    for name,fn in [("⌈n^¼⌉ (ondergrens)",lambda:m_ceil(n)),("restklassen (deelinformatie)",lambda:m_rest(n)),("proefdeling op √n",lambda:m_proef(n)),
                    ("hyperbool f-richting",lambda:m_hyperbool(n)),("hyperbool + restklassenzeef",lambda:m_hyperbool_zeef(n)),("b-richting",lambda:m_bzoek(n)),
                    ("Fermat op n + ggd",lambda:m_fermat_n(n)),("kans-schatting (25 s budget)",lambda:m_kans(n)),
                    ("tellingen/spectra O(√n) (ggd-telling)",lambda:m_telling(n)),("Pollard-rho (ijking, bekend)",lambda:m_rho(n))]:
        if name.startswith("tellingen") and not naam.startswith("A"): print(f"  {name:40s}: niet gedraaid (zelfde uitkomst: ≥10^15 stappen)"); continue
        nm,r,dt,err=run(name,fn)
        ok = "" if r is None or not isinstance(r,int) else (" ✓" if r==f else f" ✗ (fout {r-f:+d})")
        print(f"  {nm:40s}: {str(r)[:60]:60s} {dt:6.2f} s {err or ''}{ok}")
# dataset-additiviteit op 30 cijfers: drie getallen die paarsgewijs een priem delen
p1,p2,p3=next_prime(31_000_000),next_prime(31_700_000),next_prime(32_400_000)
trio=((p1*p2)**2,(p1*p3)**2,(p2*p3)**2)
t=time.time(); r=m_additief(trio); dt=time.time()-t
print(f"\n=== Dataset-additiviteit (drie 30-cijferige n die paarsgewijs een priem delen) ===\n  f(n₁) = ½[(n₁n₂/n₃)^¼ + (n₁n₃/n₂)^¼] = {r} (echt {(p1+p2)//2}) in {dt*1000:.3f} ms")
