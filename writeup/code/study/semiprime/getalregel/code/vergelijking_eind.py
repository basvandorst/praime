# Eindvergelijking op dezelfde getallen: floor-som-formule (√n), t-botsing (√n, 1 opzoeking), cykelbotsing uit idee 20 (n^1/4).
import math, time, random
random.seed(21)
exec(open('code/idee20_rho.py').read().split("print(f\"{'cijfers'")[0])      # isprime, randprime, rho, factor_f
exec(open('code/formule_wortel.py').read().split("def isprime")[0])        # S, f_formule
def tbotsing(n,kmax):
    seen={}
    for k in range(1,kmax+1):
        r=k*k%n; t=(r*r+r)%n
        if t in seen:
            j,rj=seen[t]
            for g in (math.gcd(r-rj,n),math.gcd(r+rj+1,n)):
                if 1<g<n: return (g+n//g)//2
        else: seen[t]=(k,r)
print(f"{'cijfers':>7} {'n':>26} | {'floor-som √n':>13} | {'t-botsing √n':>13} | {'cykel n^1/4':>12}")
for d in (12,14,16,18,20,24):
    p=randprime(d//2); q=randprime(d-d//2); n=p*q; f=(p+q)//2; root=math.isqrt(n); cells=[]
    for name,fn in (('floor',lambda: f_formule(n) if d<=16 else None),('t',lambda: tbotsing(n,40*root) if d<=16 else None),('rho',lambda: (lambda g: (g+n//g)//2 if g else None)(factor_f(n)[0]))):
        t0=time.time(); v=fn(); dt=time.time()-t0
        cells.append(f"{'—':>13}" if v is None else f"{dt:7.2f}s {'✓' if v==f else '✗'}   ")
    print(f"{d:>7} {n:>26} | {cells[0]} | {cells[1]} | {cells[2]}",flush=True)
