# Schaalt de t-botsing als sqrt(n)? n van 1e6 tot 1e11 (p klein en gebalanceerd).
import math, random, time
random.seed(31)
exec(open('code/wortelc_schaal.py').read().split("C=[c for c")[0])   # isprime, randprime
def tbotsing(n,kmax):
    seen={}
    for k in range(1,kmax+1):
        r=k*k%n; t=(r*r+r)%n
        if t in seen:
            j,rj=seen[t]
            for g in (math.gcd(r-rj,n),math.gcd(r+rj+1,n)):
                if 1<g<n: return k
        else: seen[t]=(k,r)
    return None
print(f"{'n':>14} {'p':>8} {'q':>12} {'sqrt n':>8} {'k':>8} {'k/sqrt n':>8} {'tijd':>6}")
for exp in (6,7,8,9,10,11):
    for kind in ('klein','balans'):
        if kind=='klein': p=random.choice([3,5,7]); q=randprime(10**exp//p,10**exp//p*2)
        else: p=randprime(int(10**(exp/2)//3),int(10**(exp/2))); q=randprime(int(10**(exp/2)),int(3*10**(exp/2)))
        n=p*q; root=math.isqrt(n); t=time.time(); k=tbotsing(n,40*root); dt=time.time()-t
        print(f"{n:>14} {p:>8} {q:>12} {root:>8} {str(k):>8} {(k/root if k else float('nan')):8.2f} {dt:6.1f}s",flush=True)
