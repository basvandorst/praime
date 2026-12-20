# Schaalt de wortel-c-botsing echt als sqrt(n)? n van 1e6 tot 1e11, p klein (slechtste geval voor Fermat).
import math, random, time
random.seed(9)
def isprime(x):
    if x<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if x%a==0: return x==a
    d=x-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        y=pow(a,d,x)
        if y in (1,x-1): continue
        for _ in range(s-1):
            y=y*y%x
            if y==x-1: break
        else: return False
    return True
def randprime(lo,hi):
    while True:
        x=random.randrange(lo,hi)|1
        if isprime(x): return x
C=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
def wortelc(n,kmax):
    inv={c:pow(c%n,-1,n) for c in C if math.gcd(c,n)==1}
    A={}; rels={c:[] for c in inv}
    for k in range(1,kmax+1):
        r=k*k%n
        if r in A:
            m=A[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return k
        for c,ic in inv.items():
            t=r*ic%n
            if t in A:
                m=A[t]
                for (k2,m2) in rels[c]:
                    g=math.gcd(k*m2-k2*m,n)
                    if 1<g<n: return k
                rels[c].append((k,m))
        A.setdefault(r,k)
    return None
print(f"{'n':>14} {'p':>3} {'q':>12} {'sqrt n':>8} {'k':>8} {'k/sqrt n':>8} {'tijd':>6}")
for exp in (6,7,8,9,10,11):
    for _ in range(3):
        p=random.choice([3,5,7]); q=randprime(10**exp//p, 10**exp//p*2); n=p*q; root=math.isqrt(n)
        t=time.time(); k=wortelc(n,40*root); dt=time.time()-t
        print(f"{n:>14} {p:>3} {q:>12} {root:>8} {str(k):>8} {(k/root if k else float('nan')):8.2f} {dt:6.1f}s")
