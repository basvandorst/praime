# Idee 20 van de gebruiker (zelfrefererende reeks) + ggd-detectie (t-botsing) = cykelbotsing modulo p:
#   x_{i+1} = x_i^2 + c (mod n); botsing mod p => cykel mod p; detecteer met ggd(x_i - x_j, n) (Brent) en batch van 128 verschillen.
#   Verwacht ~sqrt(p) = n^(1/4) stappen voor gebalanceerde n.  (Valt samen met Pollards rho-methode, 1975.)
import math, random, time, sys
random.seed(5)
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
def randprime(d):
    while True:
        x=random.randrange(10**(d-1),10**d)|1
        if isprime(x): return x
def rho(n,c=1,x0=2):
    """Brent: y vast, x loopt; batch ggd."""
    y=x0; r=1; q=1; steps=0
    while True:
        x=y
        for _ in range(r): y=(y*y+c)%n
        k=0
        while True:
            ys=y; m=min(128,r-k)
            for _ in range(m):
                y=(y*y+c)%n; q=q*abs(x-y)%n
            steps+=m; g=math.gcd(q,n); k+=m
            if g!=1 or k>=r: break
        if g!=1: break
        r*=2
    if g==n:  # batch te grof: stap terug
        while True:
            ys=(ys*ys+c)%n; steps+=1; g=math.gcd(abs(x-ys),n)
            if g!=1: break
    return g,steps
def factor_f(n):
    for c in (1,2,3,5,7,11):
        g,steps=rho(n,c)
        if 1<g<n: return g,steps,c
    return None,None,None
print(f"{'cijfers':>7} {'n':>34} {'stappen':>10} {'n^(1/4)':>9} {'tijd':>7} juist")
for digits in (16,20,24,28,30,32):
    p=randprime(digits//2); q=randprime(digits-digits//2); n=p*q
    t=time.time(); g,steps,c=factor_f(n); dt=time.time()-t
    ok= g in (p,q)
    print(f"{digits:>7} {n:>34} {steps:>10} {round(n**0.25):>9} {dt:6.1f}s {'✓' if ok else '✗'}  f=(p+q)/2={(p+q)//2 if ok else '-'}",flush=True)
