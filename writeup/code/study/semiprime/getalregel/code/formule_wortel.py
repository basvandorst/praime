# FORMULE-LOGICA: f(n) = ½·( σ(n) − n − 1 ) met σ(n) = S(n) − S(n−1),  S(N) = Σ_{d=1}^{N} d·⌊N/d⌋.
# S(N) is in O(√N) te berekenen door gelijke quotiënten q = ⌊N/d⌋ te groeperen:  Σ_{d: ⌊N/d⌋=q} d = (lo+hi)(hi−lo+1)/2.
# Dus f is een expliciete floor-som-formule met O(√n) evaluatie — geen zoeken naar botsingen, geen zeef.
import math, time, random
def S(N):
    tot=0; d=1
    while d<=N:
        q=N//d; hi=N//q
        tot+=q*(d+hi)*(hi-d+1)//2
        d=hi+1
    return tot
def f_formule(n): return (S(n)-S(n-1)-n-1)//2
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
random.seed(3)
print("controle op de 5 opgaven:",[(n,f_formule(n)) for n in (15,21,39,55,57)])
print("controle 587 semipriemen <= 3000:", end=" ")
P=[x for x in range(3,3000) if isprime(x)]; ok=sum(1 for i,p in enumerate(P) for q in P[i+1:] if p*q<=3000 and f_formule(p*q)==(p+q)//2); print(ok)
print(f"{'cijfers':>7} {'n':>20} {'f':>16} {'√n-termen':>10} {'tijd':>7}")
for d in (8,10,12,13,14):
    p=randprime(10**(d//2-1),10**(d//2)); q=randprime(10**(d-d//2-1),10**(d-d//2)); n=p*q
    t=time.time(); f=f_formule(n); dt=time.time()-t
    print(f"{d:>7} {n:>20} {f:>16} {2*math.isqrt(n):>10} {dt:6.2f}s {'✓' if f==(p+q)//2 else '✗'}")
