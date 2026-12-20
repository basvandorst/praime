import time
from gmpy2 import is_prime, mpz
T0=time.time()
# verify example: P(n)=|n^2-108n+2518|, halve when n even unless result 2
def val(n):
    v=abs(n*n-108*n+2518)
    if n%2==0 and v!=2: v//=2
    return v
run=[val(n) for n in range(0,109)]
bad=[(n,v) for n,v in enumerate(run) if not is_prime(v)]
print("example n=0..108 nonprime entries:",bad," n=109:",val(109),is_prime(val(109))," n=-1:",val(-1),is_prime(val(-1)))
print("distinct primes:",len(set(v for v in run if is_prime(v))))
# structural family A (b/2 even): values |k^2-E| for odd k, |k^2-E|/2 for even k, E ≡ 2 mod 4, k from -K..K
def runlenA(E):
    K=0
    while True:
        k=K
        v=abs(k*k-E)
        if k%2==0 and v!=2:
            if v%2: return K
            v//=2
        if v<2 or not is_prime(v): return K
        K+=1
def runlenB(E):  # b/2 odd: even k -> |k^2-E| (odd), odd k -> |k^2-E|/2, E ≡ 3 mod 8
    K=0
    while True:
        k=K
        v=abs(k*k-E)
        if k%2==1 and v!=2:
            if v%2: return K
            v//=2
        if v<2 or not is_prime(v): return K
        K+=1
print("example E=398 family A: K =",runlenA(398),"-> consecutive n count",2*runlenA(398)-1)
best=[]
for E in range(-4*10**6, 4*10**6):
    if E%4==2:
        K=runlenA(E)
        if K>=25: best.append((2*K-1,'A',E))
    elif E%8==3:
        K=runlenB(E)
        if K>=25: best.append((2*K-1,'B',E))
    if time.time()-T0>45: print("stopped at E=",E);break
best.sort(reverse=True)
print(best[:12], round(time.time()-T0,1))
