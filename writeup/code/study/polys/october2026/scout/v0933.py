import gmpy2
from sympy import primerange
from sympy.ntheory.modular import crt
def classes(L):
    M2=2**L; M5=5**L
    r2=[1,M2-1,M2//2+1,M2//2-1] if L>=3 else ([1,3] if L==2 else [1])
    out=set()
    for x in r2:
        for y in [1,M5-1]:
            v=int(crt([M2,M5],[x,y])[0]); out.add(v)
    return out
# brute check L<=7
pred=set()
for L in range(1,8):
    for v in classes(L):
        if 10**(L-1)<=v<10**L and gmpy2.is_prime(v): pred.add(v)
brute=set()
for p in primerange(2,10**7):
    L=len(str(p))
    if pow(p,3,10**L)==p%10**L: brute.add(p)
print("brute==pred:",brute==pred, sorted(brute))
# families: u_L = 1 mod 2^L, -1 mod 5^L ; others
def fam(L):
    M2=2**L; M5=5**L; H=5*10**(L-1)
    u=int(crt([M2,M5],[1,M5-1])[0])
    return {'F1 5e(L-1)-1':H-1,'F2 u':u,'F3 10^L-u':10**L-u,'F4 u+H':(u+H)%10**L,'F5 -u+H':(10**L-u+H)%10**L}
res={}
for L in range(2,700):
    for k,v in fam(L).items():
        if 10**(L-1)<=v<10**L and gmpy2.is_prime(v):
            res.setdefault(k,[]).append(L)
for k in res: print(k,"prime for L =",res[k])
print("examples L<=12:")
for L in range(2,13):
    for k,v in fam(L).items():
        if 10**(L-1)<=v<10**L and gmpy2.is_prime(v): print(L,k,v)
