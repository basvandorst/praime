from sympy import factorint, isprime, primerange
def sopfr(n):
    return sum(p*e for p,e in factorint(n).items())
# finite leftovers: even s with s < 11*sopfr(s) that are not 2P,4P,8P,6P,10P with P prime
left=[]
for s in range(4,200001,2):
    sp=sopfr(s)
    if s>=11*sp: continue
    fam=False
    for c in (2,4,6,8,10):
        if s%c==0 and isprime(s//c): fam=True;break
    if not fam: left.append(s)
print("leftover count",len(left),"max",max(left))
# brute validation of the lemma below 2e6 (validation only)
sol=[]
for p in primerange(10,2000000):
    q=int(str(p)[::-1])
    if q==p or not isprime(q): continue
    s=p+q
    if sopfr(s)==p: sol.append(p)
print("solutions below 2e6:",sol)
# family check and Fermat-like factors
for n in range(1,9):
    print(n, isprime(10**n+1), isprime(10**n+7), isprime(7*10**n+1))
for k in range(2,8):
    print("10^(2^%d)+1 small factor:"%k, min(factorint(10**(2**k)+1, limit=10**6).keys()))
