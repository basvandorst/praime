from sympy import n_order, primerange
k=660664662814032650416080443
def cls(p):
    e=n_order(2,p); t=(-pow(k,-1,p))%p
    for r in range(e):
        if pow(2,r,p)==t: return e,r
    return None
def covers(S):
    from math import lcm
    M=1
    cs=[cls(p) for p in S]
    if None in cs: return False,0
    for e,_ in cs: M=lcm(M,e)
    return all(any(n%e==r for e,r in cs) for n in range(M)),M
for p in [3,5,7,11,13,31,41,61,151,331]: print(p,cls(p))
S=[3,5,7,11,13,31,41,61,151]
print("covers",covers(S))
print("minimal",[covers([q for q in S if q!=p])[0] for p in S])
# direct check
assert all(any((k*2**n+1)%p==0 for p in S) for n in range(1,5000)); print("direct n<5000 ok")
