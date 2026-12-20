import gmpy2
from sympy import primerange, perfect_power
from collections import defaultdict
B=10**24
g=defaultdict(list)
def ppow(s):
    if gmpy2.is_prime(s): return (s,1)
    r=perfect_power(s)
    if r and gmpy2.is_prime(r[0]): return (r[0],r[1])
    return None
for p in primerange(2,2*10**6):
    e=1 if p==2 else 2
    while True:
        s=(p**(e+1)-1)//(p-1)
        if s>B: break
        if s%2==1:
            r=ppow(s)
            if r: g[r[0]].append((p,e,r[1]))
        e+= 1 if p==2 else 2
for q,L in g.items():
    ps={}
    for p,e,j in L: ps.setdefault(p,[]).append((e,j))
    if len(ps)>=2 or any(j>=2 for _,_,j in L): print(q,L)
