import sys,time
from sympy import isprime
from math import isqrt
sys.setrecursionlimit(100000)
def solve(n,limit=80):
    good=[s for s in range(3,4*n) if isprime(s) or isqrt(s)**2==s]
    isg=set(good)
    free=set(range(1,2*n+1)); used=set(); pairs=[]; t0=time.time(); nodes=[0]
    def feasible():
        r=len(free)//2; T=sum(free)
        av=[s for s in good if s not in used]
        if len(av)<r: return False
        return sum(av[:r])<=T<=sum(av[-r:])
    def dfs():
        nodes[0]+=1
        if time.time()-t0>limit: raise TimeoutError
        if not free: return True
        v=max(free); free.remove(v)
        cands=[u for u in free if (u+v) in isg and (u+v) not in used]
        cands.sort(reverse=True)
        for u in cands:
            free.remove(u); used.add(u+v); pairs.append((u,v))
            if feasible() and dfs(): return True
            free.add(u); used.remove(u+v); pairs.pop()
        free.add(v); return False
    try: r=dfs()
    except TimeoutError: return 'timeout',nodes[0]
    return (pairs if r else None),nodes[0]
for n in map(int,sys.argv[1:]):
    print(n,solve(n,25))
