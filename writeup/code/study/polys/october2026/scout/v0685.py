import sys
from sympy import isprime
sys.setrecursionlimit(10000)
def ham(n, adj, start, end):
    path=[start]; used=[False]*(n+1); used[start]=True
    def dfs():
        v=path[-1]
        if len(path)==n: return v==end
        nb=[w for w in adj[v] if not used[w] and (w!=end or len(path)==n-1)]
        nb.sort(key=lambda w: sum(1 for x in adj[w] if not used[x]))
        for w in nb:
            used[w]=True; path.append(w)
            if dfs(): return True
            used[w]=False; path.pop()
        return False
    return path if dfs() else None
M=30
blocks={}
for c in range(15):
    adj={a:[b for b in range(M+1) if b!=a and (a+b)%2==1 and ((2*c+a+b)%3==0 or (2*c+a+b)%5==0)] for a in range(M+1)}
    adj0={a:adj[a] for a in adj}
    p=ham(M+1,{a+1:[b+1 for b in adj[a]] for a in adj},1,M+1)
    blocks[c]=[x-1 for x in p] if p else None
    print(c,blocks[c])
def oc(s): return s%2==1 and s>1 and not isprime(s)
base={}
for N in range(14,80):
    adj={a:[b for b in range(1,N+1) if b!=a and oc(a+b)] for a in range(1,N+1)}
    best=None
    for s in range(1,N):
        p=ham(N,adj,s,N)
        if p: best=p;break
    base[N]=best
    print(N, best is not None)
import json; json.dump({'blocks':blocks,'base':base},open('/tmp/prime/scout/v0685.json','w'))
