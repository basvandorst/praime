from sympy import isprime, primerange
from collections import defaultdict
LIM=2000
P=set(primerange(2,LIM))
def mat(c,x,y): return ((c+x,c-x-y,c+y),(c-x+y,c,c+x-y),(c-y,c+x+y,c-x))
def syms(M):
    out=set(); A=M
    for _ in range(4):
        A=tuple(zip(*A[::-1])); out.add(A); out.add(tuple(r[::-1] for r in A))
    return out
ess=[]
for c in sorted(P):
    D=[d for d in range(1,c) if c-d in P and c+d in P]; Ds=set(D)
    for x in D:
        for y in D:
            if y<x and x!=2*y and x+y in Ds and x-y in Ds: ess.append((c,x,y))
print("essential squares with entries<2000:",len(ess), "min center", min(e[0] for e in ess))
mats=set()
for e in ess: mats|=syms(mat(*e))
print("matrices (all orientations):",len(mats))
k2=[M for M in mats if all((2000-t) in P for r in M for t in r)]
print("k=2 solutions:",len(k2))
cnt=defaultdict(int)
for e in ess: cnt[e[0]]+=1
print("centers<120 with #essential:",[(c,n) for c,n in sorted(cnt.items()) if c<120])
import pickle; pickle.dump((ess,sorted(mats)),open('/tmp/prime/scout/h0106.pkl','wb'))
