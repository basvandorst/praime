import itertools, sys
from collections import defaultdict
R=int(sys.argv[1]); n=int(sys.argv[2])
vals=[x for x in range(R+1) if x%3!=2]
H=defaultdict(list)
for S in itertools.combinations(vals,n):
    H[tuple(sum(x**k for x in S) for k in range(1,n))].append(S)
def nres(U,q): return len(set((2*x)%q for x in U))
out=[]
for key,L in H.items():
    if len(L)<2: continue
    for A,B in itertools.combinations(L,2):
        if set(A)&set(B): continue
        U=sorted(A+B); m=U[0]
        U=[u-m for u in U]; A2=[a-m for a in A]; B2=[b-m for b in B]
        ok=all(nres(U,q)<q for q in (3,5,7,11,13,17,19,23,29,31,37))
        out.append((U[-1],ok,A2,B2))
out.sort()
for o in out[:30]: print(o)
