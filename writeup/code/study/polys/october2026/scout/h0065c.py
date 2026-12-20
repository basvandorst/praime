import itertools, sys
from collections import defaultdict
R=int(sys.argv[1]); n=int(sys.argv[2])
vals=[x for x in range(R+1) if x%3!=2]
H=defaultdict(list)
for S in itertools.combinations(vals,n):
    H[tuple(sum(x**k for x in S) for k in range(1,n))].append(S)
def fails(U): return [q for q in (5,7,11,13,17,19,23,29,31,37) if len(set((2*x)%q for x in U))==q]
seen=set()
for key,L in H.items():
    for A,B in itertools.combinations(L,2):
        if set(A)&set(B): continue
        m=min(A+B); A2=tuple(a-m for a in A); B2=tuple(b-m for b in B)
        k=tuple(sorted((A2,B2)))
        if k in seen: continue
        seen.add(k); U=sorted(A2+B2)
        print(U[-1], fails(U), A2, B2)
