import itertools, sys
from collections import defaultdict
R=int(sys.argv[1]); n=int(sys.argv[2])  # side size n, degree n-1
H=defaultdict(list)
for S in itertools.combinations(range(R+1),n):
    key=tuple(sum(x**k for x in S) for k in range(1,n))
    H[key].append(S)
sols=[]
for key,L in H.items():
    if len(L)<2: continue
    for A,B in itertools.combinations(L,2):
        if set(A)&set(B): continue
        U=sorted(A+B)
        if U[0]!=0: continue
        sols.append((U[-1],A,B))
sols.sort()
def adm(U,P=(3,5,7,11,13,17,19,23,29,31)):
    for q in P:
        if len(set((2*x)%q for x in U))==q: return False
    return True
for d,A,B in sols:
    U=sorted(A+B)
    print(d, A, B, "admissible(2x)" if adm(U) else "")
