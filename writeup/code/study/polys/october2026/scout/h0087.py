import pickle, gmpy2
ess,mats=pickle.load(open('/tmp/prime/scout/h0106.pkl','rb'))
def ismagic(M):
    L={sum(r) for r in M}|{sum(M[i][j] for i in range(3)) for j in range(3)}|{M[0][0]+M[1][1]+M[2][2],M[0][2]+M[1][1]+M[2][0]}
    return len(L)==1
ms=sorted(mats,key=lambda M:M[1][1])
best=None
for A in ms:
    for B in ms:
        if B<=A: continue
        cs=A[1][1]+B[1][1]+1
        if best and cs>=best[0]: continue
        C=tuple(tuple(A[i][j]+B[i][j]+1 for j in range(3)) for i in range(3))
        v=[t for r in C for t in r]
        if len(set(v))==9 and all(gmpy2.is_prime(t) for t in v):
            best=(cs,A,B,C)
print(best, "C magic",ismagic(best[3]))
