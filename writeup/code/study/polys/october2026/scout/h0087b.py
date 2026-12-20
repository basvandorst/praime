import pickle
ess,mats=pickle.load(open('/tmp/prime/scout/h0106.pkl','rb'))
ms=sorted(mats,key=lambda M:M[1][1]); S=set(mats)
def sub(X,Y): return tuple(tuple(X[i][j]-Y[i][j] for j in range(3)) for i in range(3))
for T in ms:
    s=T[1][1]
    if s>=1109: break
    hit=None
    for A in ms:
        if 3*A[1][1]>s: break
        R=sub(T,A)
        for B in ms:
            if B[1][1]<A[1][1] or (B[1][1]==A[1][1] and B<=A): continue
            if A[1][1]+2*B[1][1]>s: break
            C=sub(R,B)
            if C in S and C!=A and C!=B and (C[1][1]>B[1][1] or (C[1][1]==B[1][1] and C>B)):
                hit=(A,B,C);break
        if hit: break
    if hit: print("sum center",s,"T",T,"A,B,C",hit); break
