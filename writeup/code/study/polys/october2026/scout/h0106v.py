import pickle
from sympy import isprime
for f,T in [('h0106_k4_2000_n1',2000),('h0106_k26_2000',2000),('h0106_k3_2001',2001),('h0106_k27_2001_n99',2001)]:
    Ms=pickle.load(open('/tmp/prime/scout/'+f+'.pkl','rb'))
    ok=len(set(Ms))==len(Ms)
    for M in Ms:
        v=[t for r in M for t in r]
        L={sum(r) for r in M}|{sum(M[i][j] for i in range(3)) for j in range(3)}|{M[0][0]+M[1][1]+M[2][2],M[0][2]+M[1][1]+M[2][0]}
        ok&= len(L)==1 and len(set(v))==9 and all(isprime(t) for t in v)
    S={sum(M[i][j] for M in Ms) for i in range(3) for j in range(3)}
    print(f,len(Ms),"all prime-magic & distinct:",ok,"cell sums:",S)
    if len(Ms)>4: print(sorted(M[1][1] for M in Ms)); print(Ms)
