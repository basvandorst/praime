from sympy import isprime
for kind,c,x,y in [(1,48353471,38813580,8220240),(2,47722789,39390450,2801400)]:
    s=1 if kind==1 else -1
    M=[[c+x,c-x-y,c+y],[c-x+y,c,c+x-y],[c-y,c+x+y,c-x]]
    for k in range(3):
        A=[[(2**k)*t+s*(2**k-1) for t in r] for r in M]
        lines={sum(r) for r in A}|{sum(A[i][j] for i in range(3)) for j in range(3)}|{A[0][0]+A[1][1]+A[2][2],A[0][2]+A[1][1]+A[2][0]}
        vals=[t for r in A for t in r]
        print(kind,k,A,"magic",lines,"allprime",all(isprime(t) for t in vals),"distinct",len(set(vals))==9)
