from sympy import isprime
def pm(M):
    n=len(M); v=[t for r in M for t in r]
    L={sum(r) for r in M}|{sum(M[i][j] for i in range(n)) for j in range(n)}|{sum(M[i][i] for i in range(n)),sum(M[i][n-1-i] for i in range(n))}
    return len(L)==1 and len(set(v))==n*n and all(isprime(t) for t in v), L.pop()
add=lambda *Ms,o=0:[[sum(M[i][j] for M in Ms)+o for j in range(len(Ms[0]))] for i in range(len(Ms[0]))]
A=[[53,251,197],[311,167,23],[137,83,281]];B=[[257,11,269],[191,179,167],[89,347,101]]
print("3x3 A+B+1",pm(A),pm(B),pm(add(A,B,o=1)))
A=[[41,113,59],[89,71,53],[83,29,101]];B=[[29,167,71],[131,89,47],[107,11,149]];C=[[67,79,163],[199,103,7],[43,127,139]]
print("3x3 A+B+C",pm(A),pm(B),pm(C),pm(add(A,B,C)))
A=[[7,41,59,97],[83,73,31,17],[67,29,71,37],[47,61,43,53]];B=[[5,19,137,179],[167,149,11,13],[59,41,139,101],[109,131,53,47]]
print("4x4 A+B+1",pm(A),pm(B),pm(add(A,B,o=1)))
A=[[3,13,37,127],[103,61,5,11],[43,17,97,23],[31,89,41,19]];B=[[3,17,53,113],[107,59,7,13],[47,37,83,19],[29,73,43,41]];C=[[7,41,59,97],[83,73,31,17],[67,29,71,37],[47,61,43,53]]
print("4x4 A+B+C",pm(A),pm(B),pm(C),pm(add(A,B,C)))
