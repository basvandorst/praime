from sympy import symbols, solve, Rational, nsimplify, sqrt, simplify
from itertools import permutations
a,b=symbols('a b')
c=1
sols=[]
for J in permutations((-1,0,1)):
    for L in permutations((-1,0,1)):
        K=(-1,0,1)
        pass
        eqs=[]
        for i in range(3):
            k,j,l=K[i],J[i],L[i]
            eqs.append(c**2-4*a*c+2*b*((c-a)*l+c*k-(c+a)*j)+(l*l+k*k-j*j)*b**2)
        S=solve(eqs,[a,b],dict=True)
        for s in S:
            av,bv=s[a],s[b]
            sols.append((J,L,av,bv))
            print("J",J,"L",L,"a/c =",av,"b/c =",bv)
print("total solutions over C:",len(sols))
