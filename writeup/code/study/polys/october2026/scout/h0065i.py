from sympy import isprime, nextprime, prevprime
c=19765897565467
ps=[c]
while len(ps)<12: ps.append(nextprime(ps[-1]))
A=[c+2*x for x in (0,8,11,27,30,38)]; B=[c+2*x for x in (2,3,18,20,35,36)]
print(sorted(A+B)==ps, all(isprime(p) for p in ps), [sum(a**k for a in A)-sum(b**k for b in B) for k in range(1,7)])
print(A);print(B); print(prevprime(c), nextprime(ps[-1]))
