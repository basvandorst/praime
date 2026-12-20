from sympy import isprime, nextprime
c=835589088973
ps=[c]
while len(ps)<10: ps.append(nextprime(ps[-1]))
A=[c+2*x for x in (0,18,23,57,59)]; B=[c+2*x for x in (3,9,32,50,63)]
print(sorted(A+B)==ps, all(isprime(p) for p in ps), nextprime(c-200)<=c and isprime(c), [sum(a**k for a in A)-sum(b**k for b in B) for k in range(1,6)])
print(A);print(B)
