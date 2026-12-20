from sympy import isprime, nextprime
for c in [5147291472251,9871513645031,10472160778931,21858296352821]:
    ps=[c]
    while len(ps)<10: ps.append(nextprime(ps[-1]))
    A=[c+o for o in (0,26,62,108,120)]; B=[c+o for o in (8,12,80,90,126)]
    ok=sorted(A+B)==ps and all(isprime(p) for p in ps)
    print(c, ok, [sum(a**k for a in A)==sum(b**k for b in B) for k in range(1,6)])
    print(" A",A); print(" B",B)
