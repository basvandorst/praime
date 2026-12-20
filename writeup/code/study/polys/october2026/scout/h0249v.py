from sympy import isprime
c,a,b=320515678943,3000000,4554
M=[[c-b,c+a+b,c-a],[c-a+b,c,c+a-b],[c+a,c-a-b,c+b]]
for r in M: print(*r)
L=[x for r in M for x in r]
s=3*c
lines=[sum(r) for r in M]+[sum(M[i][j] for i in range(3)) for j in range(3)]+[M[0][0]+M[1][1]+M[2][2],M[0][2]+M[1][1]+M[2][0]]
print("lines all equal", set(lines)=={s}, "distinct", len(set(L))==9)
print("all prime", all(isprime(x) for x in L), "all pandigital", all(set(str(x))==set("0123456789") for x in L))
print("sum", s, "pandigital", set(str(s))==set("0123456789"), "composite", not isprime(s), "< Rosa 1530758629047", s<1530758629047)
