from sympy import factorint, isprime
from collections import Counter
import sys
N=int(sys.argv[1]); hits=[]
for n in range(4,N+1):
    if isprime(n): continue
    f=factorint(n); F=Counter()
    for p,a in f.items():
        for q,b in factorint((p**(2*a+1)-1)//(p-1)).items(): F[q]+=b
    ph=1
    for q,b in F.items(): ph*=(q-1)*q**(b-1)
    if ph==n*(n+1): hits.append(n)
print(hits)
