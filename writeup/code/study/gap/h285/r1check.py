"""C6: Proposition R1, exact integers."""
import math, random, json
from sympy import divisors
def nd(Y,M,A): return sum(1 for x in range(1,A+1) if M*min(Y%x, x-(Y%x))<x)
def rhs(Y,M,A):
    tot=0
    for n in range(-(A//M), A//M+1):
        if Y+n<1: continue
        tot+=sum(1 for x in divisors(Y+n) if x<=A and M*abs(n)<x)
    return tot
rnd=random.Random(20261227285+4); rows=[]
for Y0,M in ((10**8,800),(10**9,1200),(10**8,2000)):
    Y=rnd.randrange(Y0,2*Y0); A=math.isqrt(Y)
    l,r=nd(Y,M,A),rhs(Y,M,A)
    rows.append(dict(Y=Y,M=M,nd=l,rhs=r,ok=(l==r)))
    print(rows[-1])
json.dump(rows, open('/tmp/claude-1000/s/132649991495/scratchpad/h285/r1.json','w'), indent=1)
print("mismatches:", sum(0 if r['ok'] else 1 for r in rows), "of", len(rows))
