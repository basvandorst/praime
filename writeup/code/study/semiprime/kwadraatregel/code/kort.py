import math
from fractions import Fraction as Fr
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10),(13225,14),(43681,15)]
def det(M):
    M=[[Fr(x) for x in r] for r in M]; n=len(M); d=Fr(1)
    for c in range(n):
        piv=next((r for r in range(c,n) if M[r][c]!=0),None)
        if piv is None: return 0
        if piv!=c: M[c],M[piv]=M[piv],M[c]; d=-d
        d*=M[c][c]
        for r in range(c+1,n):
            if M[r][c]:
                t=M[r][c]/M[c][c]; M[r]=[a-t*b for a,b in zip(M[r],M[c])]
    return d
out={k:[] for k in "abcdefj"}
for n,f in PAREN:
    m=math.isqrt(n)
    if m<=115: out['a'].append((m, int(det([[math.gcd(i,j) for j in range(1,m+1)] for i in range(1,m+1)])), (m-2*f+1)**2))
    out['b'].append((m, sum(1 for a in range(m) for b_ in range(m) for c in range(m) for d in range(m) if math.gcd(a*d-b_*c,m)==1) if m<=21 else None, m*(m+1-2*f)**2*(m+1+2*f)))
    out['c'].append((m, sum(math.gcd(k,m) for k in range(1,m+1)), 4*m-4*f+1))
    out['d'].append((m, sum(d*d for d in range(1,m+1) if m%d==0), n+4*f*f-2*m+1))
    out['e'].append((m, len({k*k%m for k in range(m)}), (m+2*f+1)//4))
    out['f'].append((m, sum(k*k%m for k in range(m)), None))
    out['j'].append((m, sum(1 for x in range(m) for y in range(m) if math.gcd(math.gcd(x,y),m)==1), n+1+2*m-4*f*f))
for k,v in out.items(): print(k, v)
