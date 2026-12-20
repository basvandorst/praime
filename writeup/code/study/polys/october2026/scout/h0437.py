import sys,math
from sympy import factorint, divisors, n_order, cyclotomic_poly, isprime, discrete_log
from sympy.abc import x
M=int(sys.argv[1])
Q=[]
for e in divisors(M):
    v=int(cyclotomic_poly(e,x).subs(x,2))
    for q in factorint(v,limit=10**7):
        if q>2 and isprime(q) and n_order(2,q)==e: Q.append((q,e))
Q=sorted(set(Q))
print(len(Q),'primes',file=sys.stderr)
pw={}
for q,e in Q:
    pw[q]={pow(2,i,q):i for i in range(e)}
best=(0,None)
for pr in range(1,M,2):
    if math.gcd(pr,M)!=1: continue
    cov=bytearray(M)
    for q,e in Q:
        t=(pow(2,pr+1,q)-1)%q
        if t in pw[q]:
            r=pw[q][t]
            for k in range(r,M,e): cov[k]=1
    c=sum(cov)
    if c>best[0]: best=(c,pr)
    if c==M: print('FULL p mod',M,'=',pr); break
print('best',best,'of',M)
