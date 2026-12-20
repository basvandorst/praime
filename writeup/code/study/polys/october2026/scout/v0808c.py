import sys
from gmpy2 import mpz, is_prime, isqrt
from sympy import factorint, divisors
def window_count(p):
    N=p-1
    lo=isqrt((N)//2); hi=isqrt(N)
    f=factorint(N)
    ds=divisors(N)
    cnt=0; bs=[]
    for b in ds:
        if b*b<=N and 2*b*b>N:
            c=N//b-b
            if 0<=c<b: cnt+=1; bs.append(b)
    return cnt,f,bs
out=[]
for fn in sys.argv[1:]:
    for line in open(fn):
        v=int(line.split()[0])
        if not is_prime(v): continue
        c,f,bs=window_count(v)
        out.append((c,v,f))
out.sort(reverse=True)
print("palprimes:",len(out))
for c,v,f in out[:10]: print(c,v,dict(f))
