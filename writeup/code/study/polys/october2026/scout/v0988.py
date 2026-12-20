import re, math
from sympy import isprime
txt=open('/tmp/prime/scout/a308357_1.txt').read()
for line in txt.splitlines():
    m=re.match(r'(\d+)! = (.*)',line.strip())
    if not m: continue
    k=int(m.group(1)); terms=re.findall(r'(\d+)\^(\d+)',m.group(2))
    ps=[int(p) for p,e in terms]; es={int(e) for p,e in terms}; terms=[(int(p),int(e)) for p,e in terms]
    ok=len(es)==1 and sum(p**int(e) for p,e in terms)==math.factorial(k) and all(isprime(p) for p in ps) and len(set(ps))==len(ps)
    print('k=%d n=%s primes=%d distinct=%s all prime=%s sum ok=%s'%(k,es,len(ps),len(set(ps))==len(ps),all(isprime(p) for p in ps),sum(p**int(e) for p,e in terms)==math.factorial(k)))
