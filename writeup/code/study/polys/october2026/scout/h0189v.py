import subprocess, sys
from sympy import isprime
def G(n): return {i:[j for j in range(1,n+1) if j!=i and isprime(i+j) and isprime(i*i+j*j)] for i in range(1,n+1)}
for n in [55,57,46]:
    g=G(n); print(n,'deg0',[v for v in g if not g[v]],'deg1',[(v,g[v]) for v in g if len(g[v])==1])
bad=0
for n in list(range(52,121)):
    out=subprocess.run(['/tmp/prime/scout/h0189',str(n),'20000000'],capture_output=True,text=True,timeout=20).stdout
    if 'FOUND' not in out: continue
    p=list(map(int,out.split(':')[1].split()))
    ok = sorted(p)==list(range(1,n+1)) and all(isprime(a+b) and isprime(a*a+b*b) for a,b in zip(p,p[1:]))
    if not ok: bad+=1; print('BAD',n)
print('verified, bad=',bad)
