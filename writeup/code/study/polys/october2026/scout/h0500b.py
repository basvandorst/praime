import sys
sys.argv=[sys.argv[0],'0']
exec(open('h0500.py').read().split('res=set()')[0])
from sympy import primerange
LO,LIM=10**15,10**21
PS=list(primerange(11,100)); res=set()
def gen(base,f,primes,i):
    yield base,f
    for j in range(i,len(primes)):
        p=primes[j]; n=base*p; g=dict(f); e=0
        while n<=LIM:
            e+=1; g=dict(f); g[p]=e
            yield from gen(n,g,primes,j+1) if len([k for k in g if k not in(2,3,7)])<2 else [(n,g)]
            n*=p
for P in [None]:
    pass
cnt=0
for base,f in gen(1,{},PS,0):
    a2=1;a=0
    while base*a2<=LIM:
        b3=1;b=0
        while base*a2*b3<=LIM:
            c7=1;c=0
            while base*a2*b3*c7<=LIM:
                n=base*a2*b3*c7
                if n>=LO:
                    cnt+=1; g=dict(f); g.update({2:a,3:b,7:c})
                    if check(n,g): res.add(n)
                c7*=7;c+=1
            b3*=3;b+=1
        a2*=2;a+=1
print(cnt,sorted(res))
