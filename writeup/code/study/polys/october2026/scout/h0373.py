import gmpy2, sys, time
def ds(x): return sum(map(int,str(x)))
def f_small(X):
    if X<=0: return 0
    return sum(1 for p in range(max(1,X-9*len(str(X))-9),X) if p+ds(p)==X)
def f_dec(s):
    k=len(s); n_ds=sum(s.count(c)*int(c) for c in '123456789')
    a=1
    while 10**a<9*k: a+=1
    assert a<k
    t=int(s[-a:]); sm=n_ds-ds(t)
    ms=s[:-a]; j=len(ms)-len(ms.rstrip('0'))
    sm1=sm-1+9*j
    return f_small(t-sm)+f_small(sm1+9*a-(t+1))
import random
for _ in range(3000):
    n=random.randint(100,10**7)
    assert (f_dec(str(n))==0)==(f_small(n)==0), n
print('theorem check ok')
for e in [int(x) for x in sys.argv[1:]]:
    t0=time.time(); s=gmpy2.digits(gmpy2.mpz(2)**e-1)
    print(e,len(s),'self' if f_dec(s)==0 else 'not self', round(time.time()-t0,1)); sys.stdout.flush()
