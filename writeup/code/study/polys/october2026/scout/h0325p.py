import gmpy2, time
from gmpy2 import mpz, powmod, gcd
ps=[]; p=2
while p<=7723: ps.append(p); p=int(gmpy2.next_prime(p))
P=mpz(1)
for q in ps: P*=q
k=10**21+1245; N=k*P+1; N1=N-1
F=mpz(1); Fs=[]
for q in reversed(ps):
    F*=q; Fs.append(q)
    if F*F>N: break
print('using',len(Fs),'primes, F digits',len(str(F)))
t=time.time(); a=3
assert powmod(a,N1,N)==1
b=powmod(a,N1//F,N)
ok=True
for q in Fs:
    c=powmod(b,F//q,N)
    if gcd(c-1,N)!=1: ok=False; print('fail q',q); break
print('Pocklington proof', ok, round(time.time()-t,1))
