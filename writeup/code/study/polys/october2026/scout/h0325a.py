import gmpy2, time, sys
from gmpy2 import mpz
P=mpz(1); p=2; ps=[]
while True:
    if len(str(P*p))>3318: break
    P*=p; ps.append(p); p=int(gmpy2.next_prime(p))
Pmax=ps[-1]; print('Pmax',Pmax,'P# digits',len(str(P)))
Q=mpz(1); q=int(gmpy2.next_prime(Pmax))
while q<2000000: Q*=q; q=int(gmpy2.next_prime(q))
k0=10**21+714; t=time.time(); n=0
for k in range(k0, k0+10**6):
    y=k*P+1
    if gmpy2.gcd(y,Q)!=1: continue
    n+=1
    if gmpy2.is_strong_prp(y,3):
        print('k',k,'digits',len(str(y)),'tests',n,'bpsw',gmpy2.is_bpsw_prp(y),time.time()-t); break
    if time.time()-t>100: print('timeout',k,n); break
