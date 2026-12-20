import gmpy2, time
from gmpy2 import mpz
t=time.time()
N,M=1888529,944264
p=mpz(10)**N-mpz(10)**M-1
s=gmpy2.digits(p)
print("p digits",len(s),"zeros in p",s.count('0'))
q=gmpy2.digits(p*p)
print("p^2 digits",len(q),"zeros",q.count('0'),"ratio",q.count('0')/len(q),"t",time.time()-t)
import itertools
print([(k,len(list(g))) for k,g in itertools.groupby(q)][:12])
