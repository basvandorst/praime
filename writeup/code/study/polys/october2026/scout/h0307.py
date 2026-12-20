import gmpy2,time,sys
t=time.time()
Q=gmpy2.mpz(2)**136279841-1
s=gmpy2.digits(Q)
print(len(s),time.time()-t,flush=True)
import numpy as np
a=np.frombuffer(s.encode(),dtype=np.uint8)-48
print(int(a.sum()),time.time()-t)
