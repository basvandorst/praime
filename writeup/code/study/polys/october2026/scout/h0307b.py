import gmpy2,time,sys
import numpy as np
from sympy import primerange
e=int(sys.argv[1]); lim=int(sys.argv[2]); lo=int(sys.argv[3])
def S(x):
    s=gmpy2.digits(x); return int((np.frombuffer(s.encode(),dtype=np.uint8)-48).sum(dtype=np.int64))
Q=gmpy2.mpz(2)**e-1
SQ=S(Q); print("SQ",SQ, SQ%9, int(Q%9))
t=time.time()
for P in primerange(lo,lim):
    d=S(P*Q)-sum(map(int,str(P)))-SQ
    print(P,d,flush=True)
    if d>=0 and d%7==0:
        print("P",P,"M",d//7,"SPQ",d+SQ+sum(map(int,str(P))),time.time()-t,flush=True); break
    if time.time()-t>100: print("stop at",P); break
