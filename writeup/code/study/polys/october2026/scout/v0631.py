import numpy as np
from math import isqrt
N=200_000_000
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,isqrt(N)+1):
    if s[i]: s[i*i::i]=False
pr=np.nonzero(s)[0]
for q in (30,60,90):
    r=(pr%q==1)
    w=r[:-3]&r[1:-2]&r[2:-1]&r[3:]
    i=np.argmax(w)
    print(q,pr[i:i+4].tolist() if w.any() else None)
