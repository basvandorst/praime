# lib.py numbers on the same subsample as check.py (cell 2, every 20th prime)
import numpy as np
from lib import *
p,g=cell_primes(10**9,10**9+2*10**6); p=p[::20]; g=g[::20]; j=g//2-1
for z in (7,31):
    P=law(p,z); r=np.arange(len(p)); print('z',z,'n',len(p),'LL %.4f hit %.4f'%(np.mean(-np.log2(P[r,j])),np.mean(P.argmax(1)==j)))
