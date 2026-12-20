import sys
from lf import *
e=int(sys.argv[1]); ms=list(map(int,sys.argv[2:]))
for P in primes(e):
    log=logtable(P)
    for m in ms:
        th=zero_angles(P,log,m)
        rp=ratpairs(th)
        print(bin(P)[2:],m,["%.5f"%t for t in th],[(i,j,str(r)) for i,j,r in rp])
