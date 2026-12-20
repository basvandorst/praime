import sys
from lf import *
from gauss import gauss_angles
e=int(sys.argv[1]); m=int(sys.argv[2]); w=int(sys.argv[3])
for Ps in sys.argv[4:]:
    P=int(Ps,2); th=zero_angles(P,logtable(P),m)
    print(Ps,["%.6f"%t for t in th]); print("   w*theta:",["%.6f"%((w*t)%1) for t in th])
k=minlift(e,m)
if k: print("gauss over F_2^%d"%k,{j:"%.6f"%v[1] for j,v in gauss_angles(k,m).items()})
