import sys; sys.path.insert(0,"/home/bas/praime/writeup/code/study/gap/h267")
import math, numpy as np
from piece import piece
def curve(Y,x0,capf=4.0):
    ell,D,rem,Psi=piece(Y,x0)
    cap=max(16,int(capf*ell)); part=0.0; devs=[abs(0.0-Psi)]
    for m in range(1,cap+1):
        ph=((m*rem)%D).astype(np.float64)/D
        part+=-float(np.sum(np.sin(2.0*math.pi*ph)))/(math.pi*m)
        devs.append(abs(part-Psi))
    nint=int(np.count_nonzero(rem==0))
    return ell,Psi,nint,devs
for Y in (10**8,10**10):
    A=math.isqrt(Y); divs=[d for d in range(A//2+1,A+1) if Y%d==0]
    print("Y=%d divisors in top block: %s"%(Y,divs))
    for d in divs[:4]:
        ell,Psi,nint,devs=curve(Y,d)
        tail=devs[int(0.75*len(devs)):]
        print("  x0=%-7d ell=%-5d integer pts=%d  Psi=%+.4f  dev[0]=%.3f  tail mean %.3f  tail min %.3f  devcap=%.3f"%(
            d,ell,nint,Psi,devs[0],float(np.mean(tail)),float(np.min(tail)),devs[-1]))
    # one random x0 for contrast
    import random; r=random.Random(7)
    x0=r.randrange(A//2+1,A+1)
    while Y%x0==0: x0=r.randrange(A//2+1,A+1)
    ell,Psi,nint,devs=curve(Y,x0); tail=devs[int(0.75*len(devs)):]
    print("  RANDOM x0=%-7d ell=%-5d integer pts=%d  Psi=%+.4f  tail mean %.4f  dev[cap]=%.4f"%(
        x0,ell,nint,Psi,float(np.mean(tail)),devs[-1]))
