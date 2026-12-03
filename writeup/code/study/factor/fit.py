import math, random
from math import gcd, isqrt
from collections import Counter, defaultdict

def rprime(N):
    r = round(N ** (1/3)); sN=math.sqrt(N); Q0,Q1=sN,2*sN
    valid=defaultdict(set)
    amax=isqrt(r)+1
    for a in range(1, amax):
        bmin=max(a, int(0.8*a)); bmax=min(r//a, int(4.4*a)+1)
        for b in range(bmin, bmax+1):
            if not (0.8*a <= b <= 4.4*a): continue
            if gcd(a,b)!=1: continue
            k=a*b
            if 16*k<=r: continue
            x0=isqrt(4*k*N); x0 += (x0*x0<4*k*N)
            disc=(x0+1)**2-4*a*b*N
            if disc<0: continue
            s=math.sqrt(disc)
            lo=((x0+1)-s)/(2*a); hi=((x0+1)+s)/(2*a)
            if hi<Q0 or lo>Q1: continue
            valid[a].add(b)
    byG=defaultdict(int)
    for a,bs in valid.items():
        for b in bs:
            if (b+1) in bs:
                g1=isqrt(4*a*b*N); g1+=(g1*g1<4*a*b*N)
                g2=isqrt(4*a*(b+1)*N); g2+=(g2*g2<4*a*(b+1)*N)
                byG[g2-g1]+=1
    return max(byG.values()) if byG else 0

pts=[]  # (N, rp)
for e in range(9,24):
    N=10**e; rp=rprime(N); pts.append((N,rp))
    print("1e%d  rp=%d" % (e,rp), flush=True)
random.seed(11)
for e in [10,11,13,15,17,19,21]:
    N=random.randrange(10**e,10**(e+1)); rp=rprime(N); pts.append((N,rp))
    print("%.3e R rp=%d"%(N,rp), flush=True)

# log-log fit  ln rp = c ln N + d
import statistics
xs=[math.log(N) for N,rp in pts if rp>0]
ys=[math.log(rp) for N,rp in pts if rp>0]
n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
c=sxy/sxx; d=my-c*mx
# residual std
res=[y-(c*x+d) for x,y in zip(xs,ys)]
rstd=statistics.pstdev(res)
print("\nPOWER fit: ln rp = %.4f ln N + %.3f   (exponent c=%.4f, 1/c=%.2f)"%(c,d,c,1/c))
print("   residual std(ln) = %.4f ; implied r' = %.3f * N^%.4f"%(rstd, math.exp(d), c))
print("   1/15 = %.4f   1/14=%.4f  1/16=%.4f  1/12=%.4f"%(1/15,1/14,1/16,1/12))

# log-linear fit ln? no: rp = A + B ln N  (to compare power vs log)
X=[math.log(N) for N,rp in pts]; Y=[rp for N,rp in pts]
n=len(X); mX=sum(X)/n; mY=sum(Y)/n
Sxx=sum((x-mX)**2 for x in X); Sxy=sum((x-mX)*(y-mY) for x,y in zip(X,Y))
B=Sxy/Sxx; A=mY-B*mX
resL=[y-(A+B*x) for x,y in zip(X,Y)]
# compare in rp-space: power model predicted rp
resP=[rp-math.exp(d)*N**c for N,rp in pts]
print("\nLOG model  r'=%.2f + %.3f ln N : RMS(rp) = %.3f"%(A,B,statistics.pstdev(resL)))
print("POWER model r'=%.3f N^%.4f    : RMS(rp) = %.3f"%(math.exp(d),c,statistics.pstdev(resP)))
print("\n%-12s %4s %7s %8s %8s"%("N","rp","N^1/15","1.3N^1/15","rp/N^1/15"))
for N,rp in pts:
    print("%-12.3e %4d %7.2f %8.2f %8.3f"%(N,rp,N**(1/15),1.3*N**(1/15),rp/N**(1/15)))
