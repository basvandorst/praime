import math, random
from math import gcd, isqrt
from collections import Counter, defaultdict

def winner(N):
    r=round(N**(1/3)); sN=math.sqrt(N); Q0,Q1=sN,2*sN
    byG=defaultdict(list); amax=isqrt(r)+1
    for a in range(1,amax):
        bs=[]
        for b in range(max(a,int(0.8*a)),min(r//a,int(4.4*a)+1)+1):
            if not(0.8*a<=b<=4.4*a) or gcd(a,b)!=1: continue
            k=a*b
            if 16*k<=r: continue
            x0=isqrt(4*k*N); x0+=(x0*x0<4*k*N)
            disc=(x0+1)**2-4*a*b*N
            if disc<0: continue
            s=math.sqrt(disc); lo=((x0+1)-s)/(2*a); hi=((x0+1)+s)/(2*a)
            if hi<Q0 or lo>Q1: continue
            bs.append(b)
        bset=set(bs)
        for b in bs:
            if (b+1) in bset:
                g1=isqrt(4*a*b*N); g1+=(g1*g1<4*a*b*N)
                g2=isqrt(4*a*(b+1)*N); g2+=(g2*g2<4*a*(b+1)*N)
                byG[g2-g1].append((a,b))
    if not byG: return None
    G,cl=max(byG.items(),key=lambda kv:len(kv[1])); cl=sorted(cl)
    das=[cl[i+1][0]-cl[i][0] for i in range(len(cl)-1)]
    dbs=[cl[i+1][1]-cl[i][1] for i in range(len(cl)-1)]
    (dq,dp),_=Counter(zip(das,dbs)).most_common(1)[0]
    ac=sum(a for a,b in cl)/len(cl)
    return len(cl),dp,ac

print("%-11s %4s %3s %7s %6s %9s %8s"%("N","rp","p","a_c","rho","pred","rp/pred"))
def run(N,lab=""):
    w=winner(N)
    if not w: return
    rp,p,ac=w
    rho=ac/N**(1/6)
    pred=math.sqrt(2)*p**2.5*rho**3
    print("%-11s %4d %3d %7.1f %6.3f %9.2f %8.3f"%(f"{N:.2e}{lab}",rp,p,ac,rho,pred,rp/pred))
for e in range(9,23): run(10**e)
print("--- randoms ---")
random.seed(11)
for e in [10,12,14,16,18,20]:
    run(random.randrange(10**e,10**(e+1)),"R")
