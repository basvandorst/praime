import numpy as np, math, json
from mpmath import mp, mpf, sqrt, diff, factorial
mp.dps=40
Y=10**14
# (i) P1 at held-out scale
def f(kk,n,j,m=1): return 2*m*sqrt(mpf(Y)*(n*kk+j)/kk)
K0=int(1.1447*Y**(1.0/6)); k1=max(2,int(0.44*(Y**(1.0/6))**0.5))
bad=0; tot=0; spreads=[]
K=max(4,K0//2)
for n in (1,2,3):
    for jf in (0.9,0.5,0.05):
        j=max(1,int(jf*K))
        for r in (1,2,3,4):
            vs=[]
            for kk in (K,int(1.3*K),int(1.7*K),2*K):
                if kk<=j: continue
                d=diff(lambda t: f(t,n,j), mpf(kk), r)
                vs.append(float(d*mpf(kk)**(r+1)/(mpf(j)*sqrt(mpf(Y)/n))/((-1)**r*factorial(r))))
            if vs:
                tot+=1; spreads.append(max(vs)/min(vs))
                if max(vs)/min(vs)>4 or min(vs)<=0: bad+=1
print("HELD OUT Y=1e14, K0=%d"%K0)
print("(i) P1: violations %d of %d; max spread %.3f; ratio range [%.3f,%.3f]"%(
      bad,tot,max(spreads),min(spreads),max(spreads)))
# (ii) P8 at held-out scale
def Gk(m,j,k,l):
    x=np.arange(1,l+1,dtype=np.float64)
    return np.exp(-2j*np.pi*m*j*x/k).sum()
Ycr=0.88*Y**(1.0/3)
out={}
for jf in (0.3,0.5):
    j=max(1,int(jf*K0))
    ks=[k for k in range(max(k1,j+1),K0+1)]
    ws=np.array([Gk(1,j,k,max(1,int(round(Ycr/k)))) for k in ks])
    a=np.abs(ws); tv=np.abs(np.diff(ws)).sum()
    out[jf]=tv/a.mean()
    print("(ii) j=%.1fK0: mean|w|=%.3f  TV=%.1f  TV/mean=%.2f"%(jf,a.mean(),tv,tv/a.mean()))
prev={0.3:79.473,0.5:48.978}; K0p=114
for jf in (0.3,0.5):
    e=math.log(out[jf]/prev[jf])/math.log(K0/K0p)
    print("     exponent 1e12->1e14 at j=%.1fK0: %.3f  (registered band [0.7,1.3]: %s)"%(
          jf,e,"HOLDS" if 0.7<=e<=1.3 else "FAILS"))
print("     predicted TV/mean in [90,200] at j=0.3K0: got %.1f -> %s"%(
      out[0.3],"HOLDS" if 90<=out[0.3]<=200 else "FAILS"))
json.dump({'K0':K0,'P1_bad':bad,'P1_tot':tot,'TV_mean':{str(k):v for k,v in out.items()}},open('held.json','w'),indent=1)
