import sys, math, random, json
from facets4 import run
R=float(sys.argv[1]); N=int(sys.argv[2]); random.seed(int(sys.argv[3]))
out=[]
for i in range(N):
    r=R*(1+0.1*random.random())
    tot,ndir,vmax2,byn=run(r,0.02)
    c=tot/(2*math.pi**2*r**2.4); out.append((r,tot,c)); print("SWEEP R=%g r=%.5f f3=%d C4=%.5f"%(R,r,tot,c),flush=True)
cs=[c for _,_,c in out]; m=sum(cs)/len(cs); sd=(sum((c-m)**2 for c in cs)/max(1,len(cs)-1))**0.5
print("SWEEPMEAN R=%g N=%d mean=%.5f sd=%.5f se=%.5f"%(R,N,m,sd,sd/len(cs)**0.5))
json.dump(out,open("sweep_%d.json"%int(R),"w"))
