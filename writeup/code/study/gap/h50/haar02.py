import sys, numpy as np, json
sys.path.insert(0,'.')
import mc
mc.rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); mu=float(sys.argv[3])
ks=np.zeros(n,int)
for i in range(n):
    npts,k,j=mc.sample(mu); ks[i]=k
P=(ks>=3).mean(); print(f"mu={mu} n={n} Haar P_facet={P:.5f} se={np.sqrt(P*(1-P)/n):.5f}",flush=True)
