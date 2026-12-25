import sys, numpy as np, json, time
sys.path.insert(0,'.')
import mc
mc.rng=np.random.default_rng(int(sys.argv[1]))
out=[]
for mu in [0.2,0.5,1.0,2.0]:
    n=int(sys.argv[2]); ks=np.zeros(n,int)
    for i in range(n):
        npts,k,j=mc.sample(mu); ks[i]=k
    P=(ks>=3).mean(); print(f"mu={mu} Haar P_facet={P:.5f} se={np.sqrt(P*(1-P)/n):.5f}",flush=True); out.append((mu,P,n))
json.dump(out,open(f'haar_ref_{sys.argv[1]}.json','w'))
