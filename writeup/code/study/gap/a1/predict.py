# data-free prediction: pseudo-primes = random integers of the cell coprime to 97#; truth = level-97 product law
import sys,json,numpy as np
from lib import *
a=int(float(sys.argv[1])); b=int(float(sys.argv[2])); out=sys.argv[3]
rng=np.random.default_rng(12345)
n=rng.integers(a,b,400000); ok=np.ones(len(n),bool)
for l in SMALL: ok&=n%l!=0
n=n[ok][:20000]; N=len(n)
ZS=[2,3,5,7,11,13,31,97]
res={'N':N}
T=[law(n[s:s+5000],97) for s in range(0,N,5000)]
def run(fn):
    ce=0;hit=0;se=0
    for i,s in enumerate(range(0,N,5000)):
        P=fn(n[s:s+5000]); t=T[i]
        ce+=np.sum(-t*np.log2(np.maximum(P,1e-300)))
        se+=np.sum(-P*np.log2(np.maximum(P,1e-300)))
        hit+=np.sum(t[np.arange(len(P)),P.argmax(1)])
    return dict(ce=float(ce/N),selfH=float(se/N),hit=float(hit/N))
res['expo']=run(expo)
for z in ZS: res['z%d'%z]=run(lambda q,z=z: law(q,z))
json.dump(res,open(out,'w'),indent=1)
for k,v in res.items():
    if k!='N': print(k,'CE %.4f selfH %.4f hit %.4f'%(v['ce'],v['selfH'],v['hit']))
