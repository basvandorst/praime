# crude independent plausibility check: conditioned model, order 1 (interior points independent),
# endpoints with pair factor of primes > 13 (product to 1e5), averaged over p mod 30030.
import numpy as np, math, json, sympy
d=json.load(open('/home/bas/praime/writeup/data/study/r63.json'))
Q=30030; ps=[2,3,5,7,11,13]
cls=np.array([a for a in range(Q) if math.gcd(a,Q)==1])
phi=len(cls); 
big=list(sympy.primerange(17,100000))
def S(h):  # pair factor over primes >13
    r=1.0
    for p in big:
        r*= (1-(2 if h%p else 1)/p)/(1-1/p)**2
    return r
lam=math.log(10**12)+0.005
rho=Q/(phi*lam)
rough=np.zeros(Q+600,bool)
for a in range(Q+600): rough[a]=math.gcd(a%Q,Q)==1
tot=0; out={}
for g in range(276,501,2):
    # for each class a: endpoint a+g rough, interior rough count k
    end=rough[(cls+g)%Q]
    # interior count
    cs=np.cumsum(rough[:Q+600].astype(int))
    pref=np.concatenate([[0],np.cumsum(np.tile(rough[:Q],2))])
    k=pref[cls+g]-pref[cls+1]
    sh=np.sum(end*rho*S(g)*(1-rho)**k)/phi
    out[g]=sh*d['gaps']
for lo,hi in [(276,330),(332,390),(392,500),(276,500)]:
    a=sum(out[g] for g in out if lo<=g<=hi); b=sum(d['law_per_gap'][str(g)] for g in out if lo<=g<=hi)
    print(lo,hi,round(a,1),round(b,1),round(a/b,3))
