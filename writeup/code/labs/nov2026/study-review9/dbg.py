import numpy as np, math, theory as T
S = T.setup(2310, 10**7, 9*10**7)
def brute(d, Q=2310):
    out=0.0
    for p in T.PR[:5000]:
        p=int(p)
        if Q%p==0: continue
        nu=len({0,2%p,d%p,(d+2)%p}); out+=math.log((1-nu/p)/(1-2/p)**2)
    return math.exp(out)
for c in (1386, 30, 924):
    Fc, rho, d = T.F(S, c)
    n=S['n']
    print(c, Fc, 'mean rho-1', (rho-1).mean(), 'min/max', rho.min(), rho.max())
    i=np.argsort(rho)[:3]
    for j in i: print('   ', d[j], rho[j], brute(int(d[j])))
