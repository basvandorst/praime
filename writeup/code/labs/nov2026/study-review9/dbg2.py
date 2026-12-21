import numpy as np, math, theory as T
S = T.setup(2310, 10**7, 9*10**7)
n=S['n']; w=S['w']
for c in (1386, 30, 924, 6, 1380):
    Fc, rho, d = T.F(S, c)
    k=np.arange(-(n-1),n); wt=w[np.abs(k)]
    parts=[]
    for K0 in (0, 1, 10, 100, 1000, 10000, n):
        m=np.abs(k)<=K0; parts.append(round(float(np.sum(wt[m]*(rho[m]-1))),3))
    print(c, parts, 'w0', round(w[0],2), 'rho near 0', [round(x,4) for x in rho[n-3:n+2]], d[n-3:n+2])
