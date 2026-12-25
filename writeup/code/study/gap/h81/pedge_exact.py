# Exact P_edge for lambda >= 8: P = int_0^1 (sqrt(1+e d)-1)(1-sqrt(1-e(1-d))) dd, e = 8/lambda
from mpmath import mp, mpf, quad, sqrt, taylor
mp.dps = 30
def P(lam):
    e = mpf(8)/lam
    return quad(lambda d: (sqrt(1+e*d)-1)*(1-sqrt(1-e*(1-d))), [0,1])
for lam in [8, 10, 16, 100, 1000]:
    print(lam, P(mpf(lam)))
# reference h76: P(10)=0.02793735564, P(100)=2.667734873e-4, P(1000)=2.666677333e-6
# expansion in e: coefficients of e^n
def Pe(e):
    return quad(lambda d: (sqrt(1+e*d)-1)*(1-sqrt(1-e*(1-d))), [0,1])
c = taylor(Pe, 0, 8)
for n,cn in enumerate(c):
    print(n, cn, cn*mpf(8)**n)   # coefficient of lambda^-n
