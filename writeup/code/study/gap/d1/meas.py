# For primes p near x: smallest zero height T at which the zeros (Gaussian kernel sigma = kappa/T) give
#  (a) LOC : first odd n>p with R(n)>=0.5 and R(n)>=R(n-2), R(n)>=R(n+2) equals p_next
#  (b) ALL : |R(n) - 1_prime(n)| < 1/2 for every odd n in (p, p_next+2]   (every candidate decided)
# R(n) = normalised smoothed prime density at n from zeros minus the bumps of the known primes <= p.
# "T needed" = smallest T on a geometric grid (ratio 1.12) such that the rule holds at T and at every larger grid T.
import numpy as np, sympy, math, sys, json
from lib import Z, A_zeros
x0 = int(float(sys.argv[1])); npr = int(sys.argv[2]); kappa = float(sys.argv[3]); out = sys.argv[4]
Tmax = 74000.0
Ts = [Tmax/1.12**k for k in range(0, 80)]
Ts = [T for T in Ts if T > 3*x0/400 and T > 30]
p = sympy.nextprime(x0); rows = []
for _ in range(npr):
    q = sympy.nextprime(p); q2 = sympy.nextprime(q); g = q - p
    n = np.arange(p - 1, q2 + 6, 1.0)           # integers; odd ones are the candidates
    known = [r for r in sympy.primerange(int(p*0.98), p + 1)]
    isodd = (n.astype(np.int64) % 2 == 1) & (n > p)
    truth = np.array([sympy.isprime(int(v)) for v in n], float)
    okL = []; okA = []
    for T in Ts:
        s = kappa/T
        B = (A_zeros(n, T, s) - n**-0.5)*np.sqrt(n)*s*math.sqrt(2*math.pi)/np.log(n)
        L = np.log(n)
        for r in known: B -= np.exp(-0.5*((math.log(r) - L)/s)**2)
        est = None
        idx = np.nonzero(isodd)[0]
        for i in idx:
            if i + 2 < len(n) and B[i] >= 0.5 and B[i] >= B[i-2] and B[i] >= B[i+2] - 0.05:
                est = int(n[i]); break
        okL.append(est == q)
        sel = isodd & (n <= q + 2)
        okA.append(bool(np.all(np.abs(B[sel] - truth[sel]) < 0.5)))
    def need(ok):
        Tn = None
        for T, o in zip(Ts, ok):
            if o: Tn = T
            else: break
        return Tn
    rows.append(dict(p=int(p), g=int(g), g2=int(q2 - q), TL=need(okL), TA=need(okA)))
    p = q
json.dump(dict(x0=x0, kappa=kappa, Tgrid_min=Ts[-1], rows=rows), open(out, 'w'))
TL = np.array([r['TL'] if r['TL'] else np.nan for r in rows]); TA = np.array([r['TA'] if r['TA'] else np.nan for r in rows])
g = np.array([r['g'] for r in rows]); x = np.array([r['p'] for r in rows], float)
print("x0=%d kappa=%.1f primes=%d  LOC: solved %d, median T=%.0f, median T*g/x=%.2f | ALL: solved %d, median T=%.0f, median T/x=%.2f" % (
    x0, kappa, npr, np.isfinite(TL).sum(), np.nanmedian(TL), np.nanmedian(TL*g/x), np.isfinite(TA).sum(), np.nanmedian(TA), np.nanmedian(TA/x)))
