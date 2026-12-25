# Direction-exact model for the hull of (x, N//x), x in [xmin, sqrt N], xmin = 2*icbrt(2N)+1 (the C code's band):
#   V_model(N) = sum_v P_edge(lambda_v),  B_model(N) = sum_v E[(N_first - 1)^+](lambda_v),  lambda_v = 2 n^{3/2}/sqrt N, n = q p'.
# P_edge and E[steps] from the Monte Carlo tables ib2_{1,2}.npy (h42 line model), small/large lambda by the laws.
import numpy as np, json, sys
from math import isqrt, gcd, log, pi
t1 = np.load('ib2_1.npy'); t2 = np.load('ib2_2.npy')
lams = t1[0]; pe = (t1[1]+t2[1])/2; es = (t1[2]+t2[2])/2
ll = np.log(lams)
def icbrt(n):
    r = round(n**(1/3))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r
def interp(x, tab):
    v = np.interp(np.log(x), ll, tab)
    small = x < lams[0]; big = x > lams[-1]
    return v, small, big
def model(N, Lam=100.0):
    xmin = 2*icbrt(2*N) + 1; A = isqrt(N)
    smin = N/A**2; smax = N/xmin**2
    nmax = int((Lam*N**0.5/2)**(2/3)) + 1
    qmax = int((nmax/smin)**0.5) + 1
    V = 0.0; B = 0.0; cnt = 0
    for q in range(1, qmax+1):
        plo = int(np.ceil(smin*q)); phi = min(int(smax*q), nmax//q)
        if phi < plo: continue
        p = np.arange(plo, phi+1)
        if q > 1:
            p = p[np.gcd(p, q) == 1]
        if len(p) == 0: continue
        lam = 2.0*(q*p.astype(float))**1.5/N**0.5
        v, small, big = interp(lam, pe); e, _, _ = interp(lam, es)
        v = np.where(small, 1 - lam/4, v); e = np.where(small, 1.875*lam**-0.5, e)
        v = np.where(big, 8/(3*lam**2), v); e = np.where(big, 8/(3*lam**2), e)
        V += v.sum(); B += e.sum(); cnt += len(p)
    Omega = (2*N)**(1/3)*log(A/xmin)
    tail = (2/pi**2)*Omega*2*Lam**(-4/3)   # continuum tail lambda > Lam for both
    return dict(N=N, xmin=xmin, A=A, V_model=V+tail, B_model=B+tail, ndir=cnt, Omega=Omega,
                V_law=0.69253*N**(1/3)*log(A/xmin), B_law=2**(1/3)*2*11.356/pi**2*N**(1/3)*log(A/xmin))
if __name__ == '__main__':
    k0, k1 = int(sys.argv[1]), int(sys.argv[2])
    out = []
    for k in range(k0, k1+1):
        N = int(round(10**(k/10)))
        r = model(N); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(f'model_{k0}_{k1}.json', 'w'))
