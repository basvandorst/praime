"""P1: verify the twisted Voronoi summation formula for d(n), (a,q)=1, a*abar=1 mod q:

 sum_n d(n) e(an/q) f(n)
   = (1/q) int (log(x/q^2)+2 gamma) f
   + (1/q) sum_n d(n) e(-abar n/q) int f(x)(-2 pi Y_0(4 pi sqrt(nx)/q)) dx
   + (4/q) sum_n d(n) e(+abar n/q) int f(x) K_0(4 pi sqrt(nx)/q) dx

f = Gaussian centred at N = 8 sigma, with sigma = 1.7 q^2 so the dual series decays at
rate ~ 2 pi^2 sigma^2/(N q^2) ~ 4 per term (about 12 terms reach 1e-20). Lower integration
limit N-7 sigma > 0: Y_0 is log-singular at 0; the neglected Gaussian tail is ~2e-11.
"""
from mpmath import mp, mpf, exp, log, pi, sqrt, bessely, besselk, quad, euler, fabs, nstr
import json, time
mp.dps = 20

def d(n):
    c = 0; i = 1
    while i*i <= n:
        if n % i == 0: c += 2 if i*i != n else 1
        i += 1
    return c
def ee(t): return exp(2j*pi*t)

def test(a, q, cap=60):
    sig = mpf(17)*q*q/10
    N = 8*sig
    f = lambda x: exp(-(x-N)**2/(2*sig**2))
    pts = [N-7*sig, N, N+12*sig]
    lhs = mp.mpc(0)
    for n in range(1, int(N+12*sig)+1):
        lhs += d(n)*ee(mpf(a)*n/q)*f(n)
    main = quad(lambda x: (log(x/q**2) + 2*euler)*f(x), pts)/q
    ab = pow(a, -1, q) if q > 1 else 0
    sY = mp.mpc(0); sK = mp.mpc(0); used = 0
    for n in range(1, cap+1):
        An = quad(lambda x: f(x)*(-2*pi*bessely(0, 4*pi*sqrt(n*x)/q)), pts)
        Bn = quad(lambda x: f(x)*besselk(0, 4*pi*sqrt(n*x)/q), pts)
        sY += d(n)*ee(mpf(-ab)*n/q)*An
        sK += d(n)*ee(mpf(ab)*n/q)*Bn
        used = n
        if n > 3 and fabs(An)+fabs(Bn) < mpf(10)**(-18): break
    rhs = main + sY/q + 4*sK/q
    return lhs, rhs, fabs(rhs-lhs)/fabs(lhs), used, N, sig

out = []
for (a, q) in [(1,1), (2,5), (3,7), (5,12)]:
    t0 = time.time()
    lhs, rhs, rel, used, N, sig = test(a, q)
    print(f"a/q={a}/{q} N={nstr(N,5)} sig={nstr(sig,4)}: LHS={nstr(lhs,12)} RHS={nstr(rhs,12)} "
          f"rel={nstr(rel,4)} dual={used} ({round(time.time()-t0,1)}s)", flush=True)
    out.append(dict(a=a, q=q, N=str(N), sigma=str(sig), rel=str(rel), dual_terms=used,
                    lhs_re=str(lhs.real), lhs_im=str(lhs.imag),
                    rhs_re=str(rhs.real), rhs_im=str(rhs.imag)))
json.dump(out, open("voronoi.json", "w"), indent=1)
print("P1", "PASS" if all(mpf(o["rel"]) <= mpf("1e-6") for o in out) else "FAIL", flush=True)
