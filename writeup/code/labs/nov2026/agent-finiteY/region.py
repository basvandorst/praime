# Explicit zero exclusion from one-sided data H(y) <= B(y) on [1 or Y0, Y1], theta=1/2.
import math, numpy as np, mpmath as mp, sys
from scipy.special import gammainc
mp.mp.dps = 30
LAMS = [0.05,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,4.0,6.0,10.0,15.0,25.0,40.0,60.0,100.0]
CRH = 2+0.57721566490153286061-math.log(4*math.pi)
BHYP = None
W = 0.05; env = np.load('env1e8.npy'); Y1 = 1e8; b = math.log(Y1)
GAM0 = 14.0   # no zero with |gamma| < 14 (classical)
def Nerr(T): return 0.112*math.log(T) + 0.278*math.log(math.log(T)) + 2.51   # Trudgian 2014, T>=e
def Nmain(T): return T/(2*math.pi)*math.log(T/(2*math.pi*math.e)) + 7/8
def Nup(T): return 0.0 if T < GAM0 else Nmain(T) + Nerr(T)
# S1 = sum_rho 1/|rho(1-rho)| <= sum 1/(1/4+g^2) = 2 int_{14}^inf N(t) 2t/(1/4+t^2)^2 dt (parts, N(14)=0)
S1 = 2*float(mp.quad(lambda t: Nup(float(t))*2*t/(0.25+t*t)**2, [GAM0, 100, 1e4, 1e6, mp.inf]))
def nmax(g0, D):  # zeros (with mult.) with |gamma-g0|<=D
    lo = max(g0-D, GAM0)
    return int(math.floor(Nmain(g0+D)+Nerr(g0+D) - (Nmain(lo)-Nerr(lo)) if lo > GAM0 else Nup(g0+D)))
def logsumexp(*xs):
    xs = [x for x in xs if x > -mp.inf]; M = max(xs); return M + mp.log(sum(mp.e**(x-M) for x in xs))
ub = np.arange(len(env))*W; ue = ub+W; ue[-1] = b
def upper(nu, sigma, mode, C0=None, a=None):
    """log of upper bound for |A_{nu-1}(sigma+it)|, any t."""
    lam = sigma-1; R = sigma-0.5; terms = []
    if mode == 'full':      # envelope on [0,b]: 2*int w B^+
        Bp = np.maximum(env, 0)
        pr = gammainc(nu, R*np.minimum(ue, b)) - gammainc(nu, R*ub)
        J = float((Bp*pr).sum()); terms.append(mp.log(2*J) - nu*mp.log(R) if J > 0 else -mp.inf)
    elif mode == 'hyp':     # hypothetical: H <= CRH*sqrt(y) on [1, e^BHYP]
        bb = BHYP
        terms.append(mp.log(2*CRH*mp.gammainc(nu, 0, R*bb, regularized=True)) - nu*mp.log(R))
        terms.append(mp.log(2*S1*mp.gammainc(nu, lam*bb, mp.inf, regularized=True)) - nu*mp.log(lam))
        terms.append(mp.log(S1) - nu*mp.log(mp.sqrt(lam**2+GAM0**2)))
        return logsumexp(*terms)
    else:                   # C0 on [a,b], trivial |h|<=S1 y below a
        pr = mp.gammainc(nu, R*a, R*b, regularized=True)
        terms.append(mp.log(2*C0*pr) - nu*mp.log(R))
        terms.append(mp.log(2*S1*mp.gammainc(nu, 0, lam*a, regularized=True)) - nu*mp.log(lam))
    terms.append(mp.log(2*S1*mp.gammainc(nu, lam*b, mp.inf, regularized=True)) - nu*mp.log(lam))  # y>Y1
    terms.append(mp.log(S1) - nu*mp.log(mp.sqrt(lam**2+GAM0**2)))   # |A(sigma)|
    return logsumexp(*terms)
def rmin(g):  # min Re r_rho over zeros with |gamma|<=g: >= g'^2/(1+g'^2)^2 decreasing for g'>1
    return g*g/(1+g*g)**2
def excluded(beta, g0, mode, rigorous, C0=None, a=None):
    best = None
    for lam in LAMS:
        sigma = 1+lam; d0 = sigma-beta; R = sigma-0.5
        if rigorous:
            for Dfac in [1.05,1.1,1.2,1.4,1.7,2.0,3.0]:
                D = d0*Dfac; n = max(1, nmax(g0, D))
                for m in range(0, 400, 4):
                    TF = n*mp.log(n/(8*mp.e*(m+n)))
                    ok = True
                    for nu in range(m+1, m+n+1):
                        main = TF + mp.log(rmin(g0+D)) - nu*mp.log(d0)
                        far = mp.log(S1) - nu*mp.log(D)
                        if far >= main: ok = False; break
                        low = main + mp.log(1 - mp.e**(far-main))
                        if low <= upper(nu, sigma, mode, C0, a): ok = False; break
                    if ok: return (lam, D, m, n)
        else:   # heuristic: rho0 (and conj) the only zeros off the line; others at distance >= R
            r0 = 1/abs(mp.mpc(beta, g0)*(1-mp.mpc(beta, g0)))
            for nu in range(1, 3000, 1 if lam < 3 else 3):
                main = mp.log(r0) - nu*mp.log(d0)
                far = mp.log(CRH) - nu*mp.log(R)   # others on the line: sum |r| <= C
                if far >= main: continue
                if main + mp.log(1-mp.e**(far-main)) > upper(nu, sigma, mode, C0, a): return (lam, nu)
    return None
if __name__ == '__main__':
    print(f"S1 bound = {S1:.5f}")
    mode = sys.argv[1]; rig = sys.argv[2] == 'rig'
    C0 = float(env[int(math.log(1e6)/W):].max()); a = math.log(1e6)
    for beta in [float(x) for x in sys.argv[3].split(',')]:
        # largest gamma excluded (scan, assume monotone)
        last = None
        for g0 in [14.2, 20, 30, 50, 100, 200, 500, 1e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e12]:
            r = excluded(beta, g0, mode, rig, C0, a)
            if r is None: break
            last = (g0, r)
        print(f"mode={mode} rig={rig} beta={beta}: excluded up to |gamma|={last[0] if last else None} params {last[1] if last else ''}", flush=True)
