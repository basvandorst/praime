# Heuristic prediction (before any test computation): deterministic square-shift count c1(k) for k ~ b p,
# expected via 1/ln p density (no singular series, C = 1), Poisson assumption E[c1^2] = mu^2 + mu.
import numpy as np, math
x1, x2 = 300000, 400000; xc = math.sqrt(x1 * x2); N = 3920; lnp = math.log(xc)
def mu_count(k, b, shiftmult, modcond):
    # primes p = (k - n)/b with n = shiftmult*m^2 (both signs), p in [x1,x2]; modcond(k, sign) -> fraction of m admissible
    tot = 0.0
    for sg in (+1, -1):
        # n = sg*shiftmult*m^2 ; p = (k - n)/b in [x1, x2]  -> n in [k - b x2, k - b x1]
        lo, hi = k - b * x2, k - b * x1
        if sg > 0: lo2, hi2 = max(lo, 0), hi
        else: lo2, hi2 = max(-hi, 0), -lo
        if hi2 <= lo2: continue
        mmax = math.sqrt(hi2 / shiftmult); mmin = math.sqrt(lo2 / shiftmult)
        tot += (mmax - mmin) * modcond(k, sg) / lnp
    return tot
def cond5(k, sg):
    r = k % 5
    if r == 0: return 0.2
    return 0.4 if r in (1, 4) else 0.0
def cond3(k, sg):
    r = k % 3
    if r == 0: return 1/3
    if sg > 0: return 2/3 if r == 1 else 0.0
    return 2/3 if r == 2 else 0.0
def cond4(k, sg):   # n = sg*m^2, m odd; p = 1 mod 4 needs k mod 16 condition: half of odd m when admissible
    if sg > 0: return 0.25 if k % 8 == 5 else 0.0   # k = 5 mod 8: half of odd m -> 1/4 of all m
    return 0.25 if k % 16 in (3, 11) else 0.0
def cond2(k, sg):
    if sg > 0: return 0.5 if k % 8 == 3 else 0.0  # m odd
    return 0.5 if k % 8 == 1 else 0.0
for b, mult, cond, rlo, rhi, cls in ((5, 4, cond5, 4.5, 5.5, 1), (3, 4, cond3, 2.7, 3.4, 3), (4, 1, cond4, 3.6, 4.3, None), (2, 1, cond2, 1.8, 2.25, None)):
    ks = np.arange(int(rlo * xc) | 1, int(rhi * xc), 2)
    ks = ks[::97]
    for par in (1, 3):
        kk = ks[ks % 4 == par]
        mus = np.array([mu_count(int(k), b, mult, cond) for k in kk])
        vdet = ((mus ** 2) ).mean() / N   # E[c1^2 - c1] = mu^2 under Poisson
        print('b=%d band [%.1f,%.1f] k=%d mod 4: mean mu %.2f, max mu %.1f, Vdet(C=1) = %.4f, Vdet(C^2=2) = %.4f' % (b, rlo, rhi, par, mus.mean(), mus.max(), vdet, 2 * vdet))
