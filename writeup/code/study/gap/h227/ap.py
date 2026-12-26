"""h227 empirical: the AP structure of sub-piece slopes, continued-fraction sharing,
block-merge tolerance, and the DOMAIN of the sub-piece method, on real degree-2 ladder pieces.
Exact Fraction arithmetic throughout; brute force as the reference for located sets.
"""
import json
from fractions import Fraction as F

def piece(Y, x0):
    """Taylor data of Y/x at x0 and the degree-2 piece length."""
    A, B, C = F(Y, x0**3), F(-Y, x0**2), F(Y, x0)
    ell = int((F(x0)**4 / Y) ** F(1, 1) ** 1) if False else int(round((x0**4 / Y) ** (1/3)))
    return A, B, C, max(ell, 1)

def cf(fr, nmax=64):
    """Continued fraction of a Fraction, with convergent denominators."""
    a, p0, p1, q0, q1, out, qs = fr, 0, 1, 1, 0, [], []
    for _ in range(nmax):
        ai = a.numerator // a.denominator
        out.append(ai)
        p0, p1 = p1, ai * p1 + p0
        q0, q1 = q1, ai * q1 + q0
        qs.append(q1)
        a = a - ai
        if a == 0: break
        a = 1 / a
    return out, qs

def shared_prefix(u, v):
    k = 0
    for x, y in zip(u, v):
        if x != y: break
        k += 1
    return k

res = {'pieces': [], 'domain': []}
# --- domain of the sub-piece method: ell' = (A2 M)^(-1/2) >= 1 needs x >= Y^(1/3) ---
for Y in (10**8, 10**10, 10**12):
    for frac in (0.2, 0.30, 1/3, 0.4, 0.5):
        x0 = int(Y**frac)
        A2 = F(Y, x0**3)
        lp_max = float(A2) ** -0.5                 # ell' at M = 1, the largest possible
        res['domain'].append(dict(Y=Y, theta=round(frac, 4), x0=x0,
                                  A2=float(A2), ell_prime_max=round(lp_max, 4),
                                  usable=bool(lp_max >= 1)))
# --- AP structure, CF sharing, block merge, at the top of the band where it IS usable ---
for Y, fr in ((10**10, 0.5), (10**12, 0.5), (10**12, 0.42), (10**14, 0.5)):
    x0 = int(Y**fr)
    A, B, C, ell = piece(Y, x0)
    M = max(int(round(float(F(Y, x0**3)) ** (-1/3))), 1)     # M = A2^(-1/3) (the optimum)
    lp = max(int((float(A) * M) ** -0.5), 1)                 # ell' = (A M)^(-1/2)
    m = max(ell // lp, 1)
    delta = 2 * A * lp
    # P1: exact AP of slopes and offsets
    bad_slope = bad_off = 0
    for i in range(min(m, 400)):
        alpha_i = 2 * A * i * lp + B
        if alpha_i != B + i * delta: bad_slope += 1
        if A*(i*lp)**2 + B*(i*lp) + C != C + B*(i*lp) + A*(i*lp)**2: bad_off += 1
    # P2: CF sharing between consecutive slopes
    sh, ratios = [], []
    for i in range(min(m - 1, 120)):
        f0 = (B + i * delta) % 1
        f1 = (B + (i + 1) * delta) % 1
        c0, q0 = cf(f0); c1, q1 = cf(f1)
        k = shared_prefix(c0, c1)
        sh.append(k)
        ratios.append(float(q0[k - 1]) / lp if k >= 1 else 0.0)
    sh.sort(); ratios.sort()
    # P3: block merge residual, should be w^2/M
    merge = []
    for w in (1, 2, 4, 8):
        resid = float(A) * (w * lp) ** 2
        merge.append(dict(w=w, resid=round(resid, 6), w2_over_M=round(w * w / M, 6),
                          ratio=round(resid / (w * w / M), 4)))
    res['pieces'].append(dict(
        Y=Y, theta=fr, x0=x0, ell=ell, M=M, ell_prime=lp, m=m,
        delta=float(delta), delta_inv_sqrt=round(float(delta) ** -0.5, 2),
        ell_prime_over_delta_inv_sqrt=round(lp / float(delta) ** -0.5, 4),
        ap_slope_failures=bad_slope, ap_offset_failures=bad_off,
        shared_pq_median=sh[len(sh)//2] if sh else None,
        shared_q_over_ellprime_median=round(ratios[len(ratios)//2], 4) if ratios else None,
        shared_q_over_ellprime_min=round(ratios[0], 4) if ratios else None,
        shared_q_over_ellprime_max=round(ratios[-1], 4) if ratios else None,
        merge=merge))
json.dump(res, open('ap.json', 'w'), indent=1)
print('DOMAIN (ell_prime_max = A2^(-1/2), usable iff >= 1):')
for r in res['domain']: print('  Y=1e%d theta=%.3f  A2=%.4g  ell_max=%.3f  usable=%s'
                              % (len(str(r['Y']))-1, r['theta'], r['A2'], r['ell_prime_max'], r['usable']))
print()
for p in res['pieces']:
    print('Y=%g theta=%.2f x0=%d ell=%d M=%d ell\'=%d m=%d' % (p['Y'], p['theta'], p['x0'], p['ell'], p['M'], p['ell_prime'], p['m']))
    print('   AP failures slope/offset: %d/%d ; delta=%.3e ; delta^-1/2=%.2f ; ell\'/delta^-1/2=%.4f'
          % (p['ap_slope_failures'], p['ap_offset_failures'], p['delta'], p['delta_inv_sqrt'], p['ell_prime_over_delta_inv_sqrt']))
    print('   shared partial quotients (median): %s ; shared q / ell\' median %s [min %s, max %s]'
          % (p['shared_pq_median'], p['shared_q_over_ellprime_median'], p['shared_q_over_ellprime_min'], p['shared_q_over_ellprime_max']))
    print('   merge residual vs w^2/M:', [(mm['w'], mm['ratio']) for mm in p['merge']])
