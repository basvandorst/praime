"""h227 theory, corrected: the ladder picks a cut z = Y^tz, evaluates directly below it
(cost Y^tz) and uses degree-d pieces above it.  Band exponent =
   min_tz  max( tz , max_{theta in [tz,1/2]} [ (theta - L) + per_piece(theta) ] ).
per_piece = min_a max( a , L-a , (1-eta)*m_exp ) subject to 0<=a<=L and (if the sub-piece
locator is used) ell' >= 1 i.e. a <= 3theta-1; where ell' < 1 the piece is scanned (cost L).
"""
import json, numpy as np
L_of   = lambda d, th: ((d + 2) * th - 1) / (d + 1)
m_of   = lambda d, th, a: L_of(d, th) + (1 - 3 * th) / 2 + a / 2

def per_piece(d, th, eta, include_sub=True):
    L = L_of(d, th)
    if L <= 0: return 0.0, 'none'
    u, K = 1 - eta, L + (1 - 3 * th) / 2
    a_hi = min(L, max(0.0, 3 * th - 1)) if include_sub else L
    best, tag = (1e18, '')
    for a in {0.0, a_hi, L / 2, ((L - u * K) / (1 + u / 2) if include_sub else L / 2)}:
        a = min(max(a, 0.0), a_hi)
        v = max(a, L - a, u * m_of(d, th, a)) if include_sub else max(a, L - a)
        if v < best: best, tag = v, 'opt'
    if include_sub and L < best: best, tag = L, 'scan'   # ell'<1 regime: scan the piece
    return best, tag

def band(d, eta, include_sub=True, n=601):
    ths = np.linspace(1e-6, 0.5, n)
    contrib = []
    for th in ths:
        L = L_of(d, th)
        if L <= 1e-9: contrib.append((th, -9, 'belowz')); continue
        pp, tag = per_piece(d, th, eta, include_sub)
        contrib.append((th, th - L + pp, tag))
    best = (1e18, None, None)
    for i, tz in enumerate(ths):
        above = [c[1] for c in contrib[i:] if c[1] > -9]
        tot = max([tz] + above)
        if tot < best[0]:
            dom = max([c for c in contrib[i:] if c[1] > -9], key=lambda c: c[1], default=(None,)*3)
            best = (tot, tz, dom)
    return dict(total=round(best[0], 6), tz=round(best[1], 4),
                dom_theta=(round(best[2][0], 4) if best[2][0] is not None else None),
                dom_tag=best[2][2])

res = {'free': {}, 'sub': {}, 'eta': {}}
for d in (1, 2, 3, 4, 6, 10, 20):
    res['free'][d] = dict(band(d, 0.0, False), closed=round((2 + d) / (4 * (d + 1)), 6))
    res['sub'][d]  = band(d, 0.0, True)
for d in (2, 3, 4, 6, 10):
    sweep = {round(e, 2): band(d, e, True)['total'] for e in (0, .1, .2, .25, .3, .4, .5, .7, .9, 1.0)}
    lo, hi = 0.0, 1.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if band(d, mid, True)['total'] < 1 / 3 - 1e-7: hi = mid
        else: lo = mid
    res['eta'][d] = dict(sweep=sweep, eta_min=(round(hi, 4) if hi < 0.9995 else None))
# P4 identity, restricted to scales where the sub-piece optimum (not the scan branch) binds
idn = []
for d in (2, 3, 4, 5):
    for th in np.linspace(0.26, 0.50, 25):
        L = L_of(d, th)
        if L <= 1e-9: continue
        pp, tag = per_piece(d, th, 0.0, True)
        if tag != 'opt': continue
        idn.append(dict(d=d, th=round(th, 4), tot=round(th - L + pp, 8), tag=tag))
res['identity_opt_rows'] = idn
res['identity_max_dev'] = round(max(abs(r['tot'] - 1 / 3) for r in idn), 10)
res['identity_n'] = len(idn)
json.dump(res, open('theory2.json', 'w'), indent=1)
print('P4 identity (sub-piece optimum binds): n =', res['identity_n'],
      ' max |total - 1/3| =', res['identity_max_dev'])
print('free locator  :', {k: (v['total'], v['closed'], v['dom_theta']) for k, v in res['free'].items()})
print('with subpiece :', {k: (v['total'], v['dom_theta'], v['dom_tag']) for k, v in res['sub'].items()})
for d, v in res['eta'].items(): print('eta sweep d=%s:' % d, v['sweep'], ' eta_min =', v['eta_min'])
