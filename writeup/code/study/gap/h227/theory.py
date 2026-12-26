"""h227 theory: band-total exponents for the degree-d ladder with the honest three-term
per-piece cost, with and without a batched locator.  Closed-form inner optimum + grid check.

At x = Y^theta, degree d:
  ell = (x^(d+2)/Y)^(1/(d+1))  -> L = ((d+2)theta-1)/(d+1);   A2 = Y/x^3 -> 1-3theta
  pieces = x/ell -> theta-L;   per-piece = min_a max( a , L-a , (1-eta)*m_exp )
  m_exp = L + (1-3theta)/2 + a/2        (number of sub-pieces; batched cost m^(1-eta))
Constraints a >= 0 (M>=1), a <= 3theta-1 (ell' >= 1, else the method degenerates to scanning).
"""
import json, numpy as np

def expo_L(d, th):   return ((d + 2) * th - 1) / (d + 1)
def m_exp(d, th, a): return expo_L(d, th) + (1 - 3 * th) / 2 + a / 2

def per_piece(d, th, eta, include_sub=True, grid_check=False):
    L = expo_L(d, th)
    if L <= 0: return None, None
    a_hi = L if not include_sub else min(L, max(0.0, 3 * th - 1))
    u, K = 1 - eta, expo_L(d, th) + (1 - 3 * th) / 2
    cands = [0.0, a_hi, L / 2]
    if include_sub and abs(1 + u / 2) > 0:
        cands.append((L - u * K) / (1 + u / 2))
    if include_sub: cands.append(2 * (L / 2 - u * K) / u if u else a_hi)
    best = (1e18, None)
    for a in cands:
        a = min(max(a, 0.0), a_hi)
        terms = [a, L - a]
        if include_sub: terms.append(u * m_exp(d, th, a))
        v = max(terms)
        if v < best[0]: best = (v, a)
    if include_sub:                      # degenerate branch: ell' < 1 -> scan the piece
        if L < best[0]: best = (L, None)
    if grid_check:
        g = np.linspace(0, a_hi, 20001)
        vals = np.maximum(g, L - g)
        if include_sub: vals = np.maximum(vals, u * (K + g / 2))
        assert vals.min() >= best[0] - 1e-6, (vals.min(), best[0])
    return best

def band_total(d, eta, include_sub=True, th_hi=0.5, n=481):
    th_lo = 1.0 / (d + 2)
    rows = []
    for th in np.linspace(th_lo, th_hi, n):
        L = expo_L(d, th)
        if L <= 1e-9: continue
        pp, a = per_piece(d, th, eta, include_sub)
        rows.append((th, th - L + pp, pp, a, L))
    th, tot, pp, a, L = max(rows, key=lambda r: r[1])
    return dict(theta=round(th, 4), total=round(tot, 6), per_piece=round(pp, 6),
                a=(round(a, 6) if a is not None else None), L=round(L, 6))

res = {}
ident = []
for d in (2, 3, 4, 5):
    for th in np.linspace(0.26, 0.50, 25):
        L = expo_L(d, th)
        if L <= 1e-9: continue
        pp, a = per_piece(d, th, 0.0, True, grid_check=(th in (0.26, 0.5)))
        tot = th - L + pp
        ident.append(dict(d=d, theta=round(th, 4), total=round(tot, 6), a=a,
                          a_star=round((3 * th - 1) / 3, 6), dev=round(tot - 1 / 3, 8)))
res['identity'] = ident
res['identity_max_dev'] = round(max(abs(r['dev']) for r in ident), 8)
res['free_locator'] = {d: dict(measured=band_total(d, 0.0, False)['total'],
                               closed=round((2 + d) / (4 * (d + 1)), 6),
                               theta=band_total(d, 0.0, False)['theta'])
                       for d in (1, 2, 3, 4, 6, 10, 20)}
res['with_subpiece_eta0'] = {d: band_total(d, 0.0, True) for d in (1, 2, 3, 4, 6, 10, 20)}
need = {}
for d in (2, 3, 4, 6, 10):
    lo, hi = 0.0, 1.0
    for _ in range(36):
        mid = (lo + hi) / 2
        if band_total(d, mid, True)['total'] < 1 / 3 - 1e-6: hi = mid
        else: lo = mid
    fl = (2 + d) / (4 * (d + 1))
    need[d] = dict(eta_min=(round(hi, 4) if hi < 0.995 else None), free_floor=round(fl, 6),
                   beats_third=bool(fl < 1 / 3 - 1e-9))
res['eta_needed'] = need
json.dump(res, open('theory.json', 'w'), indent=1)
print('identity max |total - 1/3| over d=2..5, theta .26-.50 :', res['identity_max_dev'])
print('free locator :', json.dumps(res['free_locator']))
print('with subpiece:', json.dumps({k: v['total'] for k, v in res['with_subpiece_eta0'].items()}))
print('eta needed   :', json.dumps(res['eta_needed']))
