"""h230 empirical: P3 mismatch law, P4 piece length, P5 measured total. Exact integer arithmetic."""
from fractions import Fraction as F
import numpy as np, json, random
random.seed(20261226)
def piece_len(Y, x0, d, M):            # Taylor error < 1/M at the far end
    return (F(x0)**(d+2) / (F(M)*Y))**F(1, d+1) if False else (x0**(d+2)/(M*Y))**(1.0/(d+1))
def floor_P(Y, x0, d, t):              # exact floor of the degree-d Taylor polynomial of Y/(x0+t)
    s = F(0)
    for i in range(d+1):
        s += F((-1)**i * Y * t**i, x0**(i+1))
    return s.numerator // s.denominator
def mismatch(Y, x0, d, M, cap=4000):
    L = piece_len(Y, x0, d, M); Li = max(int(L), 1)
    ts = range(Li) if Li <= cap else sorted(random.sample(range(Li), cap))
    bad = sum(1 for t in ts if floor_P(Y, x0, d, t) != Y//(x0+t))
    n = len(list(ts)) if Li <= cap else cap
    return L, Li, bad, n, bad/n
res = {'P3a': [], 'P3b': [], 'P4': []}
print('P3(a) mismatch fraction at Taylor error < 1   (prediction 1/(d+2))')
for d in (2, 3):
    for (k, th) in ((10, 0.5), (12, 0.5), (14, 0.5), (12, 0.42)):
        Y = 10**k + 7; x0 = round(Y**th) + 1
        L, Li, bad, n, fr = mismatch(Y, x0, d, 1)
        res['P3a'].append({'d': d, 'Y': Y, 'x0': x0, 'ell': L, 'n': n, 'bad': bad, 'frac': fr})
        print(f'  d={d} Y=1e{k}+7 theta={th}: ell={L:10.1f} n={n:5d} frac={fr:.4f} vs {1/(d+2):.4f}'
              f'  ratio={fr*(d+2):.3f}')
print('P3(b) mismatch COUNT at error < 1/M  (prediction ell/(M(d+2)))')
for d in (2, 3):
    for M in (4, 16, 64):
        Y = 10**12 + 7; x0 = round(Y**0.5) + 1
        L, Li, bad, n, fr = mismatch(Y, x0, d, M)
        pred = L/(M*(d+2)); obs = fr*L
        res['P3b'].append({'d': d, 'M': M, 'ell': L, 'obs_count': obs, 'pred_count': pred})
        print(f'  d={d} M={M:3d}: ell={L:9.1f} observed={obs:8.2f} predicted={pred:8.2f} '
              f'ratio={obs/pred:.3f}')
print('P4 self-consistent top-of-band piece length at c=1/2  (prediction ell = Y^(d/(2d+3)))')
for d in (2, 3, 4):
    for k in (10, 12, 14):
        Y = 10**k + 7; x0 = round(Y**0.5) + 1
        L = 1.0
        for _ in range(200): L = piece_len(Y, x0, d, max(L**0.5, 1.0))   # M = sqrt(ell), iterate
        pred = Y**(d/(2*d+3))
        res['P4'].append({'d': d, 'Y': Y, 'ell_fixedpoint': L, 'pred': pred, 'ratio': L/pred})
        print(f'  d={d} Y=1e{k}+7: ell*={L:12.2f}  Y^(d/(2d+3))={pred:12.2f}  ratio={L/pred:.4f}')
json.dump(res, open('emp.json','w'), indent=1)

# HELD OUT: d = 4 of P3(a), run last
print('HELD OUT P3(a) d=4 (prediction 1/6 = 0.1667)')
for (k, th) in ((12, 0.5), (14, 0.5)):
    Y = 10**k + 7; x0 = round(Y**th) + 1
    L, Li, bad, n, fr = mismatch(Y, x0, 4, 1)
    print(f'  d=4 Y=1e{k}+7: ell={L:10.1f} n={n} frac={fr:.4f} vs 0.1667 ratio={fr*6:.3f}')
