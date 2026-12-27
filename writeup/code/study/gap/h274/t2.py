import os, sys, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *

def isqrt_(n):
    x = int(n**0.5)
    while x*x > n: x -= 1
    while (x+1)*(x+1) <= n: x += 1
    return x

def tile(Y, lo_frac=4, hi_frac=1, cap=400):
    """tile the band x0 in [A/lo_frac, A/hi_frac) by consecutive pieces."""
    A = isqrt_(Y); x0 = A//lo_frac; out = []
    while x0 < A//hi_frac and len(out) < cap:
        l, D = piece(Y, x0)
        if l >= 2: out.append((x0, l, D))
        x0 += max(1, l)
    return out

def scale(Y, label, Mrule=lambda l: max(2, 4*math.isqrt(l) + (1 if math.isqrt(l)**2 != l else 0))):
    rows = []
    for x0, l, D in tile(Y, 4, 1):
        if l < 12: continue
        M = Mrule(l)
        r = resid(Y, x0, D, l)
        d, sm, sp, nint, W = delta_brute(r, D, M)
        nS = sm + sp - (0)
        rows.append(dict(x0=x0, l=l, M=M, delta=d, nint=nint, nS=sm+sp,
                         nsub_ratio=2*M*x0/(l*l), divaligned=int(Y % x0 == 0)))
    n = len(rows)
    dm = [r['delta'] for r in rows]; corr = [r['delta']+r['nint'] for r in rows]
    def ms(v):
        m = sum(v)/len(v)
        sd = (sum((x-m)**2 for x in v)/(len(v)-1))**0.5 if len(v) > 1 else 0.0
        return m, sd, sd/len(v)**0.5
    m1, s1, e1 = ms(dm); m2, s2, e2 = ms(corr)
    absd = sorted(abs(r['delta'])/max(1e-9, (r['nS'])**0.5) for r in rows if r['nS'] > 0)
    med = absd[len(absd)//2] if absd else None
    sub = sorted(r['nsub_ratio'] for r in rows)
    return dict(label=label, Y=Y, npieces=n, nint_total=sum(r['nint'] for r in rows),
                mean_delta=m1, se_delta=e1, z_delta=(m1/e1 if e1 else None),
                mean_corr=m2, se_corr=e2, z_corr=(m2/e2 if e2 else None),
                med_absd_over_sqrtS=med, nsub_min=sub[0], nsub_med=sub[len(sub)//2],
                l_range=[min(r['l'] for r in rows), max(r['l'] for r in rows)],
                exp_uniform_delta=-sum(r['l'] for r in rows)/len(rows)/ (rows[0]['l'] and 1) / 10**0  # placeholder
                ), rows

out = {}
rnd = random.Random(20261227)
Yrand = rnd.randrange(10**9, 2*10**9)
for Y, lab in ((10**8,'1e8'), (10**9,'1e9'), (Yrand, 'random_%d' % Yrand)):
    s, rows = scale(Y, lab)
    # exact uniform expectation of delta: n_t * (w_+ - w_-)/D = -l/D summed
    s['exp_uniform_delta_total'] = -sum(r['l']/ (r['x0']**3) for r in rows)
    out[lab] = s
    print(lab, 'pieces', s['npieces'], 'nint', s['nint_total'],
          'mean d %.3f (z %.2f)' % (s['mean_delta'], s['z_delta'] or 0),
          'mean d+nint %.3f (z %.2f)' % (s['mean_corr'], s['z_corr'] or 0),
          'med|d|/sqrtS %.4f' % s['med_absd_over_sqrtS'],
          'nsub/l med %.1f min %.1f' % (s['nsub_med'], s['nsub_min']))
json.dump(out, open('t2.json','w'), indent=1, default=str)
