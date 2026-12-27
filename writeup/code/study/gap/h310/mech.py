import json, numpy as np
for tag in ('1e9', '1e10'):
    d = json.load(open('detail_%s.json' % tag))
    r = np.array(d['rows'], dtype=float)   # m, R_m, ndiv, frac
    R, nd, fr = r[:, 1], r[:, 2], r[:, 3]
    def corr(a, b):
        a = a - a.mean(); b = b - b.mean()
        return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
    print('%s  |N|=%d' % (tag, d['N']))
    print('  rho(R_m, ndiv)       = %+.4f' % corr(R, nd))
    print('  rho(R_m, frac)       = %+.4f' % corr(R, fr))
    hi = fr > 0.10; lo = fr == 0.0
    print('  mean R_m, frac>0.10  = %.3f  (n=%d)' % (R[hi].mean(), hi.sum()))
    print('  mean R_m, frac==0    = %.3f  (n=%d)' % (R[lo].mean(), lo.sum()))
    # P6's own predicted size if coherent: 1 + (frac*N)^2/N = 1 + frac^2 * N
    pred = 1.0 + fr ** 2 * d['N']
    print('  coherent model would predict max R_m = %.0f; measured max = %.2f'
          % (pred.max(), R.max()))
    print('  measured R_m at the 3 largest frac: %s (frac %s)'
          % (np.round(R[np.argsort(-fr)[:3]], 2).tolist(),
             np.round(fr[np.argsort(-fr)[:3]], 3).tolist()))
