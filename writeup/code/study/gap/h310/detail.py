import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from narrow import narrow_u
from oct import absT2

def run(Y, Mtop=256):
    d = narrow_u(Y)
    u = d['u']; N = len(u)
    kn = np.unique(d['k_of_x'])          # narrow k actually present
    kset = set(int(k) for k in kn)
    rows = []
    for m in range(1, Mtop + 1):
        v = absT2(u, m) / N
        ndiv = sum(1 for k in kset if m % k == 0)
        # fraction of narrow x whose k divides m
        frac = float(np.isin(d['k_of_x'], [k for k in kn if m % int(k) == 0]).mean())
        rows.append((m, v, ndiv, frac))
    return d, N, kset, rows

if __name__ == '__main__':
    Y = int(sys.argv[1]); tag = sys.argv[2]
    d, N, kset, rows = run(Y)
    ks = sorted(kset)
    print('Y=%d |N|=%d  narrow k present: %d values, %d..%d' % (Y, N, len(ks), ks[0], ks[-1]))
    rows.sort(key=lambda r: -r[1])
    print(' top 12 m by |T_m|^2/|N|:')
    print('  %-6s %-9s %-6s %s' % ('m', 'R_m', 'ndiv', 'frac of N with k|m'))
    for m, v, nd, fr in rows[:12]:
        print('  %-6d %-9.3f %-6d %.4f' % (m, v, nd, fr))
    rows.sort(key=lambda r: r[0])
    by = {}
    for m, v, nd, fr in rows:
        by.setdefault(min(nd, 6), []).append(v)
    print(' mean R_m grouped by number of narrow divisors:')
    for nd in sorted(by):
        a = np.array(by[nd])
        print('  ndiv=%-3s n=%-5d mean=%.3f  max=%.3f' % (nd if nd < 6 else '6+', len(a), a.mean(), a.max()))
    json.dump(dict(Y=Y, N=N, nk=len(ks), kmin=ks[0], kmax=ks[-1],
                   rows=[[int(m), float(v), int(nd), float(fr)] for m, v, nd, fr in rows]),
              open('detail_%s.json' % tag, 'w'))
