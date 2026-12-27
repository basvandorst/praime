import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'h280'))
import numpy as np, kl
import passlib

Y = 10**10
d = kl.block(Y)
nar = d['narrow']
res = dict(npass=int(d['npass']), narrow=int(nar.sum()),
           narrow_net=float(d['B'][nar].sum()),
           narrow_absB=float(np.abs(d['B'][nar]).sum()),
           all_absB=float(np.abs(d['B']).sum()),
           narrow_rms=float(np.sqrt((d['B'][nar]**2).mean())))
pub = dict(npass=961, narrow=956, narrow_net=-17.41970046697554,
           narrow_absB=636.5297847669748, all_absB=786.8358777512076,
           narrow_rms=1.038876032783703)
print('--- vs h180/h280 published figures at Y=1e10 ---')
ok = True
for key in pub:
    a, b = res[key], pub[key]
    same = (a == b) if isinstance(b, int) else abs(a - b) <= 1e-12 * max(1, abs(b))
    ok &= same
    print('  %-12s mine=%-22r pub=%-22r %s' % (key, a, b, 'EXACT' if same else 'DIFF'))

# element-by-element against passlib itself
p = passlib.block_passages(Y)
agree = dict(k=bool(np.array_equal(p['k'], d['k'])), n=bool(np.array_equal(p['n'], d['n'])),
             j=bool(np.array_equal(p['j'], d['j'])), cnt=bool(np.array_equal(p['cnt'], d['cnt'])),
             narrow=bool(np.array_equal(p['narrow'], d['narrow'])),
             B=float(np.abs(p['B'] - d['B']).max()), xc=float(np.abs(p['xc'] - d['xc']).max()))
print('--- element-by-element vs gap/h280/passlib.py ---'); print(' ', agree)

# my two independent routes to |G_m|^2
P = kl.prep(Y)
ms = np.arange(1025, 1033)
g1 = kl.harm_G(P, ms, P['th_b']); g2 = kl.harm_G_full(P, ms, P['th_b'])
rel = float(np.abs(g1 - g2).max() / g2.max())
print('--- harm_G (closed form) vs harm_G_full (per-x) : rel max diff %.2e ---' % rel)
print('    |N| = %d, runs = %d, mean L = %.2f' % (P['N'], P['nruns'], P['L'].mean()))
json.dump(dict(res=res, pub=pub, exact=bool(ok), passlib_agree=agree, geo_rel=rel,
               N=int(P['N']), nruns=int(P['nruns'])), open('valid.json','w'), indent=1)
