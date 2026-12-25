import sys, time, json, numpy as np, e2lib
n, m = int(sys.argv[1]), int(sys.argv[2]); weil = (len(sys.argv) < 4 or sys.argv[3] != 'noweil')
grid = [.05,.1,.15,.2,.25,.3,.4,.5,.6,.7,.8,.9,1.0]
S = e2lib.setup(n, m); F = S['F']; N = S['N']; rho = float((F > 0).mean())
rng = np.random.default_rng(1000*n + m)
z = rng.choice(np.nonzero(F == 0)[0], 3, replace=False); a = rng.choice(np.nonzero(F > 0)[0], 3, replace=False)
targets = [int(c) for c in list(z) + list(a)]
rows = []; t0 = time.time(); fstar = None; okrun = 0
for f in grid:
    succ = 0; widths = []
    for tr in range(3):
        Q = e2lib.randomQ(S, f, rng); b = e2lib.bounds(S, Q, targets, weil)
        w = [(hi - lo)/n for lo, hi in b]; widths.append(max(w))
        assert all(lo - 1e-6 <= F[c] <= hi + 1e-6 for (lo, hi), c in zip(b, targets))
        succ += max(w) < 1
    rows.append(dict(f=f, succ=succ, maxwidth=[round(x, 3) for x in widths]))
    print(n, m, 'f', f, 'succ', succ, 'max width (count units)', rows[-1]['maxwidth'], 't %.0f' % (time.time()-t0), flush=True)
    if succ >= 2 and fstar is None: fstar = f
    if succ == 3: okrun += 1
    else: okrun = 0
    if okrun >= 2 and f >= 0.3: break
print('RESULT n', n, 'm', m, 'k', n-m, 'N', N, 'rho %.3f' % rho, 'fstar', fstar, 'weil', weil)
json.dump(dict(n=n, m=m, rho=rho, fstar=fstar, weil=weil, rows=rows), open('r_%d_%d%s.json' % (n, m, '' if weil else '_noweil'), 'w'))
