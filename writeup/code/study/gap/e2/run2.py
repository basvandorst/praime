# Reduced design (deviation from the registered one, for run time): grid bisection, ntr trials, nt targets per kind, Weil box optional.
import sys, time, json, numpy as np, e2lib
n, m = int(sys.argv[1]), int(sys.argv[2]); weil = sys.argv[3] == 'weil'; ntr = int(sys.argv[4]); nt = int(sys.argv[5])
grid = [.05,.1,.15,.2,.25,.3,.4,.5,.6,.7,.8,.9,1.0]
S = e2lib.setup(n, m); F = S['F']; N = S['N']; rho = float((F > 0).mean())
rng = np.random.default_rng(1000*n + m)
z = rng.choice(np.nonzero(F == 0)[0], nt, replace=False); a = rng.choice(np.nonzero(F > 0)[0], nt, replace=False)
targets = [int(c) for c in list(z) + list(a)]
rows = {}; t0 = time.time()
def test(i):
    f = grid[i]; succ = 0; widths = []
    for tr in range(ntr):
        Q = e2lib.randomQ(S, f, rng); b = e2lib.bounds(S, Q, targets, weil)
        w = [(hi - lo)/n for lo, hi in b]; widths.append(round(max(w), 3))
        assert all(lo - 1e-6 <= F[c] <= hi + 1e-6 for (lo, hi), c in zip(b, targets))
        succ += max(w) < 1
    rows[f] = dict(succ=succ, maxwidth=widths)
    print(n, m, 'f', f, 'succ', succ, 'of', ntr, 'max width', widths, 't %.0f' % (time.time()-t0), flush=True)
    return succ >= (2 if ntr == 3 else ntr)
lo, hi = -1, len(grid) - 1        # f = 1 always succeeds (all data)
while hi - lo > 1:
    mid = (lo + hi)//2
    if test(mid): hi = mid
    else: lo = mid
fstar = grid[hi]
print('RESULT n', n, 'm', m, 'k', n-m, 'N', N, 'rho %.3f' % rho, 'fstar', fstar, 'weil', weil, 'trials', ntr, 'targets', 2*nt, flush=True)
json.dump(dict(n=n, m=m, rho=rho, fstar=fstar, weil=weil, ntr=ntr, nt=nt, rows=rows), open('r2_%d_%d_%s.json' % (n, m, sys.argv[3]), 'w'))
