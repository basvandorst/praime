"""Compute E_{a,b}(q) for all a+b even <= MAXS from every histogram present; save genus2_local_E.json."""
import sys, glob, re, pickle, json, numpy as np, sympy as sp
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
A1, A2, Q = sp.symbols('a1 a2 q')
polys = {k: sp.Poly(sp.sympify(v), A1, A2, Q) for k, v in pickle.load(open(D + 'sp4_chars.pkl', 'rb')).items()}
MAXS = int(sys.argv[1]) if len(sys.argv) > 1 else 14
hists = {}
for fn in glob.glob(D + 'genus2_hist_*.npz'):
    q = int(re.search(r'_(\d+)\.npz', fn).group(1)); z = np.load(fn)
    hists[q] = [(int(x), int(y), int(w)) for x, y, w in zip(z['a1'], z['a2'], z['w'])]
qs = sorted(hists); print('primes:', qs, flush=True)
out = {}
for (a, b), P in polys.items():
    if a + b > MAXS: continue
    terms = [(m, int(c)) for m, c in zip(P.monoms(), P.coeffs())]
    d = {}
    for q in qs:
        tot = 0
        for x, y, w in hists[q]:
            v = 0
            for (i, j, k), c in terms: v += c * x**i * y**j * q**k
            tot += w * v
        d[str(q)] = str(tot)
    out['%d,%d' % (a, b)] = d
    print((a, b), 'done', flush=True)
json.dump(out, open(D + 'genus2_local_E.json', 'w'))
