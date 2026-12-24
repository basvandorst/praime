# Universal cross profile F(a, b) on the sixth-octave lattice from a training lattice file; predictions for test cells (counts + window + kernel only);
# measurement from a test lattice file; group bootstrap for both.
# Usage: analyze.py train.npz  M  x0_test  "cellA_lo,cellA_hi;cellB_lo,cellB_hi"  [test.npz]
#   cells given as lattice indices (inclusive lo, exclusive hi) on the test lattice x_i = x0_test 2^(i/6); cellB may equal cellA.
import sys, math, numpy as np; from sympy import primerange
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots'); from kern_m import build
L = np.load(sys.argv[1]); M = float(sys.argv[2]); x0t = float(sys.argv[3]); spec = sys.argv[4]; test = np.load(sys.argv[5]) if len(sys.argv) > 5 else None
NBOOT = 200; rng = np.random.default_rng(7)
nc = int(L['nc']); G = int(L['G']); nmin = int(L['nmin']); pairs = [tuple(p) for p in L['pairs']]; Ng = L['Ng']; cnt = L['cnt']
cross_u = L['cross_u']; Pu = L['Pu']; NB = cross_u.shape[1]

def profile(mult):
    """F(a,b) pooled over training (i,j,n) with n-i=a, n-j=b; mult[i,g] = group multiplicities (ones = plain estimate). Returns dict (a,b)->F."""
    Nb = (mult * Ng).sum(axis=1); num = {}; den = {}
    for pi, (i, j) in enumerate(pairs):
        X = np.einsum('g,h,ngh->n', mult[i], mult[j], cross_u[pi])
        if i == j: X = X - np.einsum('g,ng->n', mult[i] ** 2, Pu[i])
        for nn in range(NB):
            if cnt[nn] == 0: continue
            n = nn + nmin; a, b = n - i, n - j
            for key in ((a, b), (b, a)) if a != b else ((a, b),):
                num[key] = num.get(key, 0.0) + X[nn]; den[key] = den.get(key, 0.0) + cnt[nn] * math.sqrt(Nb[i] * Nb[j])
    return {key: num[key] / den[key] for key in num}

def cells(spec):
    out = []
    for part in spec.split(';'):
        lo, hi = [int(x) for x in part.split(',')]; out.append(list(range(lo, hi)))
    return out[0], out[1]

A_cells, B_cells = cells(spec); same = A_cells == B_cells
edges_t = x0t * 2.0 ** (np.arange(max(max(A_cells), max(B_cells)) + 2) / 6.0)
Qt = np.array([p for p in primerange(int(edges_t[0]), int(edges_t[-1]) + 1) if p % 4 == 1 and edges_t[0] <= p < edges_t[-1]], dtype=float)
cell_t = np.digitize(Qt, edges_t) - 1; Nt = np.array([(cell_t == i).sum() for i in range(len(edges_t) - 1)])
QA = Qt[np.isin(cell_t, A_cells)]; QB = Qt[np.isin(cell_t, B_cells)]
K = build(4); W2 = 0.0; kern = 0.0
for c0 in range(0, len(QA), 500):
    D = np.outer(QA[c0:c0 + 500], QB)
    if same:
        for r_, pa in enumerate(QA[c0:c0 + 500]): D[r_, QB == pa] = 0.0
    Dm = D[D > 0]; W2 += (Dm ** -0.5).sum(); kern -= (Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum()
# window sums per test k-bin (needs no prime data)
KMAX = int(7.5 * M) + 1; k = np.arange(1, KMAX + 1); sq = np.ones(KMAX, dtype=bool)
for d in range(2, math.isqrt(KMAX) + 1): sq[d * d - 1::d * d] = False
k = k[sq & (k % 2 == 1)].astype(float); w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Den = w.sum()
nbt = np.floor(6 * np.log2(k / x0t)).astype(int); wsum_t = {n: w[nbt == n].sum() for n in np.unique(nbt)}

def predict(F):
    A = 0.0; miss = 0.0; tot = 0.0
    for n, ws in wsum_t.items():
        for i in A_cells:
            for j in B_cells:
                key = (n - i, n - j); tot += ws * math.sqrt(Nt[i] * Nt[j])
                if key in F: A += ws * math.sqrt(Nt[i] * Nt[j]) * F[key]
                else: miss += ws * math.sqrt(Nt[i] * Nt[j])
    return A / Den, miss / tot

F0 = profile(np.ones((nc, G))); A0, miss0 = predict(F0); f0 = (A0 - kern) / W2
boots = []
for b in range(NBOOT):
    mult = np.array([np.bincount(rng.integers(0, G, G), minlength=G) for _ in range(nc)], dtype=float)
    Ab, _ = predict(profile(mult)); boots.append((Ab - kern) / W2)
boots = np.array(boots)
print('test cells A=%s B=%s on lattice x0=%g: N_A=%d N_B=%d W2=%.4f kern=%+.4f (random-column value f=%+.4f) Den=%.3f' % (A_cells, B_cells, x0t, len(QA), len(QB), W2, kern, -kern / W2, Den))
print('PREDICTION f = %+.4f +- %.4f  (A_pred=%+.4f, unmapped weight fraction %.5f)' % (f0, boots.std(), A0, miss0))
if test is not None:
    Tc = test['cross_w']; TP = test['Pw']; tp = [tuple(p) for p in test['pairs']]; tn = int(test['nmin']); tG = int(test['G']); tnc = int(test['nc'])
    def measure(mult):
        A = 0.0
        for pi, (i, j) in enumerate(tp):
            inA, inB = i in A_cells and j in B_cells, j in A_cells and i in B_cells
            if not (inA or inB): continue
            X = np.einsum('g,h,ngh->', mult[i], mult[j], Tc[pi])
            if i == j: X -= np.einsum('g,ng->', mult[i] ** 2, TP[i])
            factor = 2.0 if (i != j and inA and inB) else 1.0
            A += factor * X
        return A / float(test['wsum'].sum()) if False else A / Den
    Am = measure(np.ones((tnc, tG))); fm = (Am - kern) / W2
    mb = []
    for b in range(NBOOT):
        mult = np.array([np.bincount(rng.integers(0, tG, tG), minlength=tG) for _ in range(tnc)], dtype=float)
        mb.append((measure(mult) - kern) / W2)
    mb = np.array(mb)
    print('MEASURED   f = %+.4f +- %.4f  (A_meas=%+.4f)   pull = %+.2f' % (fm, mb.std(), Am, (fm - f0) / math.sqrt(boots.std() ** 2 + mb.std() ** 2)))
