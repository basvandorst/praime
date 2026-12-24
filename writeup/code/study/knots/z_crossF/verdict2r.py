import numpy as np, math
T = np.load('train_F.npz'); R = np.load('fresh2r_F.npz')
def d(Z): keys = [tuple(k) for k in Z['keys']]; return dict(zip(keys, Z['F'])), dict(zip(keys, Z['SE']))
FT, ST = d(T); FR, SR = d(R)
cells = [(0,0),(1,1),(-1,-1),(1,-2),(2,-1),(3,-3),(2,-4),(4,-2),(4,-5),(5,-4)]
print('cell      train          fresh          pull')
ok = 0; worst = 0
for c in [c for c in cells if c in FR]:
    se = math.hypot(ST[c], SR[c]); pull = (FR[c] - FT[c]) / se; worst = max(worst, abs(pull)); ok += abs(pull) < 2
    print('%-8s %+.3f+-%.3f  %+.3f+-%.3f  %+.2f' % (c, FT[c], ST[c], FR[c], SR[c], pull))
print('(A) within 2 s.e.: %d/10 ; worst |pull| %.2f ; refutation (>4): %s' % (ok, worst, worst > 4))
print('(B) F(1,-2)<0: %s  F(2,-1)<0: %s  |F(3,-3)|<0.05: %s' % (FR[(1,-2)] < 0, FR[(2,-1)] < 0, (abs(FR[(3,-3)]) < 0.05) if (3,-3) in FR else 'n/a'))
print('(C) H1 on fresh:', {c: (round(FR[c],3), FR[c] < 0.1) for c in [(3,-3),(4,-5),(5,-4)] if c in FR} or 'n/a (d>3 not in this lattice)')
off = [k for k in FT if k in FR and 2 <= k[0]-k[1] <= 12 and -12 <= k[1] and k[0] <= 20]
x = np.array([FT[k] for k in off]); y = np.array([FR[k] for k in off]); r = np.corrcoef(x, y)[0, 1]
print('(D) off-diagonal reproducibility: n=%d cells, Pearson r = %.3f  (pass >0.3, refute <0.1)' % (len(off), r))
# diagnostics: chi2 of fresh vs train over all common cells with |d|<=12, and vs zero
com = [k for k in FT if k in FR and abs(k[0]-k[1]) <= 12 and -12 <= min(k) and max(k) <= 20]
c2 = sum(((FR[k]-FT[k])/math.hypot(ST[k],SR[k]))**2 for k in com); c0 = sum((FR[k]/SR[k])**2 for k in com if k[0]!=k[1])
print('fresh vs train chi2 %.0f / %d cells ; fresh off-diag vs 0: chi2 %.0f / %d' % (c2, len(com), c0, sum(1 for k in com if k[0]!=k[1])))
dg = [a for a in range(-12, 21) if (a,a) in FR and (a,a) in FT]
print('diagonal: a, r=2^(a/6), train, fresh'); 
for a in dg: print('  %3d  %5.2f  %+.3f+-%.3f  %+.3f+-%.3f' % (a, 2**(a/6), FT[(a,a)], ST[(a,a)], FR[(a,a)], SR[(a,a)]))
# per-d correlation
for dd in range(1, 10):
    ks = [k for k in off if k[0]-k[1] == dd] if dd >= 2 else [k for k in FT if k in FR and k[0]-k[1] == 1 and -12 <= k[1] and k[0] <= 20]
    if len(ks) > 3: print('  d=%d n=%d r=%.2f' % (dd, len(ks), np.corrcoef([FT[k] for k in ks], [FR[k] for k in ks])[0,1]))
