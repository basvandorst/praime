import sys, math
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h308')
from harm import *
import numpy as np

Y = 10**10
d = xlevel(Y); uniq, inv, nar, cnt, xc, npass = narrow_mask(d)
N = int(nar[inv].sum()); sN = math.sqrt(N)
ms = np.arange(1, 13)
T = harmonics(d['u'][nar[inv]], ms)
L = literal_K(d, inv, nar, uniq, ms)
print('CHECK: does my L_m equal T_m where the linear model is valid (m<=3)?')
print(' m   |T_m|      |L_m|     |L-T|/|T|   arg diff (turns)')
for i, m in enumerate(ms):
    rel = abs(L[i]-T[i])/abs(T[i])
    ad = (np.angle(L[i])-np.angle(T[i]))/(2*np.pi)
    print(' %2d  %9.3f %9.3f   %8.4f    %+.4f' % (m, abs(T[i]), abs(L[i]), rel, ad-round(ad)))
kk = (uniq // 10**12).astype(np.int64)
print()
print('narrow k range: %d .. %d ; distinct narrow k: %d' % (kk[nar].min(), kk[nar].max(), len(np.unique(kk[nar]))))
print('narrow passages: %d ; mean passage length: %.1f ; sqrt|N| = %.1f ; Y^(1/3) = %.1f'
      % (int(nar.sum()), cnt[nar].mean(), sN, Y**(1/3)))
# how many m in [1000,2000] are divisible by some narrow k, and what |L| they get
msH = np.arange(1000, 2001)
nk = np.unique(kk[nar])
div = np.array([bool(((m % nk) == 0).any()) for m in msH])
print('m in [1000,2000] divisible by some narrow k: %d of %d' % (div.sum(), len(msH)))
sub = msH[::10]
Ls = np.abs(literal_K(d, inv, nar, uniq, sub)) / sN
ds = np.array([bool(((m % nk) == 0).any()) for m in sub])
print('median |L_m|/sqrt|N|:  m with a narrow divisor %.2f   without %.2f'
      % (np.median(Ls[ds]), np.median(Ls[~ds])))
print('|L_m| in absolute terms: median %.0f ; Y^(1/3) = %.0f ; ratio %.2f'
      % (np.median(Ls)*sN, Y**(1/3), np.median(Ls)*sN/Y**(1/3)))
