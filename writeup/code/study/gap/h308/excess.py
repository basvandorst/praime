import sys, math, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h308')
from harm import *
import numpy as np

# Is E|T_m|^2 = 1.42|N| explained by short-range correlation of e(m u_x) along x?
# E|T_m|^2 = N(1 + 2 sum_h (1-h/N) Re rho_m(h)),  rho_m(h) = E e(m(u_x - u_{x+h}))
out = {}
for Y, lab in ((10**10, 'exact-1e10'), (10730329857, 'random-1e10-0')):
    d = xlevel(Y); uniq, inv, nar, cnt, xc, npass = narrow_mask(d)
    keep = nar[inv]
    xs = d['xs'][keep]; uu = d['u'][keep]; N = len(uu)
    # consecutive-x pairs inside the narrow set (same passage or not)
    adj = np.flatnonzero(np.diff(xs) == 1)
    ms = np.arange(1000, 2001, 25)
    rho1 = []; rho2 = []
    for m in ms:
        ph = np.mod(m * uu, 1.0); z = np.exp(2j*np.pi*ph)
        rho1.append(np.real(z[adj] * np.conj(z[adj+1])).mean())
        a2 = np.flatnonzero(np.diff(xs, n=2) == 0)
        rho2.append(np.real(z[a2] * np.conj(z[a2+2])).mean())
    r1 = float(np.mean(rho1)); r2 = float(np.mean(rho2))
    frac = len(adj)/N
    pred = 1 + 2*frac*r1 + 2*frac*r2
    T = harmonics(uu, ms); rms2 = float((np.abs(T)**2).mean()/N)
    print('%-16s N=%6d  adjacent-x fraction %.3f' % (lab, N, frac))
    print('   mean rho_m(1) over m in [1000,2000] = %+.4f   rho_m(2) = %+.4f' % (r1, r2))
    print('   E|T_m|^2/|N| measured = %.3f   from lags 1-2 alone = %.3f' % (rms2, pred))
    out[lab] = dict(N=N, adj_frac=frac, rho1=r1, rho2=r2, rms2=rms2, pred=pred)
json.dump(out, open('/home/bas/praime/writeup/code/study/gap/h308/excess.json','w'), indent=1)
