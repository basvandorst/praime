import sys, json, math
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h308')
from harm import *
import numpy as np

rng = np.random.default_rng(20261227)
for _ in range(6): rng.integers(1, 10**8)          # advance past the open-run draws
Y = int(10**11 + rng.integers(1, 10**10))
X = math.isqrt(Y); c = Y - X*X
print('HELD-OUT Y = %d   X = %d   c = %d   c/X = %.2f' % (Y, X, c, c/X))
d = xlevel(Y); uniq, inv, nar, cnt, xc, npass = narrow_mask(d)
keep = nar[inv]; uu = d['u'][keep]; N = int(keep.sum()); sN = math.sqrt(N)
ms = np.arange(1, 2001)
T = harmonics(uu, ms); aT = np.abs(T)/sN
i_hi = (ms>=1000)&(ms<=2000); i_lo = (ms>=200)&(ms<=400)
mx = aT[3:].max(); P7 = mx/math.sqrt(math.log(2000))
ctrl = np.empty(2000)
for _b in range(0, 2000, 25):
    _n = min(25, 2000-_b)
    ctrl[_b:_b+_n] = np.abs(np.exp(2j*np.pi*rng.random((_n, N))).sum(axis=1))/sN
W = float((np.abs(T)/(np.pi*ms)).sum())
msR = np.arange(1,101); num,den = passage_ratio(d, inv, nar, uniq, msR); R = num/den
M_supp=0
for i,m in enumerate(msR):
    if aT[i] < 0.2: M_supp=int(m)
    else: break
M_valid=0
for i,m in enumerate(msR):
    if R[i] > 0.9: M_valid=int(m)
    else: break
print()
print('P7  max_{4<=m<=2000}|T_m| / sqrt(|N| ln 2000) = %.3f   band [0.9,1.6] -> %s'
      % (P7, 'HOLDS' if 0.9 <= P7 <= 1.6 else 'FAILS'))
print('P2  flatness med[1000,2000]/med[200,400]     = %.3f   band [0.80,1.25] -> %s'
      % (np.median(aT[i_hi])/np.median(aT[i_lo]), 'HOLDS' if 0.80 <= np.median(aT[i_hi])/np.median(aT[i_lo]) <= 1.25 else 'FAILS'))
print('P3  control median %.4f (Rayleigh 0.83255) ; control rms %.4f ; falsifier [0.95,1.05] -> %s'
      % (np.median(ctrl), math.sqrt((ctrl**2).mean()), 'HOLDS' if not (0.95 <= np.median(ctrl) <= 1.05) else 'FAILS'))
print('    measured med_hi %.4f ; med_hi / control median = %.3f ; measured rms %.4f'
      % (np.median(aT[i_hi]), np.median(aT[i_hi])/np.median(ctrl), math.sqrt((aT[i_hi]**2).mean())))
print('P4  |T_1| = %.3f ; |T_1|/sqrt|N| = %.5f ; floor sqrt|N| = %.1f -> %s'
      % (abs(T[0]), aT[0], sN, 'HOLDS' if aT[0] < 0.1 else 'FAILS'))
print('P5  M_supp = %d  M_valid = %d  |diff| = %d -> %s'
      % (M_supp, M_valid, abs(M_supp-M_valid), 'HOLDS' if abs(M_supp-M_valid) <= 2 else 'FAILS'))
print('P1  R(m) m=1..8: %s ; all in [0.95,1.05]? %s -> %s'
      % (np.array2string(R[:8], precision=3), bool(((R>0.95)&(R<1.05)).all()),
         'HOLDS' if not ((R>0.95)&(R<1.05)).all() else 'FAILS'))
print('P8  W/Y^(1/3) = %.4f' % (W/Y**(1/3)))
json.dump(dict(Y=Y, c=c, c_over_X=c/X, N=N, P7=float(P7),
               flat=float(np.median(aT[i_hi])/np.median(aT[i_lo])),
               ctrl_med=float(np.median(ctrl)), ctrl_rms=float(math.sqrt((ctrl**2).mean())),
               med_hi=float(np.median(aT[i_hi])), rms_hi=float(math.sqrt((aT[i_hi]**2).mean())),
               T1=float(abs(T[0])), T1_rel=float(aT[0]), M_supp=M_supp, M_valid=M_valid,
               R_1to8=[float(v) for v in R[:8]], W_over_Y13=W/Y**(1/3)),
          open('/home/bas/praime/writeup/code/study/gap/h308/heldout.json','w'), indent=1)
