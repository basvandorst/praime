import sys, json, math
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h308')
from harm import *
import numpy as np

out = {}
for Y, lab in ((10**10, 'exact-1e10'), (10730329857, 'random-1e10-0')):
    d = xlevel(Y); uniq, inv, nar, cnt, xc, npass = narrow_mask(d)
    N = int(nar[inv].sum())
    # P1: aggregate ratio of true passage sums to geometric-sum model, m = 1..100
    msR = np.arange(1, 101)
    num, den = passage_ratio(d, inv, nar, uniq, msR)
    R = num / den
    print('%s  R(m) m=1..8 : %s' % (lab, np.array2string(R[:8], precision=3)))
    print('%s  R(m) m=10,20,50,100: %.3f %.3f %.3f %.3f' % (lab, R[9], R[19], R[49], R[99]))
    print('%s  max |R-1| over m<=100 = %.3f at m=%d ; R within [0.95,1.05] for all m<=100? %s'
          % (lab, np.abs(R-1).max(), int(msR[np.abs(R-1).argmax()]),
             bool(((R > 0.95) & (R < 1.05)).all())))
    # P5 ingredients
    aT_small = np.abs(harmonics(d['u'][nar[inv]], msR)) / math.sqrt(N)
    M_supp = 0
    for i, m in enumerate(msR):
        if aT_small[i] < 0.2: M_supp = int(m)
        else: break
    M_valid = 0
    for i, m in enumerate(msR):
        if R[i] > 0.9: M_valid = int(m)
        else: break
    print('%s  M_supp=%d  M_valid=%d  |diff|=%d' % (lab, M_supp, M_valid, abs(M_supp-M_valid)))
    # P6: K's literal left side at high m
    msH = np.arange(1000, 2001, 10)
    L = literal_K(d, inv, nar, uniq, msH)
    T = harmonics(d['u'][nar[inv]], msH)
    aL = np.abs(L) / math.sqrt(N); aTh = np.abs(T) / math.sqrt(N)
    print('%s  med |L_m|/sqrt|N| (m 1000-2000) = %.4f   vs med |T_m|/sqrt|N| = %.4f   ratio L/T = %.3f'
          % (lab, np.median(aL), np.median(aTh), np.median(aL)/np.median(aTh)))
    print('%s  max |L_m|/sqrt|N| = %.3f ; |L| > 0.7 falsifier met? %s'
          % (lab, aL.max(), bool(np.median(aL) > 0.7)))
    out[lab] = dict(Y=int(Y), N=N, R_1to8=[float(v) for v in R[:8]],
                    R_max_dev=float(np.abs(R-1).max()), R_all_in_95_105=bool(((R>0.95)&(R<1.05)).all()),
                    M_supp=M_supp, M_valid=M_valid,
                    medL=float(np.median(aL)), medT_hi=float(np.median(aTh)),
                    maxL=float(aL.max()))
json.dump(out, open('/home/bas/praime/writeup/code/study/gap/h308/ident.json','w'), indent=1)
