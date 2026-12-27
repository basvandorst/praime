import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np
for Y in (10**8, 10**10):
    d = pl.block(Y); u, pid, xs = pl.narrow_u(d)
    N = len(u); fl = np.sqrt(N)
    T1 = np.abs(np.exp(2j*np.pi*u).sum())
    Tm = [np.abs(np.exp(2j*np.pi*m*u).sum())/fl for m in (1,2,3,4,8,64,1000)]
    print('Y=%g |N|=%d floor=%.1f  |T1|=%.2f (=%.4f of floor)'%(Y,N,fl,T1,T1/fl))
    print('   |T_m|/floor at m=1,2,3,4,8,64,1000:', ' '.join('%.3f'%v for v in Tm))
    # AP structure inside a passage: step vs -j/k
    ids, first = np.unique(pid, return_index=True)
    cnt = np.bincount(pid)[ids]
    big = ids[cnt >= 20][:400]
    errs, errs_emp = [], []
    for p in big:
        m = pid == p
        uu = u[m]; xx = xs[m]
        if not np.all(np.diff(xx) == 1):   # passage must be an x-interval for an AP to mean anything
            continue
        st = np.diff(uu); st = st - np.round(st)
        k = d['k'][p]; j = d['j'][p]
        th = -j/k; th = th - round(th)
        errs.append(np.abs(np.median(st) - th))
        errs_emp.append(float(np.std(st)))
    print('   passages that are x-intervals: %d of %d ; |median step - (-j/k)| median %.3g ; std of step within passage median %.3g'
          % (len(errs), len(big), np.median(errs), np.median(errs_emp)))
