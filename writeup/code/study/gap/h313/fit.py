import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np, json
from oct import runs_of
def fitted(Y, mlo, mhi):
    d = pl.block(Y); u, pid, xs = pl.narrow_u(d); N = len(u)
    st, L = runs_of(pid, xs, u)
    k = d['k'][pid[st]].astype(float); j = d['j'][pid[st]].astype(float)
    th_t = -j/k
    A_t = u[st]
    # least-squares AP per run on the UNWRAPPED u (unwrap by removing the theoretical step first)
    A_f = np.empty(len(L)); th_f = np.empty(len(L))
    for r in range(len(L)):
        s, n = st[r], L[r]
        i = np.arange(n, dtype=float)
        v = u[s:s+n] - th_t[r]*i          # residual against theoretical AP
        v = v - np.round(v - v[0])        # unwrap mod 1 around v[0]
        if n >= 2:
            b, a = np.polyfit(i, v, 1)
        else:
            b, a = 0.0, v[0]
        th_f[r] = th_t[r] + b; A_f[r] = a
    def ms(A, th):
        tot = 0.0
        for m in range(mlo+1, mhi+1):
            ph = m*th; den = np.sin(np.pi*ph); num = np.sin(np.pi*L*ph)
            geo = np.where(np.abs(den) < 1e-12, L.astype(float), num/np.where(np.abs(den) < 1e-12, 1.0, den))
            G = (np.exp(2j*np.pi*(m*th*(L-1)/2.0 + m*A))*geo).sum()
            tot += abs(G)**2
        return tot/((mhi-mlo)*N)
    rT = 0.0
    for m in range(mlo+1, mhi+1): rT += abs(np.exp(2j*np.pi*m*u).sum())**2
    rT /= (mhi-mlo)*N
    return dict(Y=Y, rT=rT, rG_theory=ms(A_t, th_t), rG_fit=ms(A_f, th_f),
                med_step_shift=float(np.median(np.abs(th_f-th_t))))
out={}
for Y in (10**8, 10**10):
    for (a,b) in ((4,8),(1024,2048)):
        r = fitted(Y,a,b); out['%d_%d'%(Y,b)] = r
        print('Y=%-9g m in (%4d,%4d]  rT=%.4f  rG(theory -j/k)=%8.4f  rG(least-squares)=%8.4f  median|dtheta|=%.2e'
              %(Y,a,b,r['rT'],r['rG_theory'],r['rG_fit'],r['med_step_shift']))
json.dump(out,open('fit.json','w'),indent=1)
