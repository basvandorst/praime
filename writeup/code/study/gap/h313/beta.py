import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np, json, math
from oct import runs_of
def run_models(Y, mlo, mhi):
    d = pl.block(Y); u, pid, xs = pl.narrow_u(d); N = len(u)
    st, L = runs_of(pid, xs, u)
    k = d['k'][pid[st]].astype(float); j = d['j'][pid[st]].astype(float)
    xm = xs[st] + (L // 2)                      # run midpoint
    beta = np.array([ (Y % (int(x)*int(x))) / float(int(x)*int(x)) for x in xm ])
    th_jk = -j/k
    th_b  = -beta
    A = u[st]
    # recentre A for the beta model: A is the first u, step applies from i=0, same convention
    def ms(th):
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
    return dict(Y=Y, mhi=mhi, rT=rT, rG_jk=ms(th_jk), rG_beta=ms(th_b),
                med_farey=float(np.median(np.abs(beta - j/k))))
out={}
for Y in (10**8, 10**9, 10**10):
    for (a,b) in ((4,8),(128,256),(1024,2048)):
        r = run_models(Y,a,b); out['%d_%d'%(Y,b)] = r
        print('Y=%-9g m in (%4d,%4d]  rT=%.4f   rG(-j/k)=%8.4f   rG(-beta)=%8.4f   median|beta-j/k|=%.2e'
              %(Y,a,b,r['rT'],r['rG_jk'],r['rG_beta'],r['med_farey']))
json.dump(out,open('beta.json','w'),indent=1)
