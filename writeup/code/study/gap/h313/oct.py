import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np, json

def runs_of(pid, xs, u):
    """maximal x-intervals inside a passage: (start_index, length)"""
    brk = np.nonzero((np.diff(xs) != 1) | (np.diff(pid) != 0))[0] + 1
    st = np.concatenate(([0], brk)); en = np.concatenate((brk, [len(xs)]))
    return st, en - st

def octave(Y, mlo, mhi):
    d = pl.block(Y); u, pid, xs = pl.narrow_u(d); N = len(u)
    st, L = runs_of(pid, xs, u)
    k = d['k'][pid[st]].astype(np.float64); j = d['j'][pid[st]].astype(np.float64)
    th = -j / k
    A = u[st]
    rT = rG = rE = 0.0
    for m in range(mlo + 1, mhi + 1):
        T = np.exp(2j * np.pi * m * u).sum()
        ph = m * th
        den = np.sin(np.pi * ph)
        num = np.sin(np.pi * L * ph)
        geo = np.where(np.abs(den) < 1e-12, L.astype(np.float64), num / np.where(np.abs(den) < 1e-12, 1.0, den))
        # geometric sum  sum_{i<L} e(m i th) = e(m(L-1)th/2) * sin(pi L m th)/sin(pi m th)
        G = (np.exp(2j * np.pi * (m * th * (L - 1) / 2.0 + m * A)) * geo).sum()
        E = T - G
        rT += abs(T)**2; rG += abs(G)**2; rE += abs(E)**2
    nm = mhi - mlo
    return dict(Y=Y, N=N, nruns=len(L), meanL=float(L.mean()), mlo=mlo, mhi=mhi,
                rT=rT / (nm * N), rG=rG / (nm * N), rE=rE / (nm * N))

out = {}
for Y in (10**8, 10**9, 10**10):
    r = octave(Y, 1024, 2048)
    out[str(Y)] = r
    print('Y=%-10g |N|=%-7d runs=%-6d meanL=%6.2f   rT=%.4f  rG=%.4f  rE=%.4f' %
          (Y, r['N'], r['nruns'], r['meanL'], r['rT'], r['rG'], r['rE']))
json.dump(out, open('oct.json', 'w'), indent=1)
