#!/usr/bin/env python3
"""h152: Fourier structure of Phi(alpha, beta'; gamma) = 1[1 - alpha <= m(beta')], m = min_k (k^2 gamma + ||k beta'||),
and the split V = M + C: M = marginal (r' = 0 line) = sum_x Fbar_gamma(1 - {Y/x}) = weighted band-divisor count of the
integers Y .. Y + 1.31 Y^(1/3); C = conditional part (r' != 0). Measures the variance split on real hulls (window of Y).
Usage: marginal.py [Y0] [nwin]
"""
import sys, json, math, time
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h150')
from common import hull_edges, BETA

G = 1 << 14  # beta' grid for the law of m

def m_of_beta(gamma, G=G):
    R = 2 / math.sqrt(gamma); W = int(1.5 * R + 3)
    b = (np.arange(G) + 0.5) / G
    m = np.full(G, np.inf)
    for k in range(1, W + 1):
        kb = k * b; d = np.abs(kb - np.rint(kb))
        m = np.minimum(m, k * k * gamma + d)
    return m

def survival(m):
    """Fbar(t) = P(m >= t) on a t-grid; returns sorted m for interpolation"""
    return np.sort(m)

def Fbar_eval(ms, t):
    # fraction of ms >= t  (ms sorted ascending)
    return 1.0 - np.searchsorted(ms, t, side='left') / len(ms)

def main():
    Y0 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
    nwin = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    t0 = time.time()
    z = Y0 ** BETA; A = Y0 ** 0.5
    xs = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64)
    gam = Y0 / xs.astype(float) ** 3
    # tabulate the law of m at 40 gammas (log-spaced), scaled by gamma^(1/3)
    ng = 40
    lg = np.linspace(math.log(gam.min()) - 1e-9, math.log(gam.max()) + 1e-9, ng)
    tabs = []; rho_tab = []; F2_tab = []
    for L in lg:
        g = math.exp(L); m = m_of_beta(g); ms = np.sort(m)
        tabs.append(ms / g ** (1 / 3))   # scaled
        rho = m.mean(); rho_tab.append(rho)
        # int Fbar^2 dt = E min(m, m') for independent copies
        # = int_0^inf P(m>=t)^2 dt ; compute on the sorted sample
        F = 1.0 - np.arange(len(ms)) / len(ms)   # Fbar at t = ms[i] (left-continuous)
        dt = np.diff(np.concatenate(([0.0], ms)))
        F2 = float(np.sum(F ** 2 * dt)); F2_tab.append(F2)
    rho_tab = np.array(rho_tab); F2_tab = np.array(F2_tab)
    share_marg = (F2_tab - rho_tab ** 2) / (rho_tab - rho_tab ** 2)
    law = []
    for i in range(0, ng, 8):
        g = math.exp(lg[i]); law.append(dict(gamma=g, R=2 / math.sqrt(g), rho=float(rho_tab[i]),
                                              rho_scaled=float(rho_tab[i] / g ** (1 / 3)), share_marginal=float(share_marg[i])))
    print("law of m: gamma, R, rho, rho/gamma^(1/3), marginal share of Var Phi")
    for d in law: print("  %.3e  R=%6.1f  rho=%.5f  %.4f  share=%.3f" % (d['gamma'], d['R'], d['rho'], d['rho_scaled'], d['share_marginal']))
    # nearest-gamma table index per x
    idx = np.clip(np.rint((np.log(gam) - lg[0]) / (lg[1] - lg[0])).astype(int), 0, ng - 1)
    g13 = gam ** (1 / 3)
    # window
    Vs = []; Ms = []; mu_exact = float(np.sum(rho_tab[idx]))
    for Y in range(Y0, Y0 + nwin):
        hull, _ = hull_edges(Y)
        V = len(hull)
        t = ((-Y) % xs) / xs.astype(float)         # 1 - {Y/x}
        ts = t / g13
        M = 0.0
        # group by table index for speed
        for i in np.unique(idx):
            sel = idx == i
            M += float(np.sum(Fbar_eval(tabs[i], ts[sel])))
        Vs.append(V); Ms.append(M)
    Vs = np.array(Vs, float); Ms = np.array(Ms); Cs = Vs - Ms
    T = Y0 ** (1 / 6); ell = math.log(A / z)
    out = dict(Y0=Y0, nwin=nwin, n_x=int(len(xs)), mu_exact_model=mu_exact, meanV=Vs.mean(), meanM=Ms.mean(), meanC=Cs.mean(),
               varV=Vs.var(), varM=Ms.var(), varC=Cs.var(), cov_MC=float(np.cov(Ms, Cs)[0, 1]),
               corr_VM=float(np.corrcoef(Vs, Ms)[0, 1]), corr_MC=float(np.corrcoef(Ms, Cs)[0, 1]),
               varV_T2ell2=Vs.var() / (T * T * ell * ell), varM_T2ell2=Ms.var() / (T * T * ell * ell), varC_T2ell2=Cs.var() / (T * T * ell * ell),
               law=law, seconds=time.time() - t0)
    print(json.dumps({k: v for k, v in out.items() if k != 'law'}, indent=1))
    json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH152/marginal_%d.json' % Y0, 'w'), indent=1)

if __name__ == '__main__':
    main()
