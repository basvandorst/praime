# Pure-norm cell sums for the hyperbola: A_c = sum_{n in cell} a_n e(k1 * 2 sqrt(n Y0)),
# a_n = a'(n) * cbar(lambda_n; k1) (proxy: band-restricted divisor count times the s-mean of the Fourier coefficient,
# as h53 did with r_2^*(n) cbar). lambda_n = 2 n^(3/2)/sqrt(Y0). Band: slope p'/q in [1, Y0^0.18).
# Reports sum_c |A_c|^2 / sum |a_n|^2 (1 = square-root cancellation; trivial bound = L).
import numpy as np, json, sys
from math import gcd
rng = np.random.default_rng(2)
def pedge_given_phi(lam, phi, S):
    th = rng.random(S); s = rng.random(S)
    decided = np.zeros(S, bool); edge = np.zeros(S, bool)
    for m in range(0, 400):
        W = 2*np.sqrt(2*(m+phi)/lam)
        d = np.abs(((th + m*s) + 0.5) % 1.0 - 0.5)
        new = (d < W/2) & ~decided
        edge |= new & ((1 - d) < W/2)
        decided |= new
        if decided.all() or W >= 2:
            edge |= ~decided; break
    return edge.mean()
def cbar_grid(lams, k, nphi=40, S=3000):
    phis = (np.arange(nphi)+0.5)/nphi
    out = []
    for lam in lams:
        P = np.array([pedge_given_phi(lam, p, S) for p in phis])
        out.append(np.sum(P*np.exp(-2j*np.pi*k*phis))/nphi)
    return np.array(out)
def aprime(nmax, smax):
    # a'(n) = #{(q,p') coprime, q p' = n, 1 <= p'/q < smax}
    a = np.zeros(nmax+1, dtype=np.int64)
    for q in range(1, int(nmax**0.5)+1):
        for pp in range(q, nmax//q + 1):
            if pp/q >= smax: break
            if gcd(q, pp) == 1: a[q*pp] += 1
    return a
if __name__ == '__main__':
    Y0s = [1e9, 1.37e9, 1.9e9]; k1 = 1
    lam_grid = np.arange(0.1, 6.01, 0.1)
    cb = cbar_grid(lam_grid, k1)
    print('cbar grid done; |cbar| at 0.5,1,2,3,5:', [round(abs(cb[np.argmin(abs(lam_grid-x))]),3) for x in [0.5,1,2,3,5]])
    res = {}
    for Y0 in Y0s:
        smax = Y0**0.18
        nmax = int((6*np.sqrt(Y0)/2)**(2/3))  # lambda <= 6
        ap = aprime(nmax, smax)
        n = np.arange(1, nmax+1); lam = 2*n**1.5/np.sqrt(Y0)
        c = np.interp(lam, lam_grid, cb.real) + 1j*np.interp(lam, lam_grid, cb.imag)
        c[lam < 0.1] = cb[0]
        a_n = ap[1:] * c
        phase = np.exp(2j*np.pi*k1*2*np.sqrt(n*Y0))
        for L in [30, 100]:
            lo = max(1, int((0.3*np.sqrt(Y0)/2)**(2/3)))  # lambda >= 0.3 to stay where edges live
            idx = np.arange(lo-1, nmax)
            ncell = len(idx)//L
            tot_A2 = 0.0; tot_a2 = 0.0
            for cidx in range(ncell):
                sl = idx[cidx*L:(cidx+1)*L]
                A = np.sum(a_n[sl]*phase[sl])
                tot_A2 += abs(A)**2; tot_a2 += np.sum(abs(a_n[sl])**2)
            res[f'{Y0:.3g}_L{L}'] = dict(Y0=Y0, L=L, ncells=ncell, n_range=[int(lo), int(nmax)],
                                        ratio=float(tot_A2/tot_a2), sum_a2=float(tot_a2),
                                        mean_aprime=float(ap[lo:].mean()))
            print(json.dumps(res[f'{Y0:.3g}_L{L}']))
    json.dump(res, open('cells.json','w'), indent=1)
