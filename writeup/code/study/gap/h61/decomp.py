# Decomposition of sum_c |A_c|^2 for the pure-norm hyperbola cells (Y0 ~ 1e9, k1 = 1).
# (1) sharp cells: diagonal, resonant-h part (||2 beta_c h|| < 1/L), rest.
# (2) smooth long form: sum_h W(h/L) S(h), S(h) = sum_n a_n conj(a_{n+h}) e(2R(sqrt n - sqrt(n+h))) w(n), with plain weights too.
import numpy as np, json, sys
sys.argv = ['x']; from hyp_cells import cbar_grid, aprime
rng = np.random.default_rng(5)
out = {}
lam_grid = np.arange(0.1, 6.01, 0.1); cb = cbar_grid(lam_grid, 1, nphi=30, S=2000)
for Y0 in [1e9, 1.37e9, 4e9]:
    R = np.sqrt(Y0); smax = Y0**0.18
    nmax = int((6*R/2)**(2/3)); lo = max(1, int((0.3*R/2)**(2/3)))
    ap = aprime(nmax, smax); n = np.arange(1, nmax+1).astype(float); lam = 2*n**1.5/R
    c = np.interp(lam, lam_grid, cb.real) + 1j*np.interp(lam, lam_grid, cb.imag); c[lam < 0.1] = cb[0]
    a = ap[1:]*c; a[:lo-1] = 0
    ph = np.exp(2j*np.pi*2*R*np.sqrt(n))
    for L in [30, 100]:
        idx = np.arange(lo-1, nmax); ncell = len(idx)//L
        diag = 0.0; res = 0.0; rest = 0.0; tot = 0.0
        for ci in range(ncell):
            sl = idx[ci*L:(ci+1)*L]; b = a[sl]*ph[sl]
            A = b.sum(); tot += abs(A)**2; diag += np.sum(abs(b)**2)
            n0 = n[sl[0]]; beta = R/(4*n0**1.5)
            for h in range(1, L):
                S = 2*np.real(np.sum(b[:-h]*np.conj(b[h:])))
                if abs(((2*beta*h)+0.5) % 1 - 0.5) < 1.0/L: res += S
                else: rest += S
        out[f'{Y0:.3g}_L{L}_sharp'] = dict(cells=ncell, total=tot, diag=diag, resonant=res, rest=rest, ratio=tot/diag)
        # smooth long form (W = triangle, i.e. Fejer-type; cells of length L): sum_h (1-|h|/L) S(h) over the whole range
        bb = a*ph; bb[:lo-1] = 0
        Sh = []; Sh_plain = []
        for h in range(1, L):
            Sh.append(np.sum(bb[:-h]*np.conj(bb[h:])))
            pl = np.zeros_like(bb); pl[lo-1:] = ph[lo-1:]
            Sh_plain.append(np.sum(pl[:-h]*np.conj(pl[h:])))
        Sh = np.array(Sh); Sh_plain = np.array(Sh_plain); hs = np.arange(1, L)
        Nn = nmax - lo + 1
        out[f'{Y0:.3g}_L{L}_long'] = dict(N=Nn, diag=float(np.sum(abs(bb)**2)),
            offdiag=float(2*np.real(np.sum((1-hs/L)*Sh))),
            sum_abs_S=float(np.sum(abs(Sh))), vdc_scale_L32N12=float(L**1.5*Nn**0.5),
            plain_sum_abs_S=float(np.sum(abs(Sh_plain))), plain_diag=float(Nn),
            plain_max_S_over_sqrt_hN=float(np.max(abs(Sh_plain)/np.sqrt(hs*Nn))),
            mean_abs_S_over_sqrtN=float(np.mean(abs(Sh))/np.sqrt(Nn)))
        print(json.dumps({k: (round(v,3) if isinstance(v,float) else v) for k,v in out[f'{Y0:.3g}_L{L}_sharp'].items()}))
        print(json.dumps({k: (round(v,3) if isinstance(v,float) else v) for k,v in out[f'{Y0:.3g}_L{L}_long'].items()}))
json.dump(out, open('decomp.json','w'), indent=1)
