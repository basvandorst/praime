"""The decisive test for P1, done the only way the window sizes allow.

lpf(d) = d for prime d, so any regression on lpf or 1/lpf is near-collinear with
primality and cannot discriminate (part.py: controlling 1/lpf drops the gap to
z=+0.6, controlling Dnar leaves z=+2.9 -- the two "controls" disagree because
one of them IS the label).

So: fit the small-factor effect on COMPOSITES ONLY, against
    S(d) = sum over primes p | d with p < d of 1/p        (= 0 for prime d),
extrapolate the fit to S = 0, and compare with the measured prime mean.
  intercept ~ prime mean  -> primes are just the no-small-factor endpoint,
                             i.e. small-factor-freeness, a multiplicative density
  prime mean > intercept  -> a residual prime excess over the density
Also: per-prime coefficients, r_d ~ sum_p c_p [p | d], which exposes the
multiplicative structure directly; the density story predicts c_p ~ -kappa/p.
"""
import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from pl import perx, narrow_set
from mach import cd
from cls import spf_table, factor, detrend_median, detrend_quad, spearman


def Sfun(d, spf):
    f = factor(d, spf)
    return sum(1.0 / p for p in f if p < d)


def wls(y, X, names):
    A = np.column_stack([np.ones(len(y))] + list(X))
    coef, res, rank, sv = np.linalg.lstsq(A, y, rcond=None)
    yh = A @ coef
    e = y - yh
    n, k = A.shape
    s2 = (e @ e) / max(n - k, 1)
    cov = s2 * np.linalg.pinv(A.T @ A)
    se = np.sqrt(np.diag(cov))
    return dict(names=['const'] + names,
                coef=[float(v) for v in coef],
                se=[float(v) for v in se],
                t=[float(c / s) if s > 0 else None for c, s in zip(coef, se)],
                resid=e)


def run(Y, M=2000):
    d = perx(Y)
    x, u, pid, kk = narrow_set(d)
    N = len(x); P = int(d['narrow'].sum()); ell = N / P; W = int(d['W'])
    kmin = int(kk.min())
    dmax = int(2.2 * ell) + 10
    c, npair = cd(x, u, M, dmax)
    ds_star = int(np.argmax(c[1:]) + 1)
    spf = spf_table(max(dmax, 10))
    out = dict(Y=Y, N=N, P=P, ell=ell, W=W, kmin=kmin, dstar=ds_star, M=M)
    for tag, (a, b) in (('W357', (max(1, round(0.5 * ds_star)),
                                  round(1.5 * ds_star))),
                        ('wide', (max(1, round(0.3 * ds_star)),
                                  min(dmax, round(2.0 * ds_star))))):
        ds = np.array(range(a, b + 1))
        blk = {'window': [a, b], 'n': len(ds)}
        for dt, r in (('med', detrend_median(c, list(ds))),
                      ('quad', detrend_quad(c, list(ds)))):
            S = np.array([Sfun(int(t), spf) for t in ds])
            isp = S == 0.0
            comp = ~isp
            # fit on composites only, extrapolate to S = 0
            f = wls(r[comp], [S[comp]], ['S'])
            icpt, se_i = f['coef'][0], f['se'][0]
            pm = float(r[isp].mean())
            pse = float(r[isp].std(ddof=1) / math.sqrt(isp.sum())) if isp.sum() > 1 else None
            exc = pm - icpt
            exc_se = math.sqrt((pse or 0) ** 2 + se_i ** 2)
            # per-prime coefficients for the small primes present
            ps = [p for p in (2, 3, 5, 7, 11, 13) if any(int(t) % p == 0 and int(t) != p for t in ds)]
            X = [np.array([1.0 if (int(t) % p == 0 and int(t) != p) else 0.0
                           for t in ds]) for p in ps]
            g = wls(r, X, [f'p{p}' for p in ps])
            blk[dt] = dict(
                n_prime=int(isp.sum()), n_comp=int(comp.sum()),
                fit_S=dict(intercept=icpt, se=se_i, slope=f['coef'][1],
                           slope_se=f['se'][1], slope_t=f['t'][1]),
                prime_mean=pm, prime_se=pse,
                excess=exc, excess_se=exc_se,
                excess_z=(exc / exc_se if exc_se > 0 else None),
                rho_S_comp=spearman(r[comp], S[comp]),
                per_prime=dict(zip(g['names'], zip(g['coef'], g['se'], g['t']))),
                per_prime_names=g['names'],
                per_prime_coef=g['coef'], per_prime_se=g['se'], per_prime_t=g['t'],
                primes_used=ps,
            )
        out[tag] = blk
    return out


if __name__ == '__main__':
    res = {}
    for arg in sys.argv[1:]:
        Y = int(arg)
        o = run(Y)
        res[str(Y)] = o
        print(f"\nY={Y}  N={o['N']} ell={o['ell']:.1f} W={o['W']} d*={o['dstar']}")
        for tag in ('W357', 'wide'):
            for dt in ('med', 'quad'):
                b = o[tag][dt]
                fs = b['fit_S']
                print(f"  [{tag}/{dt}] window={o[tag]['window']} "
                      f"nprime={b['n_prime']} ncomp={b['n_comp']}")
                print(f"     composites-only fit r = {fs['intercept']:+.5f}"
                      f"({fs['se']:.5f}) + {fs['slope']:+.5f}"
                      f"({fs['slope_se']:.5f})*S   slope t={fs['slope_t']:+.2f}"
                      f"   rho(r,S|comp)={b['rho_S_comp']:+.3f}")
                print(f"     prime mean={b['prime_mean']:+.5f}"
                      f"({b['prime_se']:.5f})  EXCESS over extrapolation="
                      f"{b['excess']:+.5f}({b['excess_se']:.5f})  "
                      f"z={b['excess_z']:+.2f}")
                pp = "  ".join(f"{n}={c:+.5f}/{s:.5f}(t{t:+.1f})" for n, c, s, t
                               in zip(b['per_prime_names'], b['per_prime_coef'],
                                      b['per_prime_se'], b['per_prime_t']))
                print(f"     per-prime: {pp}")
    json.dump(res, open(f'ext_{len(sys.argv)-1}.json', 'w'))
