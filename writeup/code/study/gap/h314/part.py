"""Partial-correlation analysis: does PRIME survive after controlling for the
divisor structure?  Head-to-head of candidate predictors of r_d.

Registered in PREDICTION.txt P2: "If P2 holds and P1's gap vanishes once Dnar
is controlled, the answer is divisor structure in the narrow-k window, which is
neither primality nor lpf."
"""
import sys, json, math, random
import numpy as np
sys.path.insert(0, '.')
from pl import perx, narrow_set
from mach import cd
from cls import spf_table, factor, detrend_median, detrend_quad, spearman, gap


def predictors(ds, spf, kmin, W):
    P = {}
    P['Dnar'] = np.array([sum(1 for k in range(kmin, W + 1) if d % k == 0)
                          for d in ds], float)
    P['Dnar_prop'] = np.array([sum(1 for k in range(kmin, min(W, d - 1) + 1)
                                   if d % k == 0) for d in ds], float)
    P['tau'] = np.array([int(np.prod([e + 1 for e in factor(d, spf).values()]))
                         for d in ds], float)
    P['omega'] = np.array([len(factor(d, spf)) for d in ds], float)
    P['lpf'] = np.array([min(factor(d, spf)) for d in ds], float)
    P['invlpf'] = 1.0 / P['lpf']
    P['harm'] = np.array([sum(1.0 / k for k in range(kmin, W + 1) if d % k == 0)
                          for d in ds], float)
    P['isprime'] = np.array([1.0 if (len(factor(d, spf)) == 1 and
                                     sum(factor(d, spf).values()) == 1) else 0.0
                             for d in ds], float)
    return P


def ols_resid(y, X):
    A = np.column_stack([np.ones(len(y))] + list(X))
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - A @ coef, coef


def run(Y, M=2000, note=''):
    d = perx(Y)
    x, u, pid, kk = narrow_set(d)
    N = len(x); P = int(d['narrow'].sum()); ell = N / P; W = int(d['W'])
    kmin = int(kk.min())
    dmax = int(2.2 * ell) + 10
    c, npair = cd(x, u, M, dmax)
    ds_star = int(np.argmax(c[1:]) + 1)
    spf = spf_table(max(dmax, 10))
    out = dict(Y=Y, note=note, N=N, P=P, ell=ell, W=W, kmin=kmin,
               dstar=ds_star, dmax=dmax)
    for tag, (a, b) in (('W357', (max(1, round(0.5 * ds_star)),
                                  round(1.5 * ds_star))),
                        ('wide', (max(1, round(0.3 * ds_star)),
                                  min(dmax, round(2.0 * ds_star))))):
        ds = list(range(a, b + 1))
        r = detrend_median(c, ds)
        rq = detrend_quad(c, ds)
        pred = predictors(ds, spf, kmin, W)
        isp = pred['isprime'] > 0.5
        comp = ~isp & (np.array(ds) > 1)
        blk = dict(window=[a, b], n=len(ds), null_se=1 / math.sqrt(len(ds) - 1),
                   nprime=int(isp.sum()), ncomp=int(comp.sum()),
                   n_above_W=int((np.array(ds) > W).sum()))
        # head-to-head single predictors
        blk['rho'] = {k: dict(med=spearman(r, v), quad=spearman(rq, v))
                      for k, v in pred.items() if k != 'isprime'}
        blk['rho']['isprime'] = dict(med=spearman(r, pred['isprime']),
                                     quad=spearman(rq, pred['isprime']))
        # is prime / composite separable at matched Dnar?
        dn = pred['Dnar']
        shared = sorted(set(dn[isp]).intersection(set(dn[comp])))
        blk['Dnar_prime_values'] = sorted(set(dn[isp].tolist()))
        blk['Dnar_comp_values'] = sorted(set(dn[comp].tolist()))[:12]
        blk['Dnar_shared'] = shared
        matched = []
        for v in shared:
            m1 = isp & (dn == v); m2 = comp & (dn == v)
            if m1.sum() >= 2 and m2.sum() >= 2:
                g = gap(r, m1, m2)
                matched.append(dict(Dnar=float(v), **g))
        blk['matched'] = matched
        # partial: regress out each predictor, then PRIME vs COMP
        blk['after_control'] = {}
        for k in ('Dnar', 'harm', 'tau', 'omega', 'invlpf', 'Dnar_prop'):
            e, coef = ols_resid(r, [pred[k]])
            g = gap(e, isp, comp)
            blk['after_control'][k] = dict(coef=float(coef[1]),
                                           **(g if g else {}))
        e2, _ = ols_resid(r, [pred['Dnar'], pred['harm']])
        g2 = gap(e2, isp, comp)
        blk['after_control']['Dnar+harm'] = g2
        blk['raw_prime_vs_comp'] = gap(r, isp, comp)
        out[tag] = blk
    return out


if __name__ == '__main__':
    res = {}
    for arg in sys.argv[1:]:
        Y = int(arg)
        o = run(Y)
        res[str(Y)] = o
        print(f"\nY={Y} N={o['N']} ell={o['ell']:.1f} W={o['W']} kmin={o['kmin']} "
              f"d*={o['dstar']}")
        for tag in ('W357', 'wide'):
            b = o[tag]
            print(f"  [{tag}] window={b['window']} n={b['n']} "
                  f"nprime={b['nprime']} ncomp={b['ncomp']} "
                  f"d>W: {b['n_above_W']}  null_se={b['null_se']:.3f}")
            rr = b['rho']
            print("     rho(r,*) med: " + "  ".join(
                f"{k}={v['med']:+.3f}" for k, v in rr.items()))
            print(f"     Dnar primes={b['Dnar_prime_values']} "
                  f"comp={b['Dnar_comp_values']} shared={b['Dnar_shared']}")
            for m in b['matched']:
                print(f"       matched Dnar={m['Dnar']:.0f}: "
                      f"prime {m['mean1']:+.5f}(n={m['n1']}) vs "
                      f"comp {m['mean2']:+.5f}(n={m['n2']})  z={m['z']:+.2f}")
            g = b['raw_prime_vs_comp']
            print(f"     raw PRIME-COMP z={g['z']:+.2f}")
            for k, v in b['after_control'].items():
                if v and v.get('z') is not None:
                    print(f"       after controlling {k:10s}: z={v['z']:+.2f} "
                          f"gap={v['gap']:+.6f}")
    json.dump(res, open(f'part_{len(sys.argv)-1}.json', 'w'))
