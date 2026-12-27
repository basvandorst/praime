"""Class analysis of c_d: primality vs small-factor-freeness vs divisor count.

P1  prime vs composite-with-lpf>=7, detrended two ways
P2  Spearman(r_d, Dnar(d))
P3  the same comparison on npair_d and on chat_d
P4  p-values for "top eight all prime"
P5  permutation p for section 357's rho_p
"""
import sys, json, math, random
import numpy as np
sys.path.insert(0, '.')
from pl import perx, narrow_set
from mach import cd

RNG = random.Random(3141592)


def spf_table(n):
    """smallest prime factor for 0..n"""
    s = np.zeros(n + 1, dtype=np.int64)
    for p in range(2, n + 1):
        if s[p] == 0:
            s[p::p] = np.where(s[p::p] == 0, p, s[p::p])
    return s


def factor(d, spf):
    f = {}
    while d > 1:
        p = int(spf[d]); f[p] = f.get(p, 0) + 1; d //= p
    return f


def classify(ds, spf):
    """dict class -> boolean array over the list ds"""
    out = {k: [] for k in ('PRIME', 'PP', 'SPF7', 'SPF5', 'EVEN', 'DIV3',
                           'COP6', 'COP30', 'SEMI', 'COMP')}
    for d in ds:
        f = factor(d, spf)
        isp = (len(f) == 1 and sum(f.values()) == 1)
        lpf = min(f) if f else 0
        comp = not isp and d > 1
        out['PRIME'].append(isp)
        out['PP'].append(len(f) == 1 and sum(f.values()) >= 2)
        out['SPF7'].append(comp and lpf >= 7)
        out['SPF5'].append(comp and lpf >= 5)
        out['EVEN'].append(comp and 2 in f)
        out['DIV3'].append(comp and 2 not in f and 3 in f)
        out['COP6'].append(comp and lpf >= 5)
        out['COP30'].append(comp and lpf >= 7)
        out['SEMI'].append(comp and sum(f.values()) == 2 and lpf >= 7)
        out['COMP'].append(comp)
    return {k: np.array(v, dtype=bool) for k, v in out.items()}


def detrend_median(c, ds, h=5):
    r = []
    for d in ds:
        nb = [c[e] for e in range(d - h, d + h + 1)
              if e != d and 1 <= e < len(c)]
        r.append(c[d] - float(np.median(nb)))
    return np.array(r)


def detrend_quad(c, ds):
    x = np.array(ds, dtype=float)
    y = np.array([c[d] for d in ds], dtype=float)
    A = np.vstack([x ** 2, x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - A @ coef


def gap(r, m1, m2):
    a, b = r[m1], r[m2]
    if len(a) < 2 or len(b) < 2:
        return None
    se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    g = a.mean() - b.mean()
    return dict(mean1=float(a.mean()), mean2=float(b.mean()), n1=len(a),
                n2=len(b), gap=float(g), se=float(se),
                z=float(g / se) if se > 0 else None)


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    return float((ra * rb).sum() / math.sqrt((ra ** 2).sum() * (rb ** 2).sum()))


def analyse(Y, M=2000, label=''):
    d = perx(Y)
    x, u, pid, kk = narrow_set(d)
    N = len(x); P = int(d['narrow'].sum()); ell = N / P; W = int(d['W'])
    kmin = int(kk.min())
    dmax = int(2.2 * ell) + 10
    c, npair = cd(x, u, M, dmax)
    ds_star = int(np.argmax(c[1:]) + 1)
    lo, hi = max(1, round(0.5 * ds_star)), round(1.5 * ds_star)
    wide_lo, wide_hi = max(1, round(0.3 * ds_star)), min(dmax, round(2.0 * ds_star))
    spf = spf_table(max(dmax, 10))
    res = dict(Y=Y, label=label, N=N, P=P, ell=ell, W=W, kmin=kmin, M=M,
               dmax=dmax, dstar=ds_star, window=[lo, hi],
               wide=[wide_lo, wide_hi], c=c.tolist(), npair=npair.tolist())

    for tag, (a, b) in (('W357', (lo, hi)), ('wide', (wide_lo, wide_hi))):
        ds = list(range(a, b + 1))
        cls = classify(ds, spf)
        Dnar = np.array([sum(1 for k in range(kmin, W + 1) if dd % k == 0)
                         for dd in ds], dtype=float)
        tau = np.array([len(factor(dd, spf)) for dd in ds], dtype=float)
        blk = {}
        for dt_name, r in (('med', detrend_median(c, ds)),
                           ('quad', detrend_quad(c, ds))):
            blk[dt_name] = dict(
                P1=gap(r, cls['PRIME'], cls['SPF7']),
                P1_5=gap(r, cls['PRIME'], cls['SPF5']),
                prime_vs_comp=gap(r, cls['PRIME'], cls['COMP']),
                prime_vs_even=gap(r, cls['PRIME'], cls['EVEN']),
                spf7_vs_even=gap(r, cls['PRIME'] & False | cls['SPF7'],
                                 cls['EVEN']),
                prime_vs_pp=gap(r, cls['PRIME'], cls['PP']),
                prime_vs_semi=gap(r, cls['PRIME'], cls['SEMI']),
                rho_Dnar=spearman(r, Dnar),
                rho_tau=spearman(r, tau),
                n=len(ds), null_se=1.0 / math.sqrt(len(ds) - 1),
                class_means={k: (float(r[v].mean()), int(v.sum()))
                             for k, v in cls.items() if v.sum() >= 2},
            )
        # P3: pair count, and per-pair kernel mean
        rn = detrend_median(np.array(npair, dtype=float), ds)
        chat = np.array([c[dd] * (M * N) / (2.0 * npair[dd]) if npair[dd] else 0.0
                         for dd in range(len(c))])
        rc = detrend_median(chat, ds)
        blk['npair'] = dict(P3=gap(rn, cls['PRIME'], cls['SPF7']),
                            prime_vs_comp=gap(rn, cls['PRIME'], cls['COMP']))
        blk['chat'] = dict(P1=gap(rc, cls['PRIME'], cls['SPF7']),
                           prime_vs_comp=gap(rc, cls['PRIME'], cls['COMP']))
        # P5: permutation p for rho_p on raw c
        cw = np.array([c[dd] for dd in ds])
        pm = cls['PRIME']
        obs = cw[pm].mean() / cw[~pm].mean()
        cnt = 0
        rr = random.Random(3141592 + a)
        idx = np.arange(len(ds))
        for _ in range(20000):
            perm = np.array(rr.sample(list(idx), len(idx)))
            pp = pm[perm]
            if cw[pp].mean() / cw[~pp].mean() >= obs:
                cnt += 1
        blk['P5'] = dict(rho_p=float(obs), p=(cnt + 1) / 20001.0,
                         nprime=int(pm.sum()), ncomp=int((~pm).sum()))
        # P4: top-eight-all-prime, naive and trend preserving
        top8 = [ds[i] for i in np.argsort(-cw)[:8]]
        allp = all(cls['PRIME'][ds.index(t)] for t in top8)
        npr = int(pm.sum()); n = len(ds)
        naive = (math.comb(npr, 8) / math.comb(n, 8)) if npr >= 8 else 0.0
        rmed = detrend_median(c, ds)
        trend = cw - rmed
        cnt4 = 0
        rr2 = random.Random(271828 + a)
        for _ in range(20000):
            perm = np.array(rr2.sample(list(idx), len(idx)))
            cp = trend + rmed[perm]
            t8 = np.argsort(-cp)[:8]
            if pm[t8].all():
                cnt4 += 1
        blk['P4'] = dict(top8=[int(t) for t in top8], all_prime=bool(allp),
                         naive_p=naive, perm_p=(cnt4 + 1) / 20001.0,
                         nprime=npr, nwin=n)
        res[tag] = blk
    return res


if __name__ == '__main__':
    out = {}
    for arg in sys.argv[1:]:
        Y = int(arg)
        r = analyse(Y)
        out[str(Y)] = r
        b = r['W357']['med']; q = r['W357']['quad']
        print(f"\nY={Y}  N={r['N']} P={r['P']} ell={r['ell']:.2f} W={r['W']} "
              f"kmin={r['kmin']} d*={r['dstar']} window={r['window']}")
        def z(g):
            return 'n/a' if g is None else f"{g['z']:+.2f}"
        for nm, blk in (('median-detrend', b), ('quad-detrend', q)):
            g = blk['P1']; gc = blk['prime_vs_comp']; g5 = blk['P1_5']
            gs = ('n/a' if g is None else
                  f"gap={g['gap']:+.5f} se={g['se']:.5f} z={g['z']:+.2f} "
                  f"(n={g['n1']},{g['n2']})")
            print(f"  {nm}: PRIME-SPF7 {gs}")
            print(f"      PRIME-SPF5 z={z(g5)}  PRIME-COMP z={z(gc)}  "
                  f"PRIME-EVEN z={z(blk['prime_vs_even'])}  "
                  f"PRIME-PP z={z(blk['prime_vs_pp'])}  "
                  f"SPF7-EVEN z={z(blk['spf7_vs_even'])}")
            print(f"      rho(r,Dnar)={blk['rho_Dnar']:+.3f} "
                  f"rho(r,omega)={blk['rho_tau']:+.3f} "
                  f"null_se={blk['null_se']:.3f}")
        def zz(g):
            return 'n/a' if g is None else f"{g['z']:+.2f}"
        print(f"  npair PRIME-SPF7 z={zz(r['W357']['npair']['P3'])}  "
              f"npair PRIME-COMP z={zz(r['W357']['npair']['prime_vs_comp'])}  "
              f"chat PRIME-SPF7 z={zz(r['W357']['chat']['P1'])}  "
              f"chat PRIME-COMP z={zz(r['W357']['chat']['prime_vs_comp'])}")
        print(f"  P5 rho_p={r['W357']['P5']['rho_p']:.3f} "
              f"p={r['W357']['P5']['p']:.5f}")
        print(f"  P4 top8={r['W357']['P4']['top8']} allprime="
              f"{r['W357']['P4']['all_prime']} naive_p="
              f"{r['W357']['P4']['naive_p']:.3e} perm_p="
              f"{r['W357']['P4']['perm_p']:.5f}")
        print("  class means (median-detrend): " + "  ".join(
            f"{k}={v[0]:+.5f}({v[1]})" for k, v in b['class_means'].items()))
    json.dump(out, open(f'cls_{len(sys.argv)-1}.json', 'w'))
