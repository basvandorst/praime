"""Is the excess carried by d that are multiples of the narrow Farey denominators k?"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pl import xlevel
from main import DM, tm2

def test(Y, M=2000, dmax=400):
    d = xlevel(Y)
    u = d['u']; nx = d['narrow_x']; pos = np.arange(u.size)
    kk = d['kk']; np_ = d['narrow_pass']
    knar = np.unique(kk[np_])
    K0 = 1.1447 * Y ** (1 / 6)
    # per-x narrow k
    kx = kk[d['inv']]
    cd = np.zeros(dmax + 1); clo = np.zeros(dmax + 1)
    cd_same = np.zeros(dmax + 1); cd_kdiv = np.zeros(dmax + 1)
    for delta in range(1, dmax + 1):
        a = pos[:-delta]; b = pos[delta:]
        ok = nx[a] & nx[b]
        if not ok.any():
            continue
        t = np.mod(u[b][ok] - u[a][ok], 1.0)
        v = DM(t, M)
        cd[delta] = 2.0 * float(v.sum())
        tt = np.minimum(t, 1.0 - t)
        clo[delta] = float((tt < 1.0 / M).mean())
        ka = kx[a][ok]
        kdiv = (delta % ka) == 0
        cd_kdiv[delta] = 2.0 * float(v[kdiv].sum())
        cd_same[delta] = float(kdiv.mean())
    un = u[nx]; n = un.size
    tot = float(tm2(un, M)[1:].sum()) - M * n
    # correlation of clo with "delta divisible by many narrow k"
    nd = np.array([sum(1 for k in knar if delta % k == 0) for delta in range(dmax + 1)], float)
    msk = slice(1, dmax + 1)
    r = float(np.corrcoef(clo[msk], nd[msk])[0, 1])
    sel = nd[msk] > 0
    return dict(Y=int(Y), M=M, K0=K0, k_narrow_min=int(knar.min()), k_narrow_max=int(knar.max()),
                n_knarrow=int(len(knar)), tot=tot,
                frac_kdiv=float(cd_kdiv[msk].sum() / tot),
                frac_all=float(cd[msk].sum() / tot),
                corr_clo_numdiv=r,
                clo_div=float(clo[msk][sel].mean()), clo_nodiv=float(clo[msk][~sel].mean()),
                base=2.0 / M,
                mean_kdiv_share=float(cd_same[msk].mean()),
                top=[(int(k), round(float(cd[k] / tot), 4), int(nd[k]))
                     for k in np.argsort(-cd[:dmax + 1])[:8]])

if __name__ == '__main__':
    out = []
    for Y in (10**8, 10**9, 10**10):
        r = test(Y)
        print('Y=%.0e K0=%.1f  narrow k in [%d,%d] (%d values)' %
              (Y, r['K0'], r['k_narrow_min'], r['k_narrow_max'], r['n_knarrow']))
        print('   OD share from k|d pairs: %.4f   (those pairs are %.4f of all pairs)'
              % (r['frac_kdiv'], r['mean_kdiv_share']))
        print('   clo mean: d with some narrow k | d: %.5f   no narrow k | d: %.5f   base %.5f'
              % (r['clo_div'], r['clo_nodiv'], r['base']))
        print('   corr(clo, #narrow k dividing d) = %.3f ; top d:' % r['corr_clo_numdiv'], r['top'][:6])
        out.append(r)
    json.dump(out, open('kdiv.json', 'w'), indent=1)
