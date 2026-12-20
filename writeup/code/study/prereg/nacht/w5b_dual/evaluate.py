import sys, math, glob, re
from ana import load, rloc, rmeas, moebius_I
from ana2 import load2, weight_law, pair_law, chi2, raw_indep

RPAIR = {29: 2.022480, 30: 2.063933, 31: 2.007174, 32: 2.041675, 33: 2.017110, 34: 2.027104}
SHARED = [(7, 7), (31, 31), (73, 73), (127, 11), (127, 13)]
NONSHARED = [(3, 7), (7, 11), (7, 13), (11, 11), (13, 13), (19, 19), (37, 37), (41, 41), (47, 47), (59, 59), (61, 61), (67, 67), (97, 97), (103, 103), (109, 109)]

def full_chi2(res):
    c, n = 0.0, 0
    for _, m, p in res:
        if p >= 20:
            c += (m - p) ** 2 / p; n += 1
    return c, n

def evaluate(files):
    data = {}
    for f in files:
        d = load2(f)
        data[d['L']] = d
    Ls = sorted(data)
    out = []
    R = {}
    zs = []
    for L in Ls:
        d = data[L]
        I = d['I'] if d['MODE'] in (0, 3) else moebius_I(L - 1)
        d['Ieff'] = I
        rm = rmeas(d, I); sig = rm / math.sqrt(d['D']); rl = rloc(d, 29, 7)
        R[L] = (rm, sig)
        z = (rm - rl) / sig; zs.append(z)
        d['delta'] = rm / rl - 1
        out.append(('A1', L, abs(rm - rl) <= 3 * sig + 0.002, 'R_meas %.5f R_loc %.5f sigma %.5f z %+.2f tol %.5f D %d' % (rm, rl, sig, z, 3 * sig + 0.002, d['D'])))
        if L in RPAIR:
            tol = 3 * sig + 0.003
            out.append(('A2', L, abs(rm - RPAIR[L]) <= tol, 'R_meas %.5f R_pair %.6f diff %+.5f tol %.5f' % (rm, RPAIR[L], rm - RPAIR[L], tol)))
    SD = sum(data[L]['D'] for L in Ls)
    md = sum(data[L]['D'] * data[L]['delta'] for L in Ls) / SD
    out.append(('A1agg', 0, abs(md) <= 3 / math.sqrt(SD) + 0.001, 'D-weighted mean of R_meas/R_loc - 1 = %+.5f, tol %.5f' % (md, 3 / math.sqrt(SD) + 0.001)))
    for a, b in [(30, 29), (30, 31), (32, 31), (32, 33), (34, 33), (33, 31)]:
        if a in R and b in R:
            out.append(('A3', '%d>%d' % (a, b), R[a][0] > R[b][0], '%.5f vs %.5f' % (R[a][0], R[b][0])))
    for L in Ls:
        out.append(('A3', 'R%d>2' % L, R[L][0] > 2, '%.5f' % R[L][0]))
    for L in Ls:
        d = data[L]
        if d['MODE'] in (0, 3):
            wl = weight_law(d)
            c, n = full_chi2(wl)
            out.append(('A4', L, c <= n + 3 * math.sqrt(2 * n), 'weight chi2 %.1f / %d cells' % (c, n)))
    for L in Ls:
        d = data[L]
        for key in sorted(d['PAIR']):
            if key not in d['RPAIR']:
                continue
            for col in (('D', 'P', 'I') if d['MODE'] in (0, 3) else ('D', 'P')):
                c, n = full_chi2(pair_law(d, key, col))
                if n == 0:
                    continue
                out.append(('A5' + col, '%d %s' % (L, key), c <= n + 4 * math.sqrt(2 * n), 'chi2 %.1f / %d' % (c, n)))
    for L in Ls:
        d = data[L]
        for key in SHARED:
            c, n = raw_indep(d, key)
            out.append(('A6s', '%d %s' % (L, key), c > n + 10 * math.sqrt(2 * n), 'raw chi2 %.1f / %d' % (c, n)))
        for key in NONSHARED:
            c, n = raw_indep(d, key)
            out.append(('X6n', '%d %s' % (L, key), True, 'raw chi2 %.1f / %d (exploratory, not registered)' % (c, n)))
    for L in Ls:
        d = data[L]
        zg = []
        for i, (g, dg, pg, sg) in enumerate(d['G']):
            if dg < 2: continue
            pred = d['P'] * d['RZg'][i] / d['RZ']
            zg.append((pg - pred) / math.sqrt(pred))
        c = sum(z * z for z in zg); n = len(zg)
        out.append(('A7g', L, c <= n + 4 * math.sqrt(2 * n) and max(map(abs, zg)) <= 4, 'chi2 %.1f/%d max|z| %.2f' % (c, n, max(map(abs, zg)))))
        if d['MODE'] in (0, 3):
            zq = []
            for j, (q, iq, sq) in enumerate(d['Q']):
                pred = d['Ieff'] * d['RFq'][j] / d['RF']
                zq.append((iq - pred) / math.sqrt(pred))
            c = sum(z * z for z in zq); n = len(zq)
            out.append(('A7q', L, c <= n + 4 * math.sqrt(2 * n) and max(map(abs, zq)) <= 4, 'chi2 %.1f/%d max|z| %.2f' % (c, n, max(map(abs, zq)))))
    for L in Ls:
        d = data[L]
        T = d['TWIN']
        out.append(('A8i', L, T[0]['TD'] == 0 and T[0]['TP'] > 0, 'TD(M=1 mod 4) %d, twin primes in class %d' % (T[0]['TD'], T[0]['TP'])))
        if d['MODE'] in (0, 3):
            t = T[1]
            pred = t['TDF'] * t['TI'] / t['TIF']
            z = (t['TD'] - pred) / math.sqrt(pred)
            out.append(('A8ii', L, abs(z) <= 3, 'TD %d pred %.1f z %+.2f' % (t['TD'], pred, z)))
    for L in Ls:
        if L % 2 == 0:
            out.append(('A9', L, data[L]['PAL'][3] == 0, 'dual palindromes %d (palindromic primes %d)' % (data[L]['PAL'][3], data[L]['PAL'][1])))
    return out

if __name__ == '__main__':
    files = []
    for a in sys.argv[1:]:
        files += glob.glob(a)
    res = evaluate(files)
    fails = [r for r in res if not r[2]]
    groups = {}
    for r in res:
        g = groups.setdefault(r[0], [0, 0]); g[0] += 1; g[1] += r[2]
    for r in res:
        if r[0] in ('A5D', 'A5P', 'A5I', 'A6s', 'A6n') and r[2]:
            continue
        print(r[0], r[1], 'PASS' if r[2] else 'FAIL', r[3])
    print('SUMMARY', ' '.join('%s %d/%d' % (k, v[1], v[0]) for k, v in sorted(groups.items())))
