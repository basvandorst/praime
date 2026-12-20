import sys, math, glob, re
from ana import load, QS

def load2(path):
    d = load(path)
    d['RPAIR'] = {}
    for line in open(path):
        a = line.split()
        if a[0] == 'RZ':
            d['RZ'] = float(a[1]); d['RZg'] = [float(x) for x in a[2:]]
        elif a[0] == 'RF':
            d['RF'] = int(a[1]); d['RFq'] = [int(x) for x in a[2:]]
        elif a[0] == 'RPAIR':
            d['RPAIR'].setdefault((int(a[1]), int(a[2])), {})[(int(a[3]), int(a[4]))] = [float(x) for x in a[5:8]]
    return d

def weight_law(d, I_W=None, S_W=None):
    out = []
    for w, (sw, pw, iw, dw) in sorted(d['W'].items()):
        if I_W is not None:
            iw = I_W.get(w, 0)
        if dw < 1 or iw == 0:
            continue
        SZ = d['HW'][(w, 4)][0]
        SB = d['HW'][(w, 4)][8]
        SF = d['HFW'][w][8]
        pred = pw * iw * SB / (SZ * SF)
        out.append((w, dw, pred))
    return out

def pair_law(d, key, col):
    c_Z = d['P'] / d['RZ']; c_F = d['I'] / d['RF']
    res = []
    for cell, v in d['PAIR'][key].items():
        rr = d['RPAIR'][key].get(cell, [0, 0, 0])
        if col == 'D': meas, pred = v[3], c_Z * c_F * rr[2]
        if col == 'P': meas, pred = v[1], c_Z * rr[0]
        if col == 'I': meas, pred = v[2], c_F * rr[1]
        if pred > 0 or meas > 0:
            res.append((cell, meas, pred))
    return res

def chi2(res, minpred=20):
    c, n = 0.0, 0
    for _, m, p in res:
        if p >= minpred:
            c += (m - p) ** 2 / p; n += 1
    return c, n

def raw_indep(d, key, col=3):
    t = d['PAIR'][key]
    tot = sum(v[col] for v in t.values())
    rs, ss = {}, {}
    for (r, s), v in t.items():
        rs[r] = rs.get(r, 0) + v[col]; ss[s] = ss.get(s, 0) + v[col]
    c, n = 0.0, 0
    for (r, s), v in t.items():
        e = rs[r] * ss[s] / tot
        if e >= 20:
            c += (v[col] - e) ** 2 / e; n += 1
    nr = sum(1 for x in rs.values() if x > 0); ns = sum(1 for x in ss.values() if x > 0)
    return c, (nr - 1) * (ns - 1)

if __name__ == '__main__':
    for f in sorted(glob.glob(sys.argv[1]), key=lambda x: int(re.findall(r'_(\d+)\.txt', x)[0])):
        d = load2(f)
        if d['L'] < 17: continue
        wl = weight_law(d)
        cw = sum((m - p) ** 2 / p for _, m, p in wl if p >= 20); nw = sum(1 for _, m, p in wl if p >= 20)
        print('L', d['L'], 'weight chi2 %.1f/%d' % (cw, nw))
        for key in sorted(d['PAIR']):
            if key not in d['RPAIR']: continue
            cd = chi2(pair_law(d, key, 'D')); cp = chi2(pair_law(d, key, 'P')); ci = chi2(pair_law(d, key, 'I'))
            raw = raw_indep(d, key)
            print('  pair', key, 'D %.1f/%d P %.1f/%d I %.1f/%d  rawD %.1f/%d' % (cd + cp + ci + raw))
