import sys, glob, re, math
from ana2 import load2, raw_indep, pair_law, chi2
from ana import QS
files = sorted(glob.glob(sys.argv[1]), key=lambda x: int(re.findall(r'_(\d+)\.txt', x)[0]))
for f in files:
    d = load2(f)
    if d['L'] < 20: continue
    L = d['L']
    s = 'L%d raw:' % L
    for key in [(3, 7), (5, 7), (7, 7), (31, 31), (73, 73), (127, 11), (7, 11), (11, 11), (13, 13)]:
        c, n = raw_indep(d, key)
        s += ' %s %.0f/%d' % (key, c, n)
    print(s)
    zg = []
    for i, (g, dg, pg, sg) in enumerate(d['G']):
        if dg < 2: continue
        pred = d['P'] * d['RZg'][i] / d['RZ']
        zg.append((pg - pred) / math.sqrt(pred))
    zq = []
    for j, (q, iq, sq) in enumerate(d['Q']):
        pred = d['I'] * d['RFq'][j] / d['RF']
        zq.append((iq - pred) / math.sqrt(pred))
    print('   cross g|f among primes: chi2 %.1f/%d max|z| %.2f ; q|N among irr: chi2 %.1f/%d max|z| %.2f' % (sum(z * z for z in zg), len(zg), max(abs(z) for z in zg), sum(z * z for z in zq), len(zq), max(abs(z) for z in zq)))
    T = d['TWIN']
    for c in (0, 1):
        t = T[c]
        pr = t['TDF'] * t['TI'] / t['TIF'] if t['TIF'] else 0
        print('   twin class %d (M mod 4 = %d): TP %d TD %d pred %.1f z %.2f   F2-pair rate TI/TIF %.4f' % (c, 1 + 2 * c, t['TP'], t['TD'], pr, (t['TD'] - pr) / math.sqrt(pr) if pr else 0, t['TI'] / t['TIF'] if t['TIF'] else 0))
    S, P, I, D = d['PAL']
    print('   pal S %d P %d I %d D %d  R_pal %.3f' % (S, P, I, D, D * S / (P * I) if P and I else 0))
