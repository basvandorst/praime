import sys, math
from ana2 import load2, pair_law
from ana import moebius_I
from evaluate import full_chi2
tot = 0; ok = 0; worst = []
for f in sys.argv[1:]:
    d = load2(f)
    if d['MODE'] == 1:
        d['I'] = moebius_I(d['L'] - 1)
    for key in sorted(d['PAIR']):
        c, n = full_chi2(pair_law(d, key, 'D'))
        if n == 0: continue
        p = c <= n + 4 * math.sqrt(2 * n)
        tot += 1; ok += p
        worst.append(((c - n) / math.sqrt(2 * n), d['L'], key, c, n))
        if not p: print('FAIL', d['L'], key, c, n)
worst.sort(reverse=True)
print('A5D (corrected c_F) pass %d/%d; largest (chi2-n)/sqrt(2n):' % (ok, tot), ['%.2f L%d %s %.0f/%d' % w for w in worst[:3]])
