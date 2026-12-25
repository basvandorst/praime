# check: character formula with roots from fields of degree < m  ==  direct enumeration over F_{q^n}
import sys, numpy as np; from lib import *
tot = bad = 0
for q, m, ns in [(3,2,[2,3,4,5,6,7]), (5,2,[2,3,4,5]), (5,3,[3,4,5,6]), (5,4,[4,5]), (7,3,[3,4,5]), (7,4,[4])]:
    fam = family(q, m)
    mod = max(abs(abs(r)-q**.5) for d, rs in fam.values() for r in rs)
    for n in ns:
        F = Fn(fam, q, m, n); H = hist(q, n, m)
        tot += H.size; bad += int((np.abs(F-H) > 1e-6).sum())
    print("q=%d m=%d n=%s  max| |alpha|-sqrt q | = %.1e"%(q, m, ns, mod))
print("class counts checked", tot, "failures", bad)
