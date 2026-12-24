import sys, json, sympy as sp
sys.path.insert(0, '.')
import m2_check as M
E6 = json.load(open(M.D + 'sextic_local_E.json'))
for q in [7, 11, 13, 17, 19, 23]:
    a11 = M.A11(q)
    bad = []
    for ab in M.polys:
        if ab == (0, 0): continue
        edata = sp.Rational(int(E6['%d,%d' % ab][str(q)]) + int(M.E5['%d,%d' % ab][str(q)]), q * (q * q - 1))
        pred = M.petersen(*ab, q, 0) - a11[ab]
        if edata != pred: bad.append((ab, edata - pred))
    print('q =', q, 'failures (ab, data - pred with S[0,10] = 0):', bad, ' S18 =', M.S(18, q), ' q^8+q^9 =', q**8 + q**9, flush=True)
