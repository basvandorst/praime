"""verdict.py tag : registered clauses of PREDICTION.txt for one fresh cell (real_<tag>.json vs fake_<tag>.json, theory)."""
import sys, json, math
tag = sys.argv[1]
R = json.load(open('real_%s.json' % tag)); Fk = json.load(open('fake_%s.json' % tag))
a = R['cell'][0]
ok = tot = 0
def clause(name, cond, txt):
    global ok, tot
    tot += 1; ok += bool(cond)
    print('%-4s %-28s %s' % ('PASS' if cond else 'FAIL', name, txt))
hp, hs = Fk['H_g_pred']
band = max(3 * hs, 0.03)
clause('C1 H(g)', abs(R['H_g_plugin'] - hp) <= band, 'meas %.4f pred %.4f band %.3f' % (R['H_g_plugin'], hp, band))
sq = max(int(z) for z in R['curve'])
for z, c in R['curve'].items():
    if int(z) == sq:
        print('     endpoint z=%s (proved): L = %.6f' % (z, c['L_meas'])); continue
    clause('C2 curve z=%s' % z, abs(c['L_meas'] - c['R_pred']) <= 0.03,
           'L_meas %.4f R_pred %.4f diff %+.4f  explained H-L = %.4f' % (c['L_meas'], c['R_pred'], c['L_meas'] - c['R_pred'], R['H_g_plugin'] - c['L_meas']))
def ex(z, n):
    g, nm, ns = R['gain'][str(z)][n]
    fm, fs = Fk['gain_pred'][str(z)][n]
    return g - nm, ns, fm, fs
for n in ('gprev_mod30', 'Kprev_4', 'gprev_min20'):
    e, ns, fm, fs = ex(2, n)
    b = 3 * math.hypot(ns, fs) + 0.05 * abs(fm)
    clause('C3 z=2 ' + n, abs(e - fm) <= b, 'excess %+.5f pred %+.5f band %.5f' % (e, fm, b))
for n in ('gprev_mod30', 'gprev_min20'):
    e, ns, fm, fs = ex(3, n)
    b = 3 * math.hypot(ns, fs)
    clause('C4 z=3 ' + n, abs(e - fm) <= b, 'excess %+.5f pred %+.5f band %.5f' % (e, fm, b))
    if a > 1e9:
        clause('C4 z=3 >0 ' + n, e > 3 * ns, 'excess %+.5f null sd %.5f' % (e, ns))
feats = ['gprev_mod30', 'gprev_size4', 'Kprev_4', 'gprev_min20', 'legsum_4', 'leg_sum20', 'zeroD_4', 'zeroD_8']
if a < 1e9:
    feats.append('zero50_quad')
for z in (7, 31):
    for n in feats:
        e, ns, fm, fs = ex(z, n)
        b = 3 * math.hypot(ns, fs)
        clause('C5 z=%d %s' % (z, n), abs(e - fm) <= b, 'excess %+.5f pred %+.5f null sd %.5f band %.5f pull %+.1f' % (e, fm, ns, b, e / ns if ns else 0))
print('TOTAL %d/%d' % (ok, tot))
