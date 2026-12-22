#!/usr/bin/env python3
"""Round 206, independent check. L(s, chi) from mpmath (Hurwitz zeta, 25 digits), not the numpy
Euler-Maclaurin code of r206.py. Checks: root number, functional equation, the DH identification, the
four literature zeros (K1), every first-exit zero of r206.json (re-solved by mpmath.findroot when
T_1 <= TFULL, residual and mirror check above), the bad extremum on the line under each exit, the
only-two-Euler-products statement, the Euler-factor contrast; then evaluates the registered rules from
the JSON alone.   Usage: r206_check.py [r206.json] [TFULL=1500]"""
import sys, os, json, math
import mpmath as mp
mp.mp.dps = 25
J = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study', 'r206.json')
TFULL = float(sys.argv[2]) if len(sys.argv) > 2 else 1500.0
ok_all = True
def say(name, ok, txt=''):
    global ok_all; ok_all &= bool(ok); print(('PASS ' if ok else 'FAIL ') + name + ('  ' + txt if txt else ''))

chi = {1: 1, 2: 1j, 3: -1j, 4: -1}
def L(s, bar=False):
    return sum((mp.conj(v) if bar else v)*mp.zeta(s, mp.mpf(a)/5) for a, v in chi.items())/mp.mpf(5)**s
kap = (mp.sqrt(10 - 2*mp.sqrt(5)) - 2)/(mp.sqrt(5) - 1)
om = mp.exp(1j*mp.atan(kap))
tau = sum(v*mp.exp(2j*mp.pi*a/5) for a, v in chi.items())
W = tau/(1j*mp.sqrt(5))
say('root number W = omega^2, |W| = 1', abs(W - om**2) < 1e-20 and abs(abs(W) - 1) < 1e-20, 'arg omega = arctan kappa = %s' % mp.nstr(mp.atan(kap), 12))
def Lam(s, bar=False): return (5/mp.pi)**((s + 1)/2)*mp.gamma((s + 1)/2)*L(s, bar)
s0 = mp.mpc('0.3', '7.1')
say('Lambda(s, chi) = W Lambda(1-s, chi-bar)', abs(Lam(s0) - W*Lam(1 - s0, True)) < 1e-18*abs(Lam(s0)))
def F(s, th, flip=False):
    c, sn = mp.cos(th), mp.sin(th)
    return (c*om*L(s, True) + sn*L(s)/om) if flip else (c*L(s)/om + sn*om*L(s, True))
def LamT(s, th): return (5/mp.pi)**((s + 1)/2)*mp.gamma((s + 1)/2)*F(s, th)
th0 = mp.mpf('0.37')
say('Lambda_theta(s) = conj Lambda_theta(1 - conj s)', abs(LamT(s0, th0) - mp.conj(LamT(1 - mp.conj(s0), th0))) < 1e-18*abs(LamT(s0, th0)))
say('Lambda_theta real on the line', abs(mp.im(LamT(mp.mpc(0.5, 23.3), th0))) < 1e-18*abs(LamT(mp.mpc(0.5, 23.3), th0)))
dh = lambda s: (1 - 1j*kap)/2*L(s) + (1 + 1j*kap)/2*L(s, True)
r = F(s0, mp.pi/4)/dh(s0)
say('theta = pi/4 is DH up to a constant', abs(r - F(mp.mpc(2, 5), mp.pi/4)/dh(mp.mpc(2, 5))) < 1e-18, 'constant %s' % mp.nstr(r, 8))
# only theta = 0, pi/2 (mod pi/2) have multiplicative coefficients: a(6) = a(1), a(3) = -a(2), and
# a(2) a(3) - a(6) a(1) = (c/w - s w)^2 - (c/w + s w)^2 = -4 c s = -2 sin(2 theta)
def coef(n, th): return mp.cos(th)*chi.get(n % 5, 0)/om + mp.sin(th)*om*mp.conj(chi.get(n % 5, 0))
d = coef(2, th0)*coef(3, th0) - coef(6, th0)*coef(1, th0)
say('a(2)a(3) - a(6)a(1) = -2 sin(2 theta): an Euler product only at theta = 0, pi/2', abs(d + 2*mp.sin(2*th0)) < 1e-18)
# Euler-factor contrast: zeta(s) (1 - 2^-s)/(1 - (1+eps) 2^-s): zeros of zeta stay, pole at log2(1+eps) + 2 pi i k/ln 2
eps = mp.mpf('0.1'); rho1 = mp.zetazero(1)
G = lambda s: mp.zeta(s)*(1 - 2**(-s))/(1 - (1 + eps)*2**(-s))
pole = mp.log(1 + eps, 2) + 2j*mp.pi*3/mp.log(2)
say('Euler factor changed at 2: zero of zeta stays, pole on Re s = log2(1+eps)', abs(G(rho1)) < 1e-18 and abs(1/G(pole + mp.mpf(10)**-15)) < 1e-10,
    'Re pole = %s' % mp.nstr(pole.real, 8))

R = json.load(open(J))
T = R['T_max']
lit = [(0.808517, 85.699348), (0.650830, 114.163343), (0.574356, 166.479306), (0.724258, 176.702461)]
k1 = []
for b, g in lit:
    z = mp.findroot(lambda s: dh(s), mp.mpc(b, g)); k1.append(z)
okk = all(abs(z - mp.mpc(b, g)) < 2e-6 for z, (b, g) in zip(k1, lit)) and len(R['K1']) == 4 and \
      all(abs(mp.mpc(*w) - z) < 1e-8 for w, z in zip(R['K1'], k1))
say('K1: DH off-line zeros below 180 = the four literature values (and the box search found only these)', okk,
    ', '.join(mp.nstr(z, 12) for z in k1))

# exits
nfull = nres = 0; worst = 0; bad = []
for row in R['rows']:
    if row['T1'] is None: continue
    sg = +1 if row['rep'] in 'AC' else -1
    flip = row['rep'] in 'CD'
    th = sg*mp.mpf(row['theta'])
    z0 = mp.mpc(row['beta1'], row['T1'])
    if row['T1'] <= TFULL:
        try:
            z = mp.findroot(lambda s: F(s, th, flip), z0, tol=1e-18)
        except Exception as e:
            bad.append((row['k'], row['rep'], 'findroot')); continue
        nfull += 1
        if abs(z - z0) > 1e-7 or z.real <= 0.5 + 1e-8: bad.append((row['k'], row['rep'], mp.nstr(z, 12)))
        worst = max(worst, abs(z - z0))
        # mirror zero 1 - conj z
        if abs(F(1 - mp.conj(z), th, flip)) > 1e-12: bad.append((row['k'], row['rep'], 'mirror'))
    else:
        f0 = abs(F(z0, th, flip)); f1 = abs(F(z0 + mp.mpf('1e-3'), th, flip))
        nres += 1
        if not f0 < 1e-6*f1: bad.append((row['k'], row['rep'], 'residual %s' % mp.nstr(f0/f1, 3)))
say('first-exit zeros: %d re-solved by mpmath (max shift %s), %d by residual (|F(z)| < 1e-6 |F(z + 1e-3)|)' % (nfull, mp.nstr(worst, 3), nres), not bad, str(bad[:5]))

# rules from the JSON alone
import statistics
ths = R['thetas']; reps = 'ABCD'
tab = {}
for row in R['rows']: tab[(row['k'], row['rep'])] = row
Nref = (R['ref1']['line_zeros'] + R['ref2']['line_zeros'])/2
print('\nreference: line zeros %d (chi) %d (chi-bar), vartheta(T)/pi = %.2f, bad extrema %d %d' % (
    R['ref1']['line_zeros'], R['ref2']['line_zeros'], R['ref1']['vartheta_over_pi'], R['ref1']['bad_extrema'], R['ref2']['bad_extrema']))
say('reference counts = vartheta/pi within 2 and no bad extremum (all zeros of L(chi) on the line up to T_max)',
    abs(R['ref1']['line_zeros'] - R['ref1']['vartheta_over_pi']) < 2.5 and abs(R['ref2']['line_zeros'] - R['ref1']['vartheta_over_pi']) < 2.5
    and R['ref1']['bad_extrema'] == 0 and R['ref2']['bad_extrema'] == 0)
print('\n k   theta     eps      N_off A  B  C  D   sum    B-count sum  c_hat   T1: A B C D        N(T1,min)  4 c N eps^1.5 (c=1.6)')
def fit(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    sxx = sum((x - mx)**2 for x in xs); b = sum((x - mx)*(y - my) for x, y in zip(xs, ys))/sxx
    res = [y - my - b*(x - mx) for x, y in zip(xs, ys)]
    se = math.sqrt(sum(e*e for e in res)/max(n - 2, 1)/sxx)
    return b, se, my - b*mx
X1, Y1, X3, Y3, chats, r3med, r4fail, r4n, r5 = [], [], [], [], [], [], 0, 0, []
r6bad = 0
for k, th in enumerate(ths):
    e = math.tan(th)
    no = [tab[(k, r)]['N_off'] for r in reps]; bc = [tab[(k, r)]['B'] for r in reps]
    t1 = [tab[(k, r)]['T1'] for r in reps]
    S = sum(no); ch = S/(4*Nref*e**1.5)
    un = [(tab[(k, r)]['T1'], tab[(k, r)]['N_at_T1']) for r in reps if tab[(k, r)]['T1'] is not None]
    nmin = min(un)[1] if un else None
    print('%2d  %.5f  %.5f  %5.1f %5.1f %5.1f %5.1f  %6.1f  %6d   %6.2f   %s   %s  %s' % (
        k, th, e, *no, S, sum(bc), ch, ' '.join('%7.1f' % x if x else '   >T ' for x in t1),
        nmin if nmin is not None else '-', ('%.2f' % (4*1.6*nmin*e**1.5)) if nmin else '-'))
    if e <= 0.1 and S >= 10: X1.append(math.log(e)); Y1.append(math.log(S))
    if e <= 0.03 and S >= 10: chats.append(ch)
    if e <= 0.1 and nmin: X3.append(math.log(e)); Y3.append(math.log(nmin)); r3med.append(4*1.6*nmin*e**1.5)
    if min(no) >= 10:
        r4n += 1; mu = S/4
        if any(abs(x - mu) > 3*math.sqrt(mu) for x in no): r4fail += 1
    if e <= 0.03 and S >= 40:
        lo = sum(tab[(k, r)]['N_off_half'] for r in reps)
        nlo = float((mp.mpf(T)/4*mp.log(5/mp.pi) + mp.im(mp.loggamma(mp.mpc(0.75, T/4))))/mp.pi)   # vartheta(T/2)/pi
        r5.append((S - lo)/(Nref - nlo) > lo/nlo)                                          # fractions, not counts
    if e <= 0.1:
        for r in reps:
            if abs(tab[(k, r)]['B'] - tab[(k, r)]['N_off']) > 0.1*tab[(k, r)]['N_off'] + 3: r6bad += 1
print()
if len(X1) >= 3:
    b, se, a = fit(X1, Y1); say('R1 slope of ln N_off vs ln eps in [1.3, 1.7]', 1.3 <= b <= 1.7, 'slope %.3f +- %.3f (%d points)' % (b, se, len(X1)))
else: say('R1', False, 'too few points')
say('R2 c_hat in [0.5, 5] at eps <= 0.03', chats and all(0.5 <= c <= 5 for c in chats), 'c_hat: ' + ' '.join('%.2f' % c for c in chats))
if len(X3) >= 3:
    b, se, a = fit(X3, Y3); med = statistics.median(r3med)
    say('R3 slope of ln N(T1,min) vs ln eps in [-1.9, -1.1]', -1.9 <= b <= -1.1, 'slope %.3f +- %.3f (%d points)' % (b, se, len(X3)))
    say('R3 median of 4 c N(T1,min) eps^1.5 within a factor 4 of ln 2', math.log(2)/4 <= med <= 4*math.log(2), 'median %.3f' % med)
say('R4 symmetry: at most one failing eps', r4fail <= 1, '%d of %d fail' % (r4fail, r4n))
say('R5 upper half richer in more than half of the cases', r5 and sum(r5) > len(r5)/2, '%d of %d' % (sum(r5), len(r5)))
say('R6 bad-extremum count = deficit count', r6bad == 0, '%d replica rows out of tolerance' % r6bad)
# controls
for nm in ('C1', 'C2'):
    print('\n' + nm + '   eps     N_off(+)  N_off(-)   B(+)  B(-)')
    X, Y, cc = [], [], []
    for k, th in enumerate(ths):
        rr = [c for c in R['controls'] if c['ctl'] == nm and c['k'] == k]
        p = [c for c in rr if c['sign'] == 1][0]; q = [c for c in rr if c['sign'] == -1][0]
        e = math.tan(th); S = p['N_off'] + q['N_off']
        print('    %.5f  %7.1f  %7.1f  %5d %5d' % (e, p['N_off'], q['N_off'], p['B'], q['B']))
        if nm == 'C1':
            if e <= 0.1 and S >= 10: X.append(math.log(e)); Y.append(math.log(S))
            if e <= 0.03 and S >= 10: cc.append(S/(2*p['N_ref']*e**1.5))
    if nm == 'C1':
        if len(X) >= 3:
            b, se, a = fit(X, Y); say('C1 slope in [1.3, 1.7]', 1.3 <= b <= 1.7, 'slope %.3f +- %.3f (%d points)' % (b, se, len(X)))
        fam = statistics.median(chats) if chats else float('nan'); cm = statistics.median(cc) if cc else float('nan')
        say('C1 c_hat within a factor 2 of the family', cc and chats and 0.5 <= cm/fam <= 2, 'control %.2f, family %.2f' % (cm, fam))
    else:
        mx = max(c['B'] for c in R['controls'] if c['ctl'] == 'C2'); mo = max(abs(c['N_off']) for c in R['controls'] if c['ctl'] == 'C2')
        say('C2 no bad extremum, |N_off| <= 1', mx == 0 and mo <= 1, 'max B %d, max |N_off| %.1f' % (mx, mo))
print('\nALL PASS' if ok_all else '\nSOME FAIL')
