"""Round 197 (preregister/round197.txt): the echo law per Dirichlet character and the cross-window covariance of the
class deviations of primes and twins in the windows [k 1e9, (k+1) 1e9), k = 1..51.

usage: r197.py predict            theory numbers for the pre-registration (closed forms of J_chi, kink coefficients)
       r197.py zeros              zeros of L(s, chi) to height H by PARI (cached in SCR), check J_chi closed form vs zeros
       r197.py sieve              one pass of the segmented sieve to 5.2e10 -> SCR/r197_counts.json (and a copy in OUT)
       r197.py analyse            all statistics from the saved counts -> OUT/r197.json
Everything in SCR is scratch; the analysis needs only r197_counts.json and r197_zeros.json (copied to OUT)."""
import os, sys, json, math, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
SCR = '/home/bas/.claude/jobs/984f6317/tmp/r197'
X = 10 ** 9                      # window length and grid: x_k = k X
KMAX = 52                        # windows W_k = [k X, (k+1) X) for k = 0..51, grid points x_k, k = 0..52
QMOD = 420                       # prime bookkeeping modulus (lcm of 4 and 210)
QTW = 2310                       # twin bookkeeping modulus
HZ = 1000                        # zero height
mp.mp.dps = 30

# ------------------------------------------------------------------ characters
def characters(q):
    """All non-principal characters mod q as (label, parity kappa, chi(n) table of length q as complex), q in 3,4,5,7
    (cyclic groups: generator g, chi_j(g^t) = exp(2 pi i j t / phi(q)))."""
    gen = {3: 2, 4: 3, 5: 2, 7: 3}[q]
    phi = {3: 2, 4: 2, 5: 4, 7: 6}[q]
    out = []
    for j in range(1, phi):
        tab = np.zeros(q, dtype=complex)
        g = 1
        for t in range(phi):
            tab[g % q] = np.exp(2j * np.pi * j * t / phi)
            g = g * gen % q
        kappa = 0 if abs(tab[q - 1] - 1) < 1e-12 else 1
        out.append(('q%d_j%d' % (q, j), kappa, tab))
    return out

def chars_all():
    return [(q,) + c for q in (3, 4, 5, 7) for c in characters(q)]

def is_real(tab):
    return np.all(np.abs(tab.imag) < 1e-12)

# ------------------------------------------------------------------ L-function constants (mpmath, Hurwitz zeta)
def lconst(q, tab):
    """L'/L(1, chi); b(chi) = L'/L(0, chi) (odd) or B0 = lim L'/L(s) - 1/s at 0 (even)."""
    chi = lambda r: mp.mpc(tab[r % q].real, tab[r % q].imag)
    g0 = {r: mp.stieltjes(0, mp.mpf(r) / q) for r in range(1, q) if abs(tab[r % q]) > 0}
    g1 = {r: mp.stieltjes(1, mp.mpf(r) / q) for r in g0}
    S0 = sum(chi(r) * g0[r] for r in g0); S1 = sum(chi(r) * g1[r] for r in g0)
    L1 = S0 / q; dL1 = -mp.log(q) * S0 / q - S1 / q
    LpL1 = dL1 / L1
    odd = abs(tab[q - 1] + 1) < 1e-12
    if odd:
        L0 = sum(chi(r) * (mp.mpf(1) / 2 - mp.mpf(r) / q) for r in g0)
        dL0 = -mp.log(q) * L0 + sum(chi(r) * mp.loggamma(mp.mpf(r) / q) for r in g0)
        b = dL0 / L0
    else:
        dL0 = sum(chi(r) * mp.loggamma(mp.mpf(r) / q) for r in g0)
        d2L0 = -2 * mp.log(q) * dL0 + sum(chi(r) * mp.zeta(0, mp.mpf(r) / q, 2) for r in g0)
        b = d2L0 / (2 * dL0)
    return complex(LpL1), complex(b), (1 if odd else 0)

def T_even(a):   # sum_{k>=1} a^{-2k}/(2k(2k+1)), T(1) = 1 - ln 2
    a = mp.mpf(a)
    if a == 1: return 1 - mp.log(2)
    return 1 - mp.log(1 - a ** -2) / 2 - a * mp.atanh(1 / a)
def T_odd(a):    # sum_{k>=1} a^{1-2k}/((2k-1) 2k), T_o(1) = ln 2
    a = mp.mpf(a)
    if a == 1: return mp.log(2)
    return mp.atanh(1 / a) + a / 2 * mp.log(1 - a ** -2)

def lambda_table(n):
    lam = np.zeros(n + 1)
    for p in range(2, n + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            pk = p
            while pk <= n:
                lam[pk] = math.log(p); pk *= p
    return lam
LAM = lambda_table(64)

def J_closed(a, q, tab, LpL1, b, kappa):
    """J_chi(a) = sum_rho a^rho/(rho(1-rho)) by the closed form (echo_law.md, (1.2)), a >= 1."""
    a = float(a)
    head = sum(tab[n % q] * LAM[n] * (1 / n - 1 / a) for n in range(2, int(a) + 1) if LAM[n] > 0)
    if kappa == 1:
        return a * (LpL1 + head) - b + complex(T_odd(a))
    return a * (LpL1 + head) - math.log(a) - 1 - b + complex(T_even(a))

def J_zeta(a):
    a = float(a)
    head = sum(LAM[n] * (1 / n - 1 / a) for n in range(2, int(a) + 1) if LAM[n] > 0)
    return a * (1 + float(mp.euler) + head - math.log(a)) - math.log(2 * math.pi) + float(T_even(a))   # int_1^a E dt/t^2 = head - ln a

def Jfun(name, cst):
    if name == 'zeta':
        return lambda a: complex(J_zeta(a))
    q, tab, LpL1, b, kappa = cst
    return lambda a: J_closed(a, q, tab, LpL1, b, kappa)

def c_inc(J, a, d):
    """Predicted log-mean of Re[dE(aW) conj dE(W)]/x for W = [x, (1+d)x): second difference of J at a."""
    return ((2 + d) * J(a) - J(a * (1 + d)) - (1 + d) * J(a / (1 + d))).real

def v_inc(J, d):
    """Predicted log-mean of |E((1+d)x) - E(x)|^2/x."""
    return ((2 + d) * J(1) - 2 * J(1 + d)).real

def all_consts():
    out = {'zeta': None}
    for q, lab, kappa, tab in chars_all():
        LpL1, b, kap = lconst(q, tab)
        assert kap == kappa
        out[lab] = (q, tab, LpL1, b, kappa)
    return out

# ------------------------------------------------------------------ predict
def predict():
    cst = all_consts()
    rows = {}
    for name, c in cst.items():
        J = Jfun(name, c)
        r = {'C': J(1).real, 'J2': J(2), 'J3': J(3), 'r2': (J(2) / (math.sqrt(2) * J(1))).real,
             'r3': (J(3) / (math.sqrt(3) * J(1))).real}
        if c is not None:
            q, tab, LpL1, b, kappa = c
            r.update({'q': q, 'kappa': kappa, 'LpL1': LpL1, 'b': b, 'chi2': tab[2 % q], 'chi3': tab[3 % q]})
        for a in (2, 3):
            # log-mean over k = 1..K of the increment covariance in units of X (x_k c = X c/d)
            K = KMAX // a - 1
            ws = np.array([1 / k for k in range(1, K + 1)])
            cs = np.array([c_inc(J, a, 1 / k) * k for k in range(1, K + 1)])          # x_k c / X = k c
            vs = np.array([v_inc(J, 1 / k) * k for k in range(1, K + 1)])
            vs2 = np.array([a * v_inc(J, 1 / k) * k for k in range(1, K + 1)])
            r['Cinc%d_overX' % a] = float((ws * cs).sum() / ws.sum())
            r['kink%d' % a] = float(-(tab[a % q].real if c is not None else 1.0) * LAM[a])
            r['rinc%d' % a] = float((ws * cs).sum() / math.sqrt((ws * vs).sum() * (ws * vs2).sum()))
            r['Cinc%d_k10' % a] = c_inc(J, a, 0.1) * 10
        rows[name] = r
    for name, r in rows.items():
        print('%-7s C=%.6f J(2)=%s r2=%+.4f J(3)=%s r3=%+.4f | inc a=2: mean x c/X=%+.4f (kink %+.4f) r=%+.4f | a=3: %+.4f (kink %+.4f) r=%+.4f'
              % (name, r['C'], fmtc(r['J2']), r['r2'], fmtc(r['J3']), r['r3'], r['Cinc2_overX'], r['kink2'], r['rinc2'],
                 r['Cinc3_overX'], r['kink3'], r['rinc3']))
        if 'LpL1' in r:
            print('        q=%d kappa=%d L\'/L(1)=%s b=%s chi(2)=%s chi(3)=%s' % (r['q'], r['kappa'], fmtc(r['LpL1']), fmtc(r['b']),
                                                                                  fmtc(r['chi2']), fmtc(r['chi3'])))
    return rows

def fmtc(z):
    z = complex(z)
    return '%.6f' % z.real if abs(z.imag) < 1e-12 else '%.6f%+.6fi' % (z.real, z.imag)

# ------------------------------------------------------------------ zeros
def zeros(H=HZ, only=None):
    import cypari2
    pari = cypari2.Pari(); pari.allocatemem(400 * 10 ** 6); pari.set_real_precision(30)
    fn = os.path.join(SCR, 'r197_zeros.json')
    Z = json.load(open(fn)) if os.path.exists(fn) else {}
    gens = {3: 2, 4: 3, 5: 2, 7: 3}
    for q, lab, kappa, tab in chars_all():
        if (lab in Z and Z[lab]['H'] >= H) or (only and lab not in only):
            continue
        Z.pop(lab, None)
        G = pari.znstar(q, 1)
        # PARI's character [j] sends the group generator to exp(2 pi i j / phi); match our table by chareval
        phi = int(G[1][0]); found = None
        for j in range(1, phi):
            vals = [complex(mp.exp(2j * mp.pi * mp.mpf(str(pari.chareval(G, [j], n))))) for n in range(1, q) if math.gcd(n, q) == 1]
            ours = [tab[n] for n in range(1, q) if math.gcd(n, q) == 1]
            if max(abs(u - v) for u, v in zip(vals, ours)) < 1e-9:
                found = j; break
        assert found is not None, lab
        L = pari.lfuncreate([G, [found]])
        t = time.time()
        z = [float(v) for v in pari.lfunzeros(L, H)]
        real = is_real(tab)
        # PARI lists the zeros with gamma in [0, H] only (also for non-self-dual L: 902 against 1808 for the real
        # character mod 5); the zeros with gamma < 0 of L(s, chi) are the negatives of those of L(s, conj chi)
        Z[lab] = {'q': q, 'kappa': kappa, 'H': H, 'gammas_pos': z, 'pari_j': found, 'real': bool(real)}
        print(lab, 'zeros to', H, ':', len(z), 'min |gamma| %.4f' % min(abs(g) for g in z), '%.0fs' % (time.time() - t), flush=True)
        json.dump(Z, open(fn, 'w'))
    conj = {'q5_j1': 'q5_j3', 'q5_j3': 'q5_j1', 'q7_j1': 'q7_j5', 'q7_j5': 'q7_j1', 'q7_j2': 'q7_j4', 'q7_j4': 'q7_j2'}
    for lab, d in Z.items():                     # merged list to the common height of chi and conj chi
        o = Z[conj.get(lab, lab)]
        Heff = min(d['H'], o['H'])
        d['gammas'] = sorted([-g for g in o['gammas_pos'] if g <= Heff] + [g for g in d['gammas_pos'] if g <= Heff])
        d['H_merged'] = Heff
    json.dump(Z, open(fn, 'w'))
    # check the closed form against the zeros
    cst = all_consts()
    print('\nJ_chi closed form vs sum over zeros to H (tail bound sqrt(a) N\'(H)/H-ish stated as 2 sqrt(a) ln(qH/2pi)/(pi H))')
    for lab, d in Z.items():
        g = np.array(d['gammas']); q = d['q']; J = Jfun(lab, cst[lab]); d = dict(d, H=d['H_merged'])
        for a in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0):
            s = np.sum(a ** (0.5 + 1j * g) / (0.25 + g ** 2))
            cl = J(a)
            tail = 2 * math.sqrt(a) * math.log(q * d['H'] / (2 * math.pi)) / (math.pi * d['H'])
            print('  %-6s a=%4.1f zeros %s closed %s diff %s tailbound %.1e' % (lab, a, fmtc(s), fmtc(cl), fmtc(s - cl), tail))
    return Z

# ------------------------------------------------------------------ sieve
def sieve():
    sys.path.insert(0, HERE)
    import common as C
    fn = os.path.join(SCR, 'r197_counts.json')
    res = json.load(open(fn)) if os.path.exists(fn) else {'X': X, 'QMOD': QMOD, 'QTW': QTW, 'windows': {}}
    SEG = 10 ** 8
    last = None
    for k in range(0, KMAX):
        if str(k) in res['windows']:
            last = res['windows'][str(k)]['last_prime']; continue
        t = time.time()
        cnt = np.zeros(QMOD, dtype=np.int64); lsum = np.zeros(QMOD); tw = np.zeros(QTW, dtype=np.int64)
        L0 = k * X
        for s in range(0, X, SEG):
            P = np.nonzero(C.primes_mask(L0 + s, SEG))[0].astype(np.int64) + L0 + s
            r = P % QMOD
            cnt += np.bincount(r, minlength=QMOD)
            lsum += np.bincount(r, weights=np.log(P.astype(np.float64)), minlength=QMOD)
            if last is not None:
                P = np.concatenate([[last], P])
            last = int(P[-1])
            tpr = P[:-1][np.diff(P) == 2]
            tw += np.bincount(tpr % QTW, minlength=QTW)
        res['windows'][str(k)] = {'count420': cnt.tolist(), 'lnsum420': lsum.tolist(), 'twin2310': tw.tolist(),
                                  'last_prime': last}
        json.dump(res, open(fn, 'w'))
        print('window %d: %d primes, %d twins, %.0fs' % (k, cnt.sum(), tw.sum(), time.time() - t), flush=True)
    return res

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'predict'
    if cmd == 'predict': predict()
    elif cmd == 'zeros': zeros(int(sys.argv[2]) if len(sys.argv) > 2 else HZ, sys.argv[3].split(',') if len(sys.argv) > 3 else None)
    elif cmd == 'sieve': sieve()
    elif cmd == 'analyse':
        import r197_analyse; r197_analyse.main()
