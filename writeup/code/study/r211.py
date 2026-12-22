# Round 211: the tangent space of the zeros under deformation of the integers (part I) and of the
# primes (part P). Registration: writeup/data/study/preregister/round211.txt.
# Usage: r211.py I | P   (results merged into writeup/data/study/r211.json)
# Scratch cache of the zeros: env R211_TMP (default /tmp/r211).
import sys, os, json
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study', 'r211.json')
TMP = os.environ.get('R211_TMP', '/tmp/r211')
os.makedirs(TMP, exist_ok=True)

def save(key, val):
    d = json.load(open(OUT)) if os.path.exists(OUT) else {}
    d[key] = val
    json.dump(d, open(OUT, 'w'), indent=1)

def cj(z):
    return [float(mp.re(z)), float(mp.im(z))]

# ---------------------------------------------------------------- part I
def zeros(M):
    f = os.path.join(TMP, 'zeros%d.json' % M)
    if os.path.exists(f):
        d = json.load(open(f))
        return [mp.mpc(0.5, mp.mpf(g)) for g in d['g']], [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in d['zd']]
    rho = [mp.zetazero(j) for j in range(1, M + 1)]
    zd = [mp.zeta(r, derivative=1) for r in rho]
    json.dump({'g': [mp.nstr(r.imag, 30) for r in rho],
               'zd': [[mp.nstr(z.real, 30), mp.nstr(z.imag, 30)] for z in zd]}, open(f, 'w'))
    return rho, zd

def part_I():
    mp.mp.dps = 30
    Mmax, N, K = 200, 30, 3
    rho, zd = zeros(Mmax)
    w = [r / z for r, z in zip(rho, zd)]
    res = {}
    # R1: three exact cases, E continued in closed form
    r1 = {'scaling': 0.0, 'power': 0.0, 'dilation2': 0.0, 'nonlinear': 0.0}
    for j in range(20):
        r = rho[j]
        d_sc = r * mp.zeta(r) / zd[j]                       # E(w) = zeta(w-1)
        d_pw = r * (-mp.zeta(r, derivative=1)) / zd[j]      # E(w) = -zeta'(w-1)
        d_di = r * mp.mpf(2) ** (-(r + 1)) * mp.zeta(r) / zd[j]   # E(w) = 2^-w zeta(w-1)
        r1['scaling'] = max(r1['scaling'], float(abs(d_sc)))
        r1['power'] = max(r1['power'], float(abs(d_pw + r) / abs(r)))
        r1['dilation2'] = max(r1['dilation2'], float(abs(d_di)))
        f = lambda s: mp.zeta(s) * (1 - mp.mpf(2) ** (-s) + mp.mpf('2.1') ** (-s))
        z = mp.findroot(f, r + mp.mpc('1e-3', '1e-3'))
        r1['nonlinear'] = max(r1['nonlinear'], float(abs(z - r)))
    res['R1'] = r1
    print('R1', r1)
    # R2: Hurwitz
    rows = []
    for j in range(20):
        r = rho[j]
        pred = r * mp.zeta(r + 1) / zd[j]
        zs = {}
        for c in ('1e-4', '-1e-4', '1e-3'):
            a = 1 + mp.mpf(c)
            zs[c] = mp.findroot(lambda s: mp.zeta(s, a), r + mp.mpf(c) * pred)
        sym = (zs['1e-4'] - zs['-1e-4']) / mp.mpf('2e-4')
        one = (zs['1e-3'] - r) / mp.mpf('1e-3')
        g = r.imag
        th = mp.siegeltheta(g)
        S = (j + 1) - mp.mpf(3) / 2 - th / mp.pi
        Zp = mp.siegelz(g, derivative=1)
        rows.append({'j': j + 1, 'gamma': float(g), 'pred': cj(pred), 'sym': cj(sym), 'one': cj(one),
                     'err_sym': float(abs(sym - pred) / abs(pred)), 'err_one': float(abs(one - pred) / abs(pred)),
                     'S': float(S), 'Zp': float(Zp), 'lead': float(g * mp.sin(mp.pi * S) / abs(Zp)),
                     'root_c1e-3': cj(zs['1e-3'])})
        print('R2 %2d g=%8.4f pred=%+9.4f%+9.4fi sym_err=%.1e one_err=%.3f  S=%+.3f lead=%+8.4f' % (
            j + 1, g, pred.real, pred.imag, rows[-1]['err_sym'], rows[-1]['err_one'], S, rows[-1]['lead']))
    res['R2'] = rows
    # matrices
    def mat(points, MM, tails=True):
        B = np.zeros((MM, N + (K if tails else 0)))
        for j in range(MM):
            s = points[j]
            for n in range(1, N + 1):
                B[j, n - 1] = float(mp.re(w[j] * mp.mpf(n) ** (-s)))
            if tails:
                for k in range(1, K + 1):
                    B[j, N + k - 1] = float(mp.re(w[j] * mp.mpf(k) ** (-s) * mp.zeta(s, N // k + 1)))
        return B
    Bc_all = mat(rho, Mmax)
    Bs_all = mat([r + mp.mpf('0.1') for r in rho], Mmax)
    np.save(os.path.join(TMP, 'Bc.npy'), Bc_all)
    nvec = np.arange(1, N + 1.0)
    comp = np.zeros((N + K, K))
    for k in range(1, K + 1):
        comp[:N, k - 1] = (np.arange(1, N + 1) % k == 0)
        comp[N + k - 1, k - 1] = 1
    R3 = []
    for M in (60, 100, 150, 200):
        B = Bc_all[:M, :N]; Bc = Bc_all[:M]; Bs = Bs_all[:M]
        U, s, Vt = np.linalg.svd(B, full_matrices=False)
        one = np.ones(N) / np.sqrt(N)
        ang = float(np.arccos(min(1, abs(Vt[-1] @ one))))
        ray1 = float(np.linalg.norm(B @ one))
        Uc, sc, Vct = np.linalg.svd(Bc, full_matrices=False)
        null = Vct[-K:].T
        Q, _ = np.linalg.qr(comp)
        cosines = np.linalg.svd(null.T @ Q, compute_uv=False)
        pang = float(np.arccos(min(1, cosines.min())))
        ss = np.linalg.svd(Bs, compute_uv=False)
        gen = []
        absw = np.array([float(abs(x)) for x in w[:M]])
        g1, gM = float(rho[0].imag), float(rho[M - 1].imag)
        for r in range(20):
            rng = np.random.default_rng(2110 + r)
            t = np.sort(rng.uniform(g1, gM, M)); ph = rng.uniform(0, 2 * np.pi, M)
            G = (absw[:, None] * np.cos(ph[:, None] - t[:, None] * np.log(nvec)[None, :])) / np.sqrt(nvec)[None, :]
            sg = np.linalg.svd(G, compute_uv=False)
            gen.append(float(sg[-1] / sg[0]))
        # bottom vectors of B against truncated divisor vectors k = 1..5
        div = np.array([(np.arange(1, N + 1) % k == 0) / np.sqrt(N // k) for k in range(1, 6)])
        ray_div = [float(np.linalg.norm(B @ d) / s[0]) for d in div]
        row = {'M': M, 'gamma_M': gM, 'B_s': [float(x) for x in s[::-1][:6]], 'B_smax': float(s[0]),
               'B_s1_over_s2': float(s[-1] / s[-2]), 'B_s1_over_smax': float(s[-1] / s[0]),
               'angle_bottom_const': ang, 'ray_const_over_smax': ray1 / float(s[0]),
               'ray_div_over_smax': ray_div,
               'bottom_vec_B': [float(x) for x in Vt[-1]],
               'Bc_s': [float(x) for x in sc[::-1][:7]], 'Bc_smax': float(sc[0]),
               'Bc_s3_over_smax': float(sc[-3] / sc[0]), 'Bc_s4_over_smax': float(sc[-4] / sc[0]),
               'principal_angle': pang, 'shift_s1_over_smax': float(ss[-1] / ss[0]),
               'generic_median': float(np.median(gen)), 'generic_min': float(min(gen)), 'generic_max': float(max(gen))}
        R3.append(row)
        print('R3 M=%3d B: s1/s2=%.3f s1/smax=%.2e angle=%.3f ray(const)/smax=%.2e | Bc: s3/smax=%.1e s4/smax=%.3e pang=%.1e | shift=%.2e | generic med=%.3e [%.2e,%.2e]' % (
            M, row['B_s1_over_s2'], row['B_s1_over_smax'], ang, row['ray_const_over_smax'], row['Bc_s3_over_smax'],
            row['Bc_s4_over_smax'], pang, row['shift_s1_over_smax'], row['generic_median'], row['generic_min'], row['generic_max']))
        print('   ray(div k=1..5)/smax', ['%.3e' % x for x in ray_div])
    res['R3'] = R3
    # R4: sensitivity, eps coordinates
    A = Bc_all[:, :N] / nvec[None, :]
    sens = (A ** 2).sum(0)
    slope = float(np.polyfit(np.log(nvec), np.log(sens), 1)[0])
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    top = Vt[0]
    res['R4'] = {'sens': [float(x) for x in sens], 'slope': slope, 'sens_n3': [float(x) for x in sens * nvec ** 3],
                 'A_s': [float(x) for x in s[:6]], 'top_weight_n<=3': float((top[:3] ** 2).sum()),
                 'top3_vectors_first8': [[float(x) for x in Vt[i][:8]] for i in range(3)]}
    Ub, sb, Vbt = np.linalg.svd(Bc_all[:, :N], full_matrices=False)
    res['R4']['B_top3_vectors'] = [[float(x) for x in Vbt[i]] for i in range(3)]
    res['R4']['B_s_top'] = [float(x) for x in sb[:6]]
    print('R4 slope %.3f  top weight n<=3 %.4f  A s:' % (slope, res['R4']['top_weight_n<=3']), ['%.2f' % x for x in s[:6]])
    print('   sens*n^3:', ['%.0f' % x for x in sens * nvec ** 3])
    for i in range(3):
        print('   A top vec %d first 8:' % i, ['%+.3f' % x for x in Vt[i][:8]])
    for i in range(3):
        print('   B top vec %d:' % i, ' '.join('%+.2f' % x for x in Vbt[i]))
    save('I', res)

# ---------------------------------------------------------------- part P
def primes(P):
    s = np.ones(P + 1, bool); s[:2] = False
    for i in range(2, int(P ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(float)

TH, G0 = 0.75, 17.0
S0 = complex(TH, G0)
ACO = 2 / S0

def coherent(p):
    return p ** TH * (ACO * p ** (1j * G0)).real

def logF(p, pf, s, cuts=None):
    t = np.log1p(-p ** (-s)) - np.log1p(-pf ** (-s))
    if cuts is None:
        return complex(t.sum())
    c = np.cumsum(t)
    return [complex(c[np.searchsorted(p, P) - 1]) for P in cuts]

def tail(s, P):
    L = mp.log(P); s = mp.mpc(s); a = mp.mpc(ACO); s0 = mp.mpc(S0)
    t1 = -(s / 2) * (a * mp.e1((s - s0) * L) + mp.conj(a) * mp.e1((s - mp.conj(s0)) * L))
    b = s + 1 - 2 * TH
    t2 = s * (s + 1) / 2 * (abs(a) ** 2 / 2 * mp.e1(b * L) + a ** 2 / 4 * mp.e1((b - 2j * G0) * L)
                            + mp.conj(a) ** 2 / 4 * mp.e1((b + 2j * G0) * L))
    return complex(t1 + t2), complex(t2)

def part_P(P=20_000_000, key='P'):
    mp.mp.dps = 20
    p = primes(P)
    pc = p + coherent(p)
    rng = np.random.default_rng(211)
    pr = p + abs(ACO) * p ** TH * rng.choice([-1.0, 1.0], len(p))
    res = {'P': P, 'nprimes': len(p), 's0': [TH, G0], 'a': [ACO.real, ACO.imag], 'min_moved': float(pc.min()),
           'max_rel_shift': float(np.max(np.abs(pc - p) / p))}
    rows = []
    for eta in (0.3, 0.2, 0.1, 0.04, 0.02, 0.01, 0.005, 0.01j, 0.005j, -0.01j):
        s = S0 + eta
        raw = logF(p, pc, s); t, t2 = tail(s, P)
        ran = logF(p, pr, s)
        Fh = np.exp(raw + t)
        rows.append({'eta': [complex(eta).real, complex(eta).imag], 'lnF_raw': [raw.real, raw.imag], 'tail': [t.real, t.imag],
                     'tail2': [t2.real, t2.imag], 'lnFhat': [(raw + t).real, (raw + t).imag],
                     'Fhat_over_eta': [(Fh / eta).real, (Fh / eta).imag], 'lnF_random': [ran.real, ran.imag]})
        print('eta=%-8s ln|F| raw %+8.4f  hat %+8.4f  Fhat/eta = %+9.5f%+9.5fi (|.|=%.5f)  random ln|F| %+8.5f' % (
            eta, raw.real, (raw + t).real, (Fh / eta).real, (Fh / eta).imag, abs(Fh / eta), ran.real))
    res['near_s0'] = rows
    g = lambda e, k: [r for r in rows if r['eta'] == [complex(e).real, complex(e).imag]][0][k]
    res['R5a_slope'] = (g(0.04, 'lnFhat')[0] - g(0.005, 'lnFhat')[0]) / np.log(8)
    res['R5c_raw_slope'] = (g(0.04, 'lnF_raw')[0] - g(0.005, 'lnF_raw')[0]) / np.log(8)
    q1 = complex(*g(0.01, 'Fhat_over_eta')); q2 = complex(*g(0.01j, 'Fhat_over_eta'))
    res['R5b_mod_ratio'] = abs(q2 / q1); res['R5b_arg_diff'] = float(np.angle(q2 / q1))
    res['C1_random_diff'] = abs(g(0.04, 'lnF_random')[0] - g(0.005, 'lnF_random')[0])
    res['zeta_s0'] = cj(mp.zeta(mp.mpc(S0)))
    cuts = [1e4, 1e5, 1e6, 2e6, P]
    r6 = []
    for t in (10.0, 17.0, 30.0):
        s = complex(0.6, t)
        lc = logF(p, pc, s, cuts); lr = logF(p, pr, s, cuts)
        r6.append({'t': t, 'cuts': cuts, 'coh': [[z.real, z.imag] for z in lc], 'ran': [[z.real, z.imag] for z in lr],
                   'coh_diff': abs(lc[-1] - lc[-2]), 'ran_diff': abs(lr[-1] - lr[-2])})
        print('R6 t=%4.0f coherent |L_P - L_2e6| = %.4f   random = %.5f   coh partial Re: %s   ran: %s' % (
            t, r6[-1]['coh_diff'], r6[-1]['ran_diff'], ' '.join('%+.3f' % z.real for z in lc), ' '.join('%+.4f' % z.real for z in lr)))
    res['R6'] = r6
    print('R5a slope %.4f  R5c raw slope %.4f  R5b mod %.4f arg %.4f  C1 %.5f' % (
        res['R5a_slope'], res['R5c_raw_slope'], res['R5b_mod_ratio'], res['R5b_arg_diff'], res['C1_random_diff']))
    save(key, res)

if __name__ == '__main__':
    if sys.argv[1] == 'I':
        part_I()
    else:
        part_P()
